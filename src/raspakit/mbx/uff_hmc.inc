#ifdef RASPA_UFF_CUDA
extern "C" int raspa_uff_joint_verlet_radial6(
    std::uint64_t,int,int,int,int,double,double,double,double,const double*,const double*,const double*,
    const unsigned char*,int,const int*,const double*,const double*,const double*,int,const int*,const double*,
    const double*,double,double*,double*,double*) noexcept;
extern "C" int raspa_guest_kick_radial6(int,int,int,const double*,const int*,const double*,const double*,int,double,
                                        const double*,double*) noexcept;
#endif
namespace {
// Free SO(3) drift with a constant isotropic auxiliary inertia. This includes the
// redundant axial motion without dividing by the vanishing axial inertia.
struct JointBodies {
  // Guide-only layout (p0,p1,p2,type,p3,p4), independent of the endpoint table.
  // Omitted angular terms are included in the exact Metropolis energy.
  static constexpr std::size_t pairStride = 6;
  static_assert(int(VDWParameters::Type::LennardJones)==1 && int(VDWParameters::Type::Morse)==3 &&
                int(VDWParameters::Type::Potential12_6)==8 && int(VDWParameters::Type::HydratedIonWater)==15);
  std::size_t nh{},ns{},ng{},nt{};
  double mass{},inertia{};
  std::vector<double3> ref,com,vel,omega;
  std::vector<simd_quatd> orientation;
  std::vector<double> refPacked,xyz,frc,charge,pair;
  std::vector<int> typ;
  void init(System& s,const System::UffHost& u,RandomNumber& rng,double betaHost) {
    auto host=s.spanOfFrameworkAtoms();auto gas=s.spanOfMoleculeAtoms();
    nh=u.map.size();ng=s.moleculeData.size();nt=s.forceField.pseudoAtoms.size();
    if(s.components.size()!=1||!s.components[0].rigid||s.components[0].atoms.empty()||
      s.components[0].atoms.size()>32||ng!=s.numberOfIntegerMolecules()||
      gas.size()!=ng*s.components[0].atoms.size()||nt>256)
       throw std::runtime_error("Joint guide requires a single rigid species (1..32 sites)");
    const auto& c=s.components[0];ns=c.atoms.size();mass=c.totalMass;
    inertia=ns==1?1.0:std::max({c.inertiaVector.x,c.inertiaVector.y,c.inertiaVector.z});
    // (off the bits first, and of each moment: the maximum passes over one that is not a number)
    const bool finiteInertia=ns==1||(isFiniteDouble(c.inertiaVector.x)&&isFiniteDouble(c.inertiaVector.y)&&
                                     isFiniteDouble(c.inertiaVector.z));
    if(!isFiniteDouble(mass)||!finiteInertia||!(mass>0. && inertia>0.))throw std::runtime_error("invalid HMC inertia");
    ref.reserve(ns);refPacked.resize(3*ns);
    for(std::size_t j=0;j<ns;++j){
      ref.push_back(c.atoms[j].position);
      refPacked[3*j]=c.atoms[j].position.x;
      refPacked[3*j+1]=c.atoms[j].position.y;
      refPacked[3*j+2]=c.atoms[j].position.z;
    }
    xyz.resize((nh+ns*ng)*3);frc.resize(xyz.size());pair.resize(pairStride*nt*nt);
    for(std::size_t i=0;i<nt;i++)for(std::size_t j=0;j<nt;j++){
      const auto& a=s.forceField(i,j);
      auto p=pair.data()+pairStride*(i*nt+j);
      p[0]=a.parameters.x;p[1]=a.parameters.y;p[2]=a.parameters.z;p[3]=double(int(a.type));
      p[4]=a.parameters.w;p[5]=a.parameters2.x;
    }
    auto add=[&](const Atom& a){
      if(a.type>=nt)throw std::runtime_error("invalid joint force type");
      typ.push_back(a.type);charge.push_back(a.charge);
    };
    for(auto j:u.map)add(host[j]);
    for(const auto& a:gas)add(a);
    auto g=[&](){return double3{rng.Gaussian(),rng.Gaussian(),rng.Gaussian()};};
    for(std::size_t i=0;i<ng;i++){
      const auto& m=s.moleculeData[i];
      com.push_back(m.centerOfMassPosition);
      const bool noOrientation=m.orientation.r==0.&&m.orientation.ix==0.&&m.orientation.iy==0.&&m.orientation.iz==0.;
      // (a zero quaternion reads as the identity, as in buildRotationMatrixInverse; the check below refuses it when
      // the atoms are not in that orientation)
      const simd_quatd q0=noOrientation?simd_quatd(0.,0.,0.,1.):m.orientation.normalized();
      orientation.push_back(q0);
      vel.push_back(g()/std::sqrt(betaHost*mass));
      omega.push_back(ns>1?g()/std::sqrt(betaHost*inertia):double3{0.,0.,0.});
      for(std::size_t j=0;j<ns;j++){
        const double3 pos=com.back()+q0*ref[j];
        // The trajectory starts from the rigid-body record; it must be the state whose energy is the old energy of
        // the acceptance test, or the proposal is not the reverse of its own reverse.
        const double3 atom=gas[ns*i+j].position;
        const auto d=uffMinImage(u.box,atom.x-pos.x,atom.y-pos.y,atom.z-pos.z);
        if(!uffBelow(d.dot(d),1.e-12))
          throw std::runtime_error("Joint HMC: guest atoms differ from their centre of mass and orientation");
        auto p=xyz.data()+3*(nh+ns*i+j);
        p[0]=pos.x;p[1]=pos.y;p[2]=pos.z;
      }
    }
  }
  double kinetic() const {
    double v=0.;
    for(std::size_t i=0;i<ng;i++)
      v+=mass*double3::dot(vel[i],vel[i])+(ns>1?inertia*double3::dot(omega[i],omega[i]):0.);
    return .5*v;
  }
  void force(const System::UffHost& u,const std::vector<double>& p,std::vector<double>& host) {
    std::copy(p.begin(),p.end(),xyz.begin());
#ifdef RASPA_UFF_CUDA
    int rc=raspa_guest_kick_radial6(int(nh),int(ns),int(nh+ng*ns),xyz.data(),typ.data(),charge.data(),pair.data(),int(nt),
                           Units::CoulombicConversionFactor,u.box.data(),frc.data());
    if(rc)throw std::runtime_error(std::format("Joint force failure {}",rc));
#else
    throw std::runtime_error("Joint force needs CUDA");
#endif
    for(std::size_t j=0;j<nh*3;j++)host[j]+=frc[j]*Units::EnergyToKCalPerMol;
  }
  double verify(const System::UffHost& u) {
    // Independent CPU finite difference in internal units for a guest and a host sample.
    double err=0.;int good=0;
    for(std::size_t test=0;test<30 && good<12;test++){
      const std::size_t k=(test%2==0 && ng)?nh+(test*23)%(ns*ng):(test*101)%nh;
      auto l=3*k+test%3;
      auto local=[&](double shift){
        double energy=0.;
        for(std::size_t j=k<nh?nh:0;j<nh+ns*ng;j++){
          if(k>=nh&&j>=nh&&(k-nh)/ns==(j-nh)/ns)continue;
          double d[3]; for(int m=0;m<3;m++)d[m]=xyz[3*k+m]-xyz[3*j+m]+(l==3*k+m?shift:0.);
          const auto dv=uffMinImage(u.box,d[0],d[1],d[2]);
          double r=std::sqrt(dv.dot(dv));
          if(r>=((k>=nh&&j>=nh)?14.:10.))continue;
          auto a=pair.data()+pairStride*(typ[k]*nt+typ[j]);
          if(a[3]==3.){const double w=std::exp(a[1]*(a[2]-r));energy+=a[0]*(w*w-2.*w);}
          if(a[3]==1.){const double w=std::pow(a[1]/r,6.);energy+=4.*a[0]*w*(w-1.);}
          if(a[3]==8.)energy+=a[0]/std::pow(r,12.)-a[1]/std::pow(r,6.);
          if(a[3]==15.)energy+=a[0]*std::exp(-a[1]*r)-a[2]/std::pow(r,4.)-
                              a[4]/std::pow(r,6.)-a[5]/std::pow(r,12.);
          energy+=Units::CoulombicConversionFactor*charge[k]*charge[j]*std::erfc(.24*r)/r;
        }
        return energy;
      };
      auto fd=[&](double h){return (local(-h)-local(h))/(2*h);};
      double a=fd(1e-5),b=fd(5e-6);
      // (a difference quotient that is not finite, at an overlap, is no sample, like one whose two steps disagree;
      // a force that is not finite fails the check)
      if(!isFiniteDouble(a)||!isFiniteDouble(b)||std::abs(a-b)*Units::EnergyToKCalPerMol>1.e-4)continue;
      uffWorst(err,(frc[l]-b)*Units::EnergyToKCalPerMol,"Nonfinite joint force in the FD check");good++;
    }
    if(good!=12||err>1.e-5)throw std::runtime_error(std::format("Joint force FD failure {} {}",good,err));
    return err;
  }
  void kick(double t){
    for(std::size_t i=0;i<ng;i++){
      double3 f{0.,0.,0.},tau{0.,0.,0.};
      for(std::size_t j=0;j<ns;j++){
        auto k=3*(nh+ns*i+j);
        double3 r{xyz[k],xyz[k+1],xyz[k+2]},F{frc[k],frc[k+1],frc[k+2]};
        f+=F;tau+=double3::cross(r-com[i],F);
      }
      vel[i]+=(t/mass)*f;
      if(ns>1)omega[i]+=(t/inertia)*tau;
    }
  }
  void drift(double t){
    for(std::size_t i=0;i<ng;i++){
      com[i]+=t*vel[i];
      if(ns>1){
        auto q=simd_quatd::fromAxisAngle(t*omega[i].length(),omega[i]);
        orientation[i]=(q*orientation[i]).normalized();
      }
      const auto& q=orientation[i];
      for(std::size_t j=0;j<ns;j++){
        auto k=3*(nh+ns*i+j);
        const auto v=com[i]+q*ref[j];
        xyz[k]=v.x;xyz[k+1]=v.y;xyz[k+2]=v.z;
      }
    }
  }
  void commit(System& s) const {
    auto gas=s.spanOfMoleculeAtoms();
    for(std::size_t i=0;i<ng;i++){
      auto& m=s.moleculeData[i];m.centerOfMassPosition=com[i];m.orientation=orientation[i];
      for(std::size_t j=0;j<ns;j++){
        gas[ns*i+j].position=com[i]+orientation[i]*ref[j];
      }
    }
  }
};
}
// Fixed-cell conditional hybrid Monte Carlo for the framework.
// The trajectory uses a guide. Only the complete endpoint Hamiltonian enters the test.
#ifdef RASPA_UFF_CUDA
extern "C" int raspa_uff_gpu_force(std::uint64_t,int,const double*,const double*,const double*,const unsigned char*,
                                    int,const int*,const double*,const double*,double*) noexcept;
#endif
namespace {
void uffKickForce(const System::UffHost& u,const std::vector<double>& p,std::vector<double>& f)
{
#ifdef RASPA_UFF_CUDA
  int status=raspa_uff_gpu_force(u.topologyId,int(u.map.size()),p.data(),u.sigma.data(),u.epsilon.data(),u.skip.data(),
      int(u.ids.size()/5),u.ids.data(),u.coeff.data(),u.box.data(),f.data());
  if(status) throw std::runtime_error(std::format("UFF HMC force failure {}",status));
#else
  throw std::runtime_error("GPU UFF required for host HMC");
#endif
}
struct UffHmcInfo {
 double pairFD{},guestRMS{},rotRMS{},revG{},revGV{},dKg{},dK{}, temperature{}, rms{}, revX{}, revV{}, fdError{};
};
UffHmcInfo uffProposal(const System::UffHost& u,RandomNumber& rng,double betaHost,System& sys,
                       std::vector<double>& xyz,bool probe,bool check,bool gpuIntegrate)
{
  const double dt=u.dtFs*1e-3; // ps
  const double conv=Units::EnergyToKCalPerMol;
  const std::size_t n=xyz.size();
  std::vector<double> v(n), f(n);
  auto kinetic=[&](const std::vector<double>& vel){
    double t=0.0;
    for(std::size_t i=0;i<n;i++)t+=u.mass[i/3]*vel[i]*vel[i];
    return .5*t;
  };
  for(std::size_t i=0;i<n;i++)v[i]=rng.Gaussian()/std::sqrt(betaHost*u.mass[i/3]);
  const auto p0=xyz,v0=v;
  JointBodies g;g.init(sys,u,rng,betaHost);
  const auto firstG=g;
  const double K=kinetic(v);
  const double Kg=g.kinetic();
  UffHmcInfo z;
  z.temperature=2.*K/(static_cast<double>(n)*Units::KB);
  auto propagate=[&](std::vector<double>& p,std::vector<double>& w) {
    uffKickForce(u,p,f);g.force(u,p,f);
    for(std::size_t step=0;step<u.mdSteps;step++){
      g.kick(.5*dt);g.drift(dt);
      for(std::size_t i=0;i<n;i++){
        w[i]+=.5*dt*f[i]/(conv*u.mass[i/3]);
        p[i]+=dt*w[i];
      }
      uffKickForce(u,p,f);g.force(u,p,f);
      g.kick(.5*dt);
      for(std::size_t i=0;i<n;i++)w[i]+=.5*dt*f[i]/(conv*u.mass[i/3]);
    }
  };
  auto devicePropagate=[&](std::vector<double>& p,std::vector<double>& w,double* probeUFF,double* probePair) {
#ifdef RASPA_UFF_CUDA
    // Keep RNG draws identical to the CPU-integrated path and reverse the same
    // variables at the probe. No dependence on double3 or quaternion ABI layout.
    std::vector<double> state(g.xyz.size()+n+13*g.ng);
    std::copy(p.begin(),p.end(),state.begin());
    std::copy(g.xyz.begin()+n,g.xyz.end(),state.begin()+n);
    std::copy(w.begin(),w.end(),state.begin()+g.xyz.size());
    auto body=[&](std::size_t i){return state.data()+g.xyz.size()+n+13*i;};
    auto pack=[](double* d,const double3& a){d[0]=a.x;d[1]=a.y;d[2]=a.z;};
    auto unpack=[](const double* d){return double3{d[0],d[1],d[2]};};
    for(std::size_t i=0;i<g.ng;i++){
      auto b=body(i);pack(b,g.com[i]);pack(b+3,g.vel[i]);pack(b+6,g.omega[i]);
      const auto& q=g.orientation[i];b[9]=q.ix;b[10]=q.iy;b[11]=q.iz;b[12]=q.r;
    }
    const int rc=raspa_uff_joint_verlet_radial6(
       u.topologyId,int(g.nh),int(g.ns),int(g.ng),int(u.mdSteps),dt,conv,g.mass,g.inertia,u.mass.data(),
       u.sigma.data(),u.epsilon.data(),u.skip.data(),int(u.ids.size()/5),u.ids.data(),
       u.coeff.data(),u.box.data(),g.refPacked.data(),int(g.nt),g.typ.data(),g.charge.data(),g.pair.data(),
       Units::CoulombicConversionFactor,state.data(),probeUFF,probePair);
    if(rc)throw std::runtime_error(std::format("Joint GPU integrator failure {}",rc));
    std::copy_n(state.begin(),n,p.begin());
    std::copy_n(state.begin(),g.xyz.size(),g.xyz.begin());
    std::copy_n(state.begin()+g.xyz.size(),n,w.begin());
    for(std::size_t i=0;i<g.ng;i++){
      const auto b=body(i);g.com[i]=unpack(b);g.vel[i]=unpack(b+3);g.omega[i]=unpack(b+6);
      g.orientation[i]=simd_quatd(b[9],b[10],b[11],b[12]);
    }
#else
    throw std::runtime_error("Joint GPU integration requires CUDA");
#endif
  };
  if(!gpuIntegrate){
    propagate(xyz,v);
  }else if(!probe){
    devicePropagate(xyz,v,nullptr,nullptr);
  }else{
    // Only on the probe: CPU drift/kicks with identical Gaussian draws,
    // GPU force arrays for verification, then the normal independent FD checks.
    auto refP=p0,refV=v0;
    propagate(refP,refV);
    const auto refG=g;
    g=firstG;
    std::vector<double> deviceUFF(n);
    devicePropagate(xyz,v,deviceUFF.data(),g.frc.data());
    double dx=0.,dv=0.,dq=0.,df=0.;
    const auto compare=[](double& m,double x){
      if(!isFiniteDouble(x))throw std::runtime_error("Nonfinite joint GPU comparison");
      m=std::max(m,std::abs(x));
    };
    for(std::size_t i=0;i<n;++i){
      compare(dx,xyz[i]-refP[i]);compare(dv,v[i]-refV[i]);
      compare(df,deviceUFF[i]+g.frc[i]*conv-f[i]);
    }
    for(std::size_t i=0;i<g.xyz.size();++i){
      compare(dx,g.xyz[i]-refG.xyz[i]);
      compare(df,(g.frc[i]-refG.frc[i])*conv);
    }
    for(std::size_t i=0;i<g.ng;i++){
      compare(dx,(g.com[i]-refG.com[i]).length());
      compare(dv,(g.vel[i]-refG.vel[i]).length());
      compare(dv,(g.omega[i]-refG.omega[i]).length());
      const auto diff=g.orientation[i]-refG.orientation[i];
      compare(dq,diff.ix);compare(dq,diff.iy);compare(dq,diff.iz);compare(dq,diff.r);
    }
    const double dk=std::abs((kinetic(v)-kinetic(refV)+g.kinetic()-refG.kinetic())*conv);
    std::println(std::cout,"JOINT_GPU_CHECK steps={} N={} dx_A={:.9g} dv={:.9g} dq={:.9g} df_kcal_A={:.9g} dK_kcal={:.9g} packed_doubles={}",
                 u.mdSteps,g.ng,dx,dv,dq,df,dk,g.xyz.size()+n+13*g.ng);
    // (dx, dv, dq and df are finite by 'compare'; the kinetic energy difference is asked here)
    if(!(dx<1.e-9&&dv<1.e-7&&dq<1.e-10&&df<1.e-6&&uffBelow(dk,1.e-8)))
      throw std::runtime_error("Joint CPU vs GPU integration mismatch");
  }
  z.dKg=(g.kinetic()-Kg)*conv;
  z.dK=(kinetic(v)-K)*conv+z.dKg;
  auto axis=[](const JointBodies& h,std::size_t i){
    if(h.ns<2)return double3{1.,0.,0.};
    const std::size_t s0=h.ns>=3?1:0,s1=h.ns>=3?2:1;
    auto k0=3*(h.nh+h.ns*i+s0),k1=3*(h.nh+h.ns*i+s1);
    const double3 d{h.xyz[k0]-h.xyz[k1],h.xyz[k0+1]-h.xyz[k1+1],h.xyz[k0+2]-h.xyz[k1+2]};
    return d.length_squared()>0.?d.normalized():double3{1.,0.,0.};
  };
  for(std::size_t i=0;i<g.ng;i++){
    const auto d=g.com[i]-firstG.com[i];z.guestRMS+=double3::dot(d,d);
    auto a=std::acos(std::clamp(double3::dot(axis(g,i),axis(firstG,i)),-1.,1.));z.rotRMS+=a*a;
  }
  if(g.ng){z.guestRMS=std::sqrt(z.guestRMS/double(g.ng));z.rotRMS=std::sqrt(z.rotRMS/double(g.ng));}
  if(probe)z.pairFD=g.verify(u);
  g.commit(sys);
  for(std::size_t i=0;i<n;i++) z.rms+=(xyz[i]-p0[i])*(xyz[i]-p0[i]);
  z.rms=std::sqrt(z.rms/static_cast<double>(u.map.size()));
  if(!isFiniteDouble(z.rms)||!isFiniteDouble(z.dK))throw std::runtime_error("Nonfinite HMC path");
  if(probe){
    // Evaluate local differences at a generic point away from symmetry and the cutoff.
    auto b=xyz;uffKickForce(u,b,f);
    std::vector<double> other(n);uffKickForce(u,b,other);
    if(f!=other)throw std::runtime_error("Non-deterministic CUDA UFF force");
    int good=0;
    for(int t=0;t<80 && good<30;t++){
      std::size_t j=(149*t+7)%n;
      auto central=[&](double h){
        b[j]=xyz[j]-h; const auto em=evaluateUFF(u,b,int(j/3),false);
        b[j]=xyz[j]+h; const auto ep=evaluateUFF(u,b,int(j/3),false);
        b[j]=xyz[j]; return (em-ep)/(2.*h);
      };
      const double x=central(1.e-5), y=central(5.e-6);
      if(!isFiniteDouble(x)||!isFiniteDouble(y)||std::abs(x-y)>1.e-4)continue;
      uffWorst(z.fdError,f[j]-y,"Nonfinite HMC GPU force in the FD check");++good;
    }
    if(good<30 || z.fdError>1.e-5) throw std::runtime_error(std::format("HMC GPU vs CPU force mismatch: {} {}",good,z.fdError));
  }
  if(probe||check){
    auto b=xyz,w=v;
    for(auto& c:w)c=-c;
    for(auto& c:g.vel)c=-1.*c;
    for(auto& c:g.omega)c=-1.*c;
    if(gpuIntegrate)devicePropagate(b,w,nullptr,nullptr);
    else propagate(b,w);
    // (a reversed trajectory that is not finite has not come back: each difference is asked before it enters its
    // maximum, so that the tolerances below are held against finite numbers)
    for(std::size_t i=g.nh*3;i<g.xyz.size();i++)uffWorst(z.revG,g.xyz[i]-firstG.xyz[i],"Nonfinite guest reversal");
    for(std::size_t i=0;i<g.ng;i++){
      uffWorst(z.revGV,(g.omega[i]+firstG.omega[i]).length(),"Nonfinite guest reversal");
      uffWorst(z.revGV,(g.vel[i]+firstG.vel[i]).length(),"Nonfinite guest reversal");
    }
    if(!(z.revG<1.e-9 && z.revGV<1.e-7))throw std::runtime_error(std::format("Guest reversal failed {} {}",z.revG,z.revGV));
    for(std::size_t i=0;i<n;i++){
      uffWorst(z.revX,b[i]-p0[i],"Nonfinite HMC reversal");
      uffWorst(z.revV,w[i]+v0[i],"Nonfinite HMC reversal");
    }
    if(z.revX>1.e-9 || z.revV>1.e-7) throw std::runtime_error(std::format("HMC reversal failed: {} {}",z.revX,z.revV));
  }
  // Momentum reversal is implicit, since all velocities are discarded.
  return z;
}
}
