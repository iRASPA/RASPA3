// Host layouts are in trial_pairs.h. One group owns one candidate/background tile.
R"CLC(
typedef struct { double x, y, z, charge; uint type, molecule; } Site;
typedef struct { double a, b, c, shift; int kind, reserved; } Potential;
typedef struct {
    double cell[9], inverse[9];
    double frameworkVdw2, guestVdw2, coulomb2, overlap;
    double alpha, coulombFactor, rrMin, rrMax, inverseSpacing;
    int types, rectangular; uint skipped; int hasSkipped;
} Settings;
typedef struct { double frameworkVdw, frameworkCharge, guestVdw, guestCharge; uint hostClash, guestClash; } Result;

DEVICE_FUNCTION double pairVdw(Potential p, double rr)
{
    if (p.kind==1) {
        const double inv=1.0/fmax(rr,1.e-20);
        const double r6=p.b*(inv*inv*inv);
        return p.a*(r6*(r6-1.0))-p.shift;
    }
    if (p.kind==2) {
        const double t=1.0-exp(-p.b*(sqrt(fmax(rr,1.e-20))-p.c));
        return p.a*(t*t-1.0)-p.shift;
    }
    return 0.0;
}

KERNEL_GROUP_SIZE(128) void trialPairs(CONSTANT const Settings* s, GLOBAL const Site* framework,
    GLOBAL const Site* guests, GLOBAL const Site* trials, GLOBAL const Potential* potentials,
    GLOBAL const double* table, GLOBAL Result* partial, VALUE_ARG(int,nHost), VALUE_ARG(int,nGuest),
    VALUE_ARG(int,perTrial), VALUE_ARG(int,tiles), VALUE_ARG(int,useTable) KERNEL_INDEX_ARGS)
{
    const uint lid=LOCAL_ID(), group=GROUP_ID();
    const uint trial=group/tiles;
    const int idx=(group%tiles)*128+lid;
    const int host=idx<nHost;
    Result e={0.0,0.0,0.0,0.0,0u,0u};
    if (idx<nHost+nGuest) {
        const Site a=host ? framework[idx] : guests[idx-nHost];
        for (int k=0;k<perTrial;++k) {
            const Site b=trials[trial*perTrial+k];
            if (!host && (a.molecule==b.molecule || (s->hasSkipped && a.molecule==s->skipped))) continue;
            double x=a.x-b.x,y=a.y-b.y,z=a.z-b.z;
            if (s->rectangular) {
                x-=s->cell[0]*round(x*s->inverse[0]);
                y-=s->cell[4]*round(y*s->inverse[4]);
                z-=s->cell[8]*round(z*s->inverse[8]);
            } else {
                double u=s->inverse[0]*x+s->inverse[1]*y+s->inverse[2]*z;
                double v=s->inverse[3]*x+s->inverse[4]*y+s->inverse[5]*z;
                double w=s->inverse[6]*x+s->inverse[7]*y+s->inverse[8]*z;
                u-=round(u); v-=round(v); w-=round(w);
                x=s->cell[0]*u+s->cell[1]*v+s->cell[2]*w;
                y=s->cell[3]*u+s->cell[4]*v+s->cell[5]*w;
                z=s->cell[6]*u+s->cell[7]*v+s->cell[8]*w;
            }
            const double rr=x*x+y*y+z*z;
            if (rr<(host?s->frameworkVdw2:s->guestVdw2)) {
                const double energy=pairVdw(potentials[a.type*s->types+b.type],rr);
                if(host) { e.frameworkVdw+=energy; e.hostClash|=(energy>s->overlap); }
                else { e.guestVdw+=energy; e.guestClash|=(energy>s->overlap); }
            }
            if (rr<s->coulomb2 && a.charge!=0.0 && b.charge!=0.0) {
                double q;
                if(useTable && rr>=s->rrMin && rr<s->rrMax) {
                    const double u=(rr-s->rrMin)*s->inverseSpacing;
                    const int j=(int)u;
                    const double t=u-j;
                    GLOBAL const double* c=table+4*j;
                    q=((c[0]*t+c[1])*t+c[2])*t+c[3];
                } else {
                    const double r=sqrt(fmax(rr,1.e-20));
                    q=erfc(s->alpha*r)/r;
                }
                const double energy=s->coulombFactor*a.charge*b.charge*q;
                if(host) e.frameworkCharge+=energy; else e.guestCharge+=energy;
            }
        }
    }
    LOCAL_DECL(Result sum[128]);
    sum[lid]=e;
    LOCAL_BARRIER();
    for(uint d=64;d>0;d/=2) {
        if(lid<d) {
            sum[lid].frameworkVdw+=sum[lid+d].frameworkVdw;
            sum[lid].guestVdw+=sum[lid+d].guestVdw;
            sum[lid].frameworkCharge+=sum[lid+d].frameworkCharge;
            sum[lid].guestCharge+=sum[lid+d].guestCharge;
            sum[lid].hostClash|=sum[lid+d].hostClash;
            sum[lid].guestClash|=sum[lid+d].guestClash;
        }
        LOCAL_BARRIER();
    }
    if(!lid) partial[group]=sum[0];
}

// Each candidate owns its own lane. Accumulate tiles in exactly the original CPU order.
KERNEL void reduceTrialTiles(GLOBAL const Result* partial, GLOBAL Result* candidates,
                             VALUE_ARG(int,tiles), VALUE_ARG(int,count) KERNEL_INDEX_ARGS)
{
    const uint i=GLOBAL_ID();
    if(i>=count) return;
    Result a={0.0,0.0,0.0,0.0,0u,0u};
    for(int j=0;j<tiles;++j) {
        const Result b=partial[i*tiles+j];
        a.frameworkVdw+=b.frameworkVdw; a.frameworkCharge+=b.frameworkCharge;
        a.guestVdw+=b.guestVdw; a.guestCharge+=b.guestCharge;
        a.hostClash|=b.hostClash; a.guestClash|=b.guestClash;
    }
    candidates[i]=a;
}
)CLC"
