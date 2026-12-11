"""Insert the single-molecule real-space dispersion update and reciprocal self correction into MBX 1.4.0."""

BEGIN = r"""    const bool energy_only = mc_dispersion::energy_requested && !do_grads_ && !do_field_ && !use_ghost;
    const bool profile = energy_only && mc_local_dispersion::profile;
    mc_local_dispersion::Clock::time_point t0;
    if (profile) t0=mc_local_dispersion::Clock::now();
    auto native_real=[&]() -> double {
        disp_energy_=0.0;
"""

AFTER = r"""        return disp_energy_;
    };
    bool eligible=energy_only && mc_local_dispersion::mode && mon_type_count_.size()==1 && use_pbc_
        && !mpi_initialized_ && box_.size()==9 && box_inverse_.size()==9 && ewald_alpha_>0 && cutoff_>0
        && !mon_id_.empty() && (mon_id_[0]=="h2o" || mon_id_[0]=="co2" || mon_id_[0]=="co2cm590")
        && mon_id_.size()==mon_type_count_[0].second && sys_xyz_.size()==9*mon_id_.size()
        && sys_c6_long_range_.size()==3*mon_id_.size() && c6_all_.size()==1
        && c6_all_[0].size()==9 && d6_all_[0].size()==9 && c8_all_[0].size()==9 && c10_all_[0].size()==9
        && std::all_of(islocal_.begin(),islocal_.end(),[](size_t v){return v==1;})
        && std::all_of(num_atoms_.begin(),num_atoms_.end(),[](size_t v){return v==3;});
    if(eligible) {
        for(size_t i=0;i<3;++i) {
            const double norm=std::hypot(std::hypot(box_inverse_[i],box_inverse_[i+3]),box_inverse_[i+6]);
            eligible=eligible && norm>0 && 2*cutoff_*norm<1;
        }
        for(size_t i=3;i<sys_c6_long_range_.size() && eligible;++i)
            eligible=sys_c6_long_range_[i]==sys_c6_long_range_[i%3];
        for(double x:sys_xyz_) if(!std::isfinite(x)) eligible=false;
    }
    if(eligible) {
        mc_local_dispersion::Params p;
        p.box=box_;p.inverse=box_inverse_;p.c6=c6_all_[0];p.d6=d6_all_[0];p.c8=c8_all_[0];p.c10=c10_all_[0];
        p.q.assign(sys_c6_long_range_.begin(),sys_c6_long_range_.begin()+3);p.alpha=ewald_alpha_;p.cut=cutoff_;
        p.inter=use_disp_all_[0];p.intra_koide=systools::GetUseKoideMonomer(mon_id_[0]);
        p.inter_koide=systools::GetUseKoideDimer(mon_id_[0],mon_id_[0]);
        excluded_set_type a,b,c;systools::GetExcluded(mon_id_[0],mon_j_,a,b,c);
        for(size_t i=0;i<3;++i) for(size_t j=i+1;j<3;++j)
            p.intramolecular[3*i+j]=p.inter && !systools::IsExcluded(a,i,j) && !systools::IsExcluded(b,i,j) && !systools::IsExcluded(c,i,j);
        disp_energy_=mc_local_dispersion::cache.evaluate(sys_xyz_,p,native_real);
    } else {
        if(energy_only && mc_local_dispersion::mode) ++mc_local_dispersion::metrics.unsupported;
        native_real();
    }
    mc_local_dispersion::Clock::time_point t1;
    if(profile) {
        t1=mc_local_dispersion::Clock::now();++mc_local_dispersion::metrics.timed;
        mc_local_dispersion::metrics.real+=std::chrono::duration<double>(t1-t0).count();
    }
"""

END = r"""
    if(profile) mc_local_dispersion::metrics.reciprocal_self+=std::chrono::duration<double>(mc_local_dispersion::Clock::now()-t1).count();
"""

def add_local_dispersion(source):
    signature = "void Dispersion::CalculateDispersion(bool use_ghost) {"
    begin = source.index(signature)
    end = source.index("\n}\n", begin)
    function = source[begin:end]
    real = function.index("    // This part looks at sites inside the same monomer")
    reciprocal = function.index("    if (ewald_alpha_ > 0 && use_pbc_ && !use_ghost) {", real)
    remainder = function[reciprocal:].replace("        fi_mon = 0;", "        size_t fi_mon = 0;")
    remainder = remainder.replace("        fi_sites = 0;", "        size_t fi_sites = 0;")
    first = remainder.index("        double self_energy = 0;")
    last = remainder.index("        disp_energy_ += rec_energy + self_energy;", first)
    native = remainder[first:last]
    # Keep the original native sum, including its MPI normalization, for all unsupported calls.
    loop = native.index("        for (const auto &c6")
    tail = native.index("\n        }", loop) + len("\n        }")
    sum_loop = native[loop:tail]
    gpu = r"""        if (energy_only && mc_dispersion::gpu_mode && mc_dispersion::gpu_self_valid) {
            self_energy = mc_dispersion::gpu_self_energy;
            ++mc_dispersion::gpu_stats.self;
            if (mc_dispersion::verify_gpu_reciprocal()) {
                double expected = 0.0;
                for (const auto& c6 : sys_c6_long_range_) expected += c6 * c6 * prefac;
                const double error = std::abs(expected - self_energy);
                ++mc_dispersion::gpu_stats.self_checks;
                mc_dispersion::gpu_stats.max_self = std::max(mc_dispersion::gpu_stats.max_self, error);
                if (!std::isfinite(error) || error > 1e-8) throw std::runtime_error("GPU dispersion self correction differs from MBX");
            }
        } else {
"""
    native = native[:loop] + gpu + "\n".join("    " + line for line in sum_loop.splitlines()) + "\n        }" + native[tail:]
    remainder = remainder[:first] + native + remainder[last:]
    function = function[:real] + BEGIN + function[real:reciprocal] + AFTER + remainder + END
    source = source[:begin] + function + source[end:]
    return source.replace('#include "mc_dispersion.inc"', '#include "mc_dispersion.inc"\n#include "local_real_dispersion.inc"')
