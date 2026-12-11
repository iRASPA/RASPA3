    // Included at entry to MBX Electrostatics::GetElectrostatics.
    if (mbx_full_electrostatics::ScalarScope::activeFlag()) {
        static thread_local mbx_full_electrostatics::Stats stats;
        const bool exact = dip_method_ == "cg";
        const bool reference = dip_method_ == "iter" && tolerance_ == 1.e60;
        const bool oneType = mon_type_count_.size() == 1 && nmon_total_ > 0 &&
                             mon_type_count_.front().second == nmon_total_ && nmon_total_ < (INT_MAX - 128)/12;
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
        const bool deviceFramework = &mbx_gpu_framework_field_active && mbx_gpu_framework_field_active() != nullptr;
#else
        constexpr bool deviceFramework = false;
#endif
        const bool water = !deviceFramework && oneType && mon_type_count_.front().first == "h2o" && nmon_total_ <= 512 &&
                           nsites_ == 4*nmon_total_ && !mon_j_.contains("h2o") &&
                           external_phi_.empty() && external_ef_.empty();
        const bool co2 = oneType &&
                          (mon_type_count_.front().first == "co2" || mon_type_count_.front().first == "co2cm590") &&
                         nsites_ == 3*nmon_total_ && !mon_j_.contains(mon_type_count_.front().first) &&
                         ((external_phi_.size() == nsites_ && external_ef_.size() == 3*nsites_) ||
                          (deviceFramework && external_phi_.empty() && external_ef_.empty()));
        if ((water || co2) && !do_grads_ && !use_ghost && !mpi_initialized_ && use_pbc_ &&
            external_charge_.empty() && external_def_.empty() && external_dmui_.empty() &&
            (exact || reference) && tolerance_ > 0 && std::isfinite(tolerance_) && maxit_ > 0 && maxit_ < INT_MAX &&
            ewald_alpha_ > 0 && std::isfinite(ewald_alpha_) && pme_spline_order_ == 6 &&
            aCC_ == 0.4 && aCD_ == 0.4 && aDD_ == 0.055 &&
            mbx_full_electrostatics::supportedCell(box_, box_inverse_, cutoff_, water)) {
            static thread_local mbx_full_electrostatics::MeshCache meshes;
            const auto* cached =
                meshes.acquire(box_ABCabc_, ewald_alpha_, pme_grid_density_, pme_spline_order_, user_fft_grid_);
            if (cached &&
                (!exact || (water ? mbx_full_water_reserve_pairs(static_cast<int>(nsites_))
                                  : mbx_full_co2_reserve_pairs(static_cast<int>(nsites_))))) {
                const auto& mesh = *cached;
                double permanent = 0, external = 0, induced = 0, residual = 0;
                int steps = 0;
                const int n = static_cast<int>(nmon_total_);
                if (water) {
                    mbx_full_water(n, sys_xyz_.data(), sys_chg_.data(), pol_.data(), polfac_.data(), box_.data(),
                        mesh.grid.data(), mesh.influence(), pme_spline_order_, cutoff_, ewald_alpha_, aCC_, g34_,
                        constants::COULOMB, tolerance_, static_cast<int>(maxit_), exact, &permanent, &induced,
                        &steps, &residual);
                } else {
                    mbx_full_co2(n, sys_xyz_.data(), sys_chg_.data(), pol_.data(), polfac_.data(), box_.data(),
                        box_inverse_.data(), deviceFramework ? nullptr : external_phi_.data(),
                        deviceFramework ? nullptr : external_ef_.data(), mesh.grid.data(),
                        mesh.influence(), pme_spline_order_, cutoff_, ewald_alpha_, aCC_, g34_, constants::COULOMB,
                        tolerance_, static_cast<int>(maxit_), exact, &permanent, &external, &induced, &steps, &residual);
                }
                if (!std::isfinite(permanent) || !std::isfinite(external) || !std::isfinite(induced) ||
                    !std::isfinite(residual) || residual < 0 || steps < 0 || (exact && residual >= tolerance_))
                    throw std::runtime_error("Invalid energy or unconverged dipoles in full GPU electrostatics");

                Eperm_ = permanent;
                Eperm_ext_ = external;
                Eind_ = induced;
                // SetNewParameters cleared has_energy_. The three scalar getters above
                // do not require a populated native dipole/field cache.
                std::copy_n(mesh.grid.begin(), 3, stats.grid);
                if (water) ++(exact ? stats.waterExact : stats.waterReference);
                else ++(exact ? stats.co2Exact : stats.co2Reference);
                if (exact) {
                    stats.iterations += steps;
                    stats.maxResidual = std::max(stats.maxResidual, residual);
                }
                return Eperm_ + Eind_;
            }
        }
        if (deviceFramework) throw mbx_full_electrostatics::FrameworkNeedsSiteFields{};
        ++stats.fallback;
    }
