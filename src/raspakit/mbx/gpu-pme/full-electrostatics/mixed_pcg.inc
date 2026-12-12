    // Included in the non-MPI MBX CG solver after the native initial residual.
    // Keep all model specific exclusions, damping, reciprocal and external-field
    // terms in MBX. Only the preconditioner uses the intramolecular real block.
    if (raspa_mixed_pcg::statistics().enabled) {
        auto& pcgStats = raspa_mixed_pcg::statistics();
        const auto attemptPCG = [&]() -> bool {
            if (mpi_initialized_ || do_grads_ || sites_.empty() || !nsites3 || mu_.size() != nsites3 ||
                Efq_.size() < nsites3 || pol_sqrt_.size() < nsites3 || xyz_.size() < nsites3 ||
                polfac_.size() < nsites_ || mon_id_.size() < sites_.size()) return false;
            using raspa_mixed_pcg::Vector;
            raspa_mixed_pcg::Preconditioner preconditioner;
            Vector basis(nsites3, 0.), unused(nsites3, 0.), work(nsites3), rhs(nsites3);
            for (size_t k = 0; k < nsites3; ++k) rhs[k] = pol_sqrt_[k] * Efq_[k];
            excluded_set_type ex12, ex13, ex14;
            // Use the same pair routine as ComputeDipoleFieldOptimized.
            // For each pair three unit dipoles give the 3 x 3 real tensor.
            ElectricFieldHolder field(sites_.size());
            const auto fill = [&](size_t first, size_t site, size_t m, raspa_mixed_pcg::Block& block) {
                const size_t n = block.stride, ns = block.dim / 3;
                if (!m) systools::GetExcluded(mon_id_[first], mon_j_, ex12, ex13, ex14);
                double* xyz = xyz_.data() + 3 * site;
                double* unit = basis.data() + 3 * site;
                for (size_t i = 0; i < ns; ++i) {
                    for (size_t j = i + 1; j < ns; ++j) {
                        const double weight = -pol_sqrt_[block.base + 3*i*n] * pol_sqrt_[block.base + 3*j*n];
                        if (!weight) continue;
                        const double a = systools::GetAdd(systools::IsExcluded(ex12,i,j),
                            systools::IsExcluded(ex13,i,j), systools::IsExcluded(ex14,i,j), mon_id_[first]);
                        double fac = polfac_[site+i] * polfac_[site+j];
                        const double inv = fac > constants::EPS ? 1.0 / std::pow(fac, 1.0 / 6.0) : 0.;
                        const double damping = fac > constants::EPS ? inv * inv * inv * inv : BIGNUM;
                        for (size_t col = 0; col < 3; ++col) {
                            double t[3]{};
                            unit[(3*j + col)*n + m] = 1.;
                            field.CalcDipoleElecField(xyz, xyz, unit, unit, m, m, m+1, n, n, i, j,
                                damping, a, unused.data() + 3 * site, t, t+1, t+2, ewald_alpha_, use_pbc_,
                                box_, box_inverse_, cutoff_, false, islocal_, first + m, first);
                            unit[(3*j + col)*n + m] = 0.;
                            for (size_t row = 0; row < 3; ++row)
                                block.lower[(3*j+col)*block.dim + 3*i+row] = weight * t[row];
                        }
                    }
                }
                return true;
            };
            if (!preconditioner.build(mon_type_count_, sites_, nsites3, fill)) return false;
            raspa_mixed_pcg::RealSession real;
            real.initialize(mon_type_count_, sites_, precomputedInformation, nsites3, !external_charge_.empty());
            raspa_mixed_pcg::RealScope active(&real);
            const auto multiply = [&](const Vector& in, Vector& out) {
                // MBX rescales its argument in place. Keep the PCG vectors intact.
                work = in;
                DipolesCGIterationOptimized(work, out, precomputedInformation, pme_solver_);
            };
            size_t steps = 0;
            if (!raspa_mixed_pcg::solve(preconditioner, rhs, rv, tolerance_, maxit_, multiply, mu_, steps))
                return false;
            pcgStats.iterations += steps;
            return true;
        };
        raspaPCGSolved = attemptPCG();
        if (raspaPCGSolved) ++pcgStats.calls;
        else ++pcgStats.fallbacks;
    }
