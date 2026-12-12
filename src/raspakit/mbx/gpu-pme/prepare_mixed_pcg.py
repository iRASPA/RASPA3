"""Edits to the serial, scalar CG solve of the pinned MBX source."""
CG_EDITS = [
    ('#include <iomanip>', '\n#define RASPA_MIXED_PCG_DEFINE_API\n#include "raspa_mixed_pcg.hpp"\n#undef RASPA_MIXED_PCG_DEFINE_API', 'after'),
    ('    double residual = 0.0;\n    while (true) {\n'
     '        DipolesCGIterationOptimized(pv, ts2v, precomputedInformation, pme_solver_);',
     '    bool raspaPCGSolved = false;\n#include "raspa_mixed_pcg.inc"\n'),
    ('    while (true) {\n        DipolesCGIterationOptimized(pv, ts2v, precomputedInformation, pme_solver_);',
     '    if (!raspaPCGSolved)\n'),
]

# Same loop prefix in serial and MPI-local. The thread-local action is set
# exclusively around a serial PCG matvec. All other calls still use MBX.
_DIPOLE_LOOP = (
    "    fi_mon1 = 0;\n\n    // Thole damping aDD intermolecular is always 0.055\n    aDD = 0.055;\n"
    "    for (size_t mt1 = 0; mt1 < mon_type_count_.size(); mt1++) {\n        size_t ns1 = sites_[fi_mon1];"
)
CG_EDITS.append(("all", _DIPOLE_LOOP, _DIPOLE_LOOP.replace("    for (size_t mt1",
                  "    if (!raspa_mixed_pcg::realField(in_v, out_v))\n    for (size_t mt1")))
