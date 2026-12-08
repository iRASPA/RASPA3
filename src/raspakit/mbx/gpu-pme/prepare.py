"""Apply the hooks of RASPA to a working copy of paesanilab/MBX 0e01b75 (1.4.0).

Every build of RASPA with MBX gets the hooks that need nothing but MBX itself: the scale of the induced dipoles
(the gradients without mutual induction) and the reciprocal dispersion that keeps its transforms. The hooks of
the electrostatics on a device are left out with --without-device-hooks.
"""

import argparse
import hashlib
from pathlib import Path

from prepare_dispersion import HELPME_EDITS, MAKEFILE_EDITS, changes as dispersion_changes, undo_previous_cleanup

HERE = Path(__file__).resolve().parent
ELEC = Path("src/potential/electrostatics")
FILES = {
    ELEC / "helpme.h": (
        "ca4e005435bb8c1d5b9946f142ff68a4dc5f6ad28dae98b96a1fff1663638c54",
        [
            ("#include <array>", "#include <atomic>\n"),
            ("    }\n\n    /*!\n     * \\return FFT grid dimension used; must be called after setup.",
             "        warnIfDistortedMesh();\n"),
            ("#include <algorithm>", '#include <type_traits>\n#include "guest_pme_cuda.h"\n'),
            ("    /*!\n     * \\brief Runs a PME reciprocal space calculation, computing the potential and, optionally, its derivatives as",
             '#include "guest_pme_bridge.inc"\n\n'),
            ("        // Note: we're calling the version of spread parameters that computes its own splines here.",
             "        if (tryCudaPotential(parameterAngMom, onlyOneShellForInput, parameters, coordinates, gridPoints,\n"
             "                             derivativeLevel, onlyOneShellForOutput, potential, virial)) return;\n"),
            # setupCalculationMetadata, conventional PME: do not build the FFTW plans and workspaces for the device.
            ("                fftHelperA_ = FFTWWrapper<Real>(gridDimensionA_);\n",
             "                if (cudaDeferCpuBackend()) {\n"
             "                    scratchSize = 0;\n"
             "                } else {\n"),
            ("            }\n\n            // std::cout << \"  myNodeRankABC= \" <<",
             "                }\n"),
            # spreadParameters: a CPU entry point (computeERec, computeEFRec, computeEFVRec, user code).
            ("        Real *realGrid = reinterpret_cast<Real *>(workSpace1_.data());\n        updateAngMomIterator(parameterAngMom);\n",
             "        cudaRestoreCpuBackend();\n"),
            # forwardTransform and inverseTransform: public calls that can take a grid that the caller owns.
            ("        Real *__restrict__ realCBA;\n        Complex *__restrict__ buffer1, *__restrict__ buffer2;\n",
             "        cudaRestoreCpuBackend();\n"),
            ("        Complex *__restrict__ buffer1, *__restrict__ buffer2;\n        // Setup scratch, taking care not to overwrite the convolved grid.\n",
             "        cudaRestoreCpuBackend();\n"),
        ],
    ),
    ELEC / "electrostatics.cpp": (
        "452d43e3134df76234cec46a6badf286bed5c4c65c616d1a076ae44870040c80",
        [
            ('#include "potential/electrostatics/electrostatics.h"', '\n#include "mbx_full_solver.hpp"', "after"),
            ("double Electrostatics::GetElectrostatics(std::vector<double> &grad, std::vector<double> *virial, bool use_ghost) {",
             '\n#include "mbx_full_dispatch.inc"', "after"),
            ("//#define DEBUG", 'extern "C" int mbx_gpu_pme_hook_version() { return MBX_GPU_PME_ABI_VERSION; }\n\n')],
    ),
    Path("src/Makefile.am"): (
        "329b19ac7cc52d2b42d4c106aba34fd17696b7cdcf60814fff63773d197ce47f",
        [("# Dispersion sources and headers",
          "elec_headers += potential/electrostatics/guest_pme_cuda.h potential/electrostatics/guest_pme_bridge.inc\n\n")],
    ),
}
# The induced dipoles of MBX times a factor of the calling thread, between their solution and the gradients. The
# gradient of MBX is a polynomial in the dipoles (charge-charge, charge-dipole, dipole-dipole), so that the terms
# are separated by evaluating it for scaled dipoles: mbx/engine.cpp takes the charge-dipole term of the dipoles in
# the field of the permanent charges this way, which is the gradient of the direct polarization.
DIPOLE_EDITS = [
    ("//#define DEBUG",
     'extern "C" double* raspa_mbx_dipole_scale() {\n'
     "    static thread_local double scale = 1.0;\n"
     "    return &scale;\n"
     "}\n\n"),
    ("    CalculateDipoles(precomputedInformation, pme_solver_);\n",
     "    if (const double raspaDipoleScale = *raspa_mbx_dipole_scale(); raspaDipoleScale != 1.0)\n"
     "        for (double& dipole : mu_) dipole *= raspaDipoleScale;\n", "after"),
]
FILES[ELEC / "electrostatics.cpp"][1].extend(DIPOLE_EDITS)
# The edits that do not need the device: applied to every working copy.
PORTABLE = {
    ELEC / "helpme.h": HELPME_EDITS,
    ELEC / "electrostatics.cpp": DIPOLE_EDITS,
    Path("src/Makefile.am"): MAKEFILE_EDITS,
}
FILES[ELEC / "helpme.h"][1].extend(HELPME_EDITS)
FRAMEWORK_HEADER_EDIT = ("# FF sources and headers", "elec_headers += potential/electrostatics/framework_field_cuda.h\n\n")
FILES[Path("src/Makefile.am")][1].extend([
    ("# Buckingham sources and headers",
     "elec_headers += potential/electrostatics/mbx_full_solver.hpp potential/electrostatics/mbx_full_dispatch.inc\n\n"),
    FRAMEWORK_HEADER_EDIT,
    *MAKEFILE_EDITS,
])


def inserted(anchor, addition, side="before"):
    return anchor + addition if side == "after" else addition + anchor


def apply(source, device=True, cuda_framework=False):
    changes = {}
    for relative, (expected, edits) in FILES.items():
        path = source / relative
        original = path.read_bytes().replace(b"\r\n", b"\n").decode("utf-8")
        # Support a previously prepared copy. Only remove the exact insertions we own.
        pristine = undo_previous_cleanup(original) if relative == ELEC / "helpme.h" else original
        for edit in reversed(edits):
            pristine = pristine.replace(inserted(*edit), edit[0], 1)
        if relative == ELEC / "electrostatics.cpp":
            old = 'extern "C" int mbx_gpu_pme_hook_version() { return 1; }\n\n'
            pristine = pristine.replace(old + "//#define DEBUG", "//#define DEBUG", 1)
        if hashlib.sha256(pristine.encode()).hexdigest() != expected:
            raise SystemExit(f"{path}: unexpected source. Use a checkout of MBX 0e01b75.")
        patched = pristine
        for edit in edits:
            if (not device and edit not in PORTABLE[relative]) or (not cuda_framework and edit == FRAMEWORK_HEADER_EDIT):
                continue
            anchor = edit[0]
            if anchor not in patched:
                raise SystemExit(f"{path}: missing source anchor {anchor!r}")
            patched = patched.replace(anchor, inserted(*edit), 1)
        if patched != original:
            changes[path] = patched.encode()
    changes.update(dispersion_changes(source))
    for local, name in [
        ("guest_pme_bridge.inc", "guest_pme_bridge.inc"),
        ("guest_pme_cuda.h", "guest_pme_cuda.h"),
        ("framework_field_cuda.h", "framework_field_cuda.h"),
        ("full-electrostatics/solver.hpp", "mbx_full_solver.hpp"),
        ("full-electrostatics/dispatch.inc", "mbx_full_dispatch.inc"),
    ] if device else []:
        if name == "framework_field_cuda.h" and not cuda_framework:
            continue
        path = source / ELEC / name
        contents = (HERE / local).read_bytes()
        if name == "guest_pme_cuda.h" and cuda_framework:
            contents = b"#define MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD 1\n" + contents
        if not path.exists() or path.read_bytes() != contents:
            changes[path] = contents
    for path, contents in changes.items():
        path.write_bytes(contents)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("working_source", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--with-cuda-framework-field", action="store_true",
                      help="Enable the rigid-framework field in the external CUDA companion.")
    mode.add_argument("--without-device-hooks", action="store_true",
                        help="Leave out the hooks of the electrostatics on a device.")
    arguments = parser.parse_args()
    apply(arguments.working_source, not arguments.without_device_hooks, arguments.with_cuda_framework_field)
