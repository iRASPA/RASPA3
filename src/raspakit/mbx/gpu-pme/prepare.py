"""Apply the hooks of RASPA to a working copy of paesanilab/MBX 0e01b75 (1.4.0).

Every build of RASPA with MBX gets the hooks that need nothing but MBX itself: the gradients without mutual
induction (the DIRECT_ONLY of MBX at run time) and the reciprocal dispersion that keeps its transforms. The hooks of
the electrostatics on a device are left out with --without-device-hooks.
"""

import argparse
import hashlib
from pathlib import Path

from prepare_dispersion import HELPME_EDITS, MAKEFILE_EDITS, changes as dispersion_changes, undo_previous_cleanup

from prepare_mixed_pcg import CG_EDITS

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
# The gradients of the energy without mutual induction, -1/2 sum a E^2 of the dipoles a E in the field of the
# permanent charges: those of the charges on each other and on the dipoles, without those of the dipoles on each
# other. MBX has them behind its compile-time DIRECT_ONLY (tools/definitions.h, "for debugging"), which leaves the
# dipole-dipole terms out of the real-space kernels and of the reciprocal gradients. The edits make that a choice
# of the calling thread at run time (mbx/engine.cpp), and add what DIRECT_ONLY does not have: the reciprocal
# virial, which helPME computes for charges and dipoles together as a quadratic form. It takes two more
# reciprocal sums, which are left out when the caller has no use for the virial.
#  - the induced dipoles times a factor of the calling thread, between their solution and the gradients (the
#    first-step dipoles of MBX are 0.8 a E);
#  - a flag of the calling thread, kept by the Electrostatics object for its OpenMP threads and handed to the
#    kernels through their ElectricFieldHolder;
#  - a factor zero on the dipole-dipole terms where the flag is set.
# An edit ("all", old, new) replaces every occurrence (the MPI variants of the routines included).
DIPOLE_EDITS = [
    ("//#define DEBUG",
     'extern "C" double* raspa_mbx_dipole_scale() {\n'
     "    static thread_local double scale = 1.0;\n"
     "    return &scale;\n"
     "}\n\n"
     'extern "C" int* raspa_mbx_direct_only() {\n'
     "    static thread_local int directOnly = 0;  // 1: direct only; 2: and no reciprocal virial is asked for\n"
     "    return &directOnly;\n"
     "}\n\n"),
    ("    CalculateDipoles(precomputedInformation, pme_solver_);\n",
     "    if (const double raspaDipoleScale = *raspa_mbx_dipole_scale(); raspaDipoleScale != 1.0)\n"
     "        for (double& dipole : mu_) dipole *= raspaDipoleScale;\n", "after"),
    ("double Electrostatics::GetElectrostatics(std::vector<double> &grad, std::vector<double> *virial, bool use_ghost) {",
     "\n    raspaDirectOnly_ = *raspa_mbx_direct_only();", "after"),
    # (the switch is of the serial function: the one of MPI does not keep what the last serial call was given)
    ("double Electrostatics::GetElectrostaticsMPIlocal(std::vector<double> &grad, std::vector<double> *virial,\n"
     "                                                 bool use_ghost) {",
     "\n    raspaDirectOnly_ = 0;", "after"),
    ("all", "std::make_shared<ElectricFieldHolder>(maxnmon)",
     "std::make_shared<ElectricFieldHolder>(maxnmon, raspaDirectOnly_)"),
    ("all", "Grad_x += Erec_xx * mu[0] + Erec_xy * mu[1] + Erec_xz * mu[2];",
     "Grad_x += (raspaDirectOnly_ ? 0.0 : 1.0) * (Erec_xx * mu[0] + Erec_xy * mu[1] + Erec_xz * mu[2]);"),
    ("all", "Grad_y += Erec_xy * mu[0] + Erec_yy * mu[1] + Erec_yz * mu[2];",
     "Grad_y += (raspaDirectOnly_ ? 0.0 : 1.0) * (Erec_xy * mu[0] + Erec_yy * mu[1] + Erec_yz * mu[2]);"),
    ("all", "Grad_z += Erec_xz * mu[0] + Erec_yz * mu[1] + Erec_zz * mu[2];",
     "Grad_z += (raspaDirectOnly_ ? 0.0 : 1.0) * (Erec_xz * mu[0] + Erec_yz * mu[1] + Erec_zz * mu[2]);"),
    # V(dipoles) = V(q, q) + V(q, mu) + V(mu, mu): without the last, V(0) + (V(mu) - V(-mu)) / 2
    ("all",
     "                0, charges, dipoles, PMEInstanceD::PolarizationType::Mutual, coords, tmpforces2, drecvirial);\n",
     "                0, charges, dipoles, PMEInstanceD::PolarizationType::Mutual, coords, tmpforces2, drecvirial);\n"
     "            if (raspaDirectOnly_ == 1) {\n"
     "                std::vector<double> raspaDipoles(sys_mu_all_.size(), 0.0);\n"
     "                std::vector<double> raspaWithout(6, 0.0), raspaReversed(6, 0.0);\n"
     "                auto raspaMu = helpme::Matrix<double>(raspaDipoles.data(), nsites_all_, 3);\n"
     "                auto raspaVirialWithout = helpme::Matrix<double>(raspaWithout.data(), 6, 1);\n"
     "                auto raspaVirialReversed = helpme::Matrix<double>(raspaReversed.data(), 6, 1);\n"
     "                pme_solver_.computeEFVRecIsotropicInducedDipoles(\n"
     "                    0, charges, raspaMu, PMEInstanceD::PolarizationType::Mutual, coords, tmpforces2,\n"
     "                    raspaVirialWithout);\n"
     "                for (size_t i = 0; i < raspaDipoles.size(); i++) raspaDipoles[i] = -sys_mu_all_[i];\n"
     "                pme_solver_.computeEFVRecIsotropicInducedDipoles(\n"
     "                    0, charges, raspaMu, PMEInstanceD::PolarizationType::Mutual, coords, tmpforces2,\n"
     "                    raspaVirialReversed);\n"
     "                for (size_t i = 0; i < 6; i++)\n"
     "                    trecvir[i] = raspaWithout[i] + 0.5 * (trecvir[i] - raspaReversed[i]);\n"
     "            }\n"),
]
FILES[ELEC / "electrostatics.cpp"][1].extend(DIPOLE_EDITS)
FILES[ELEC / "electrostatics.h"] = (
    "edf33f4dd207c0a6ea61bffb360143b127dda1756b76f53f014583b1b6bf2f95",
    [("    bool do_grads_;\n", "    int raspaDirectOnly_ = 0;\n", "after")],
)
FILES[ELEC / "fields.h"] = (
    "7f8624a72eb021e005503b9c20ad7176f3add98d6845143bacb276d278a63d9e",
    [("    ElectricFieldHolder(size_t n);\n",
      "    ElectricFieldHolder(size_t n, int directOnly) : ElectricFieldHolder(n) { raspaDirectOnly = directOnly != 0; }\n"
      "    bool raspaDirectOnly = false;\n", "after")],
)
FILES[ELEC / "fields.cpp"] = (
    "2050cfab5ab6ddf07906c3150c3a7c19d15eded58e878157620dc5ccfccc1ccf",
    # (the two gradient kernels are where DIRECT_ONLY is asked for)
    [("all", "#if DIRECT_ONLY\n",
      "const double raspaDipoleDipole = raspaDirectOnly ? 0.0 : 1.0;\n#if DIRECT_ONLY\n"),
     ("all", "const double gx = mu1xmu2x * t3_0", "const double gx = raspaDipoleDipole * (mu1xmu2x * t3_0"),
     ("all", "mu1zmu2z * t3_5;", "mu1zmu2z * t3_5);"),
     ("all", "const double gy = mu1xmu2x * t3_1", "const double gy = raspaDipoleDipole * (mu1xmu2x * t3_1"),
     ("all", "mu1zmu2z * t3_8;", "mu1zmu2z * t3_8);"),
     ("all", "const double gz = mu1xmu2x * t3_2", "const double gz = raspaDipoleDipole * (mu1xmu2x * t3_2"),
     ("all", "mu1zmu2z * t3_9;", "mu1zmu2z * t3_9);")],
)
SYSTEM_CPP = Path("src/bblock/system.cpp")
LI_WATER_EDITS = [
    ('#include "system.h"\n', '#include "../potential/electrostatics/raspa_li_water_trimer_dispatch.h"\n', "after"),
    ('    mbx_j_["MBX"]["threebody_cutoff"] = cutoff3b_;\n',
     '    mbx_j_["MBX"]["gpu_li_water_trimers"] = j["MBX"].is_object() && j["MBX"].value("gpu_li_water_trimers", false);\n', "after"),
    ('    std::vector<double> e3b_pool(num_threads, 0.0);\n',
     '    // One collection per native OpenMP worker. Native clusters, images and exclusions remain authoritative.\n'
     '    const bool li_gpu = !do_grads && mbx_j_.count("MBX") && mbx_j_.at("MBX").value("gpu_li_water_trimers", false);\n'
     '    std::vector<raspa_li_water::Batch> li_batches(li_gpu ? num_threads : 0);\n', "after"),
    ('all', '                        e3b_pool[rank] += e3b::get_3b_energy(m1, m2, m3, nt, xyz1, xyz2, xyz3);\n',
     '                        if (!li_gpu || !li_batches[rank].collect(m1, m2, m3, xyz1, xyz2, xyz3))\n'
     '                            e3b_pool[rank] += e3b::get_3b_energy(m1, m2, m3, nt, xyz1, xyz2, xyz3);\n'),
    ('    return e3b_t;\n', '    if (li_gpu) e3b_t += raspa_li_water::finish(li_batches);\n'),
]

# Native MBX assembles the images, exclusions, coordinate gradients and virial.
LI_WATER_EDITS.extend([
    ('#include "system.h"\n', '#include "../potential/electrostatics/raspa_generated_dispatch.h"\n', "after"),
    ('    mbx_j_["MBX"]["threebody_cutoff"] = cutoff3b_;\n',
     '    mbx_j_["MBX"]["gpu_generated_pip_gradients"] = j["MBX"].is_object() && j["MBX"].value("gpu_generated_pip_gradients", false);\n', "after"),
])
for order, args, grad, cuda_args in [
    (2, "m1, m2, nd, xyz1, xyz2", "grad1, grad2",
     'm1, m2, "", nd, xyz1, xyz2, {}, grad1, grad2, nullptr'),
    (3, "m1, m2, m3, nt, xyz1, xyz2, xyz3", "grad1, grad2, grad3",
     "m1, m2, m3, nt, xyz1, xyz2, xyz3, grad1, grad2, &grad3")
]:
    pool = f"e{order}b_pool[rank]"
    native = f"                        {pool} += e{order}b::get_{order}b_energy({args}, {grad}, &virial);\n"
    LI_WATER_EDITS.append(("all", native,
        '                        if (!(mbx_j_.count("MBX") && mbx_j_.at("MBX").value("gpu_generated_pip_gradients", false)) ||\n'
        f'                            !raspa_pip::gradients({cuda_args}, virial, {pool}))\n'
        + "    " + native))

FILES[SYSTEM_CPP] = ("92042ade4e4f403d89e6b9c0fb9181d8636e88d85ae676749964b030141da25e", LI_WATER_EDITS)

# The edits that do not need the device: applied to every working copy.
PORTABLE = {
    SYSTEM_CPP: LI_WATER_EDITS,
    ELEC / "helpme.h": HELPME_EDITS,
    ELEC / "electrostatics.cpp": DIPOLE_EDITS,
    ELEC / "electrostatics.h": FILES[ELEC / "electrostatics.h"][1],
    ELEC / "fields.h": FILES[ELEC / "fields.h"][1],
    ELEC / "fields.cpp": FILES[ELEC / "fields.cpp"][1],
    Path("src/Makefile.am"): MAKEFILE_EDITS,
}
FILES[ELEC / "electrostatics.cpp"][1].extend(CG_EDITS)
PORTABLE[ELEC / "electrostatics.cpp"] = [*PORTABLE[ELEC / "electrostatics.cpp"], *CG_EDITS]
FILES[ELEC / "helpme.h"][1].extend(HELPME_EDITS)
FRAMEWORK_HEADER_EDIT = ("# FF sources and headers", "elec_headers += potential/electrostatics/framework_field_cuda.h\n\n")
FILES[Path("src/Makefile.am")][1].extend([
    ("# Buckingham sources and headers",
     "elec_headers += potential/electrostatics/mbx_full_solver.hpp potential/electrostatics/mbx_full_dispatch.inc\n\n"),
    ("# Buckingham sources and headers", "elec_headers += potential/electrostatics/electrostatics_dispatch.h\n\n"),
    FRAMEWORK_HEADER_EDIT,
    *MAKEFILE_EDITS,
])


def inserted(anchor, addition, side="before"):
    return anchor + addition if side == "after" else addition + anchor


def done(text, edit):
    if edit[0] == "all":
        if edit[1] not in text:
            raise SystemExit(f"missing source anchor {edit[1]!r}")
        return text.replace(edit[1], edit[2])
    if edit[0] not in text:
        raise SystemExit(f"missing source anchor {edit[0]!r}")
    return text.replace(edit[0], inserted(*edit), 1)


def undone(text, edit):
    if edit[0] == "all":
        return text.replace(edit[2], edit[1])
    return text.replace(inserted(*edit), edit[0], 1)


def apply(source, device=True, cuda_framework=False, fetched=None):
    changes = {}
    for relative, (expected, edits) in FILES.items():
        path = source / relative
        original = path.read_bytes().replace(b"\r\n", b"\n").decode("utf-8")
        # Support a previously prepared copy. Only remove the exact insertions we own.
        pristine = undo_previous_cleanup(original) if relative == ELEC / "helpme.h" else original
        for edit in reversed(edits):
            pristine = undone(pristine, edit)
        if relative == ELEC / "electrostatics.cpp":
            old = 'extern "C" int mbx_gpu_pme_hook_version() { return 1; }\n\n'
            pristine = pristine.replace(old + "//#define DEBUG", "//#define DEBUG", 1)
        if hashlib.sha256(pristine.encode()).hexdigest() != expected and fetched:
            # a copy that an earlier version of this script prepared: start again from the fetched file
            pristine = (fetched / relative).read_bytes().replace(b"\r\n", b"\n").decode("utf-8")
        if hashlib.sha256(pristine.encode()).hexdigest() != expected:
            raise SystemExit(f"{path}: unexpected source. Use a checkout of MBX 0e01b75.")
        patched = pristine
        for edit in edits:
            if (not device and edit not in PORTABLE[relative]) or (not cuda_framework and edit == FRAMEWORK_HEADER_EDIT):
                continue
            patched = done(patched, edit)
        if patched != original:
            changes[path] = patched.encode()
    changes.update(dispersion_changes(source, fetched))
    for local, name in [
        ("generated_dispatch.h", "raspa_generated_dispatch.h"),
        ("full-electrostatics/mixed_real.hpp", "raspa_mixed_real.hpp"),
        ("full-electrostatics/mixed_pcg.hpp", "raspa_mixed_pcg.hpp"),
        ("full-electrostatics/mixed_pcg.inc", "raspa_mixed_pcg.inc"),
        ("li_water_trimer_dispatch.h", "raspa_li_water_trimer_dispatch.h"),
        ("guest_pme_bridge.inc", "guest_pme_bridge.inc"),
        ("guest_pme_cuda.h", "guest_pme_cuda.h"),
        ("framework_field_cuda.h", "framework_field_cuda.h"),
        ("electrostatics_dispatch.h", "electrostatics_dispatch.h"),
        ("full-electrostatics/solver.hpp", "mbx_full_solver.hpp"),
        ("full-electrostatics/dispatch.inc", "mbx_full_dispatch.inc"),
    ]:
        path = source / ELEC / name
        if (not device and name not in {"raspa_li_water_trimer_dispatch.h", "raspa_generated_dispatch.h", "raspa_mixed_pcg.hpp", "raspa_mixed_pcg.inc", "raspa_mixed_real.hpp"}) or (name == "framework_field_cuda.h" and not cuda_framework):
            # a copy of a preparation with the hooks of the device is not left behind
            path.unlink(missing_ok=True)
            continue
        contents = (HERE / local).read_bytes().replace(b"\r\n", b"\n")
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
                      help="Enable the rigid-framework field on the device (the CUDA companion, or the device\n"
                           "electrostatics of RASPA).")
    mode.add_argument("--without-device-hooks", action="store_true",
                        help="Leave out the hooks of the electrostatics on a device.")
    parser.add_argument("--fetched", type=Path,
                        help="The unchanged sources, for the files of a working copy that are not recognized.")
    arguments = parser.parse_args()
    apply(arguments.working_source, not arguments.without_device_hooks, arguments.with_cuda_framework_field,
          arguments.fetched)
