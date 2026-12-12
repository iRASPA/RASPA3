PACKED_DISPERSION_SHA = "558f07064ff7d8266dd0d1ac131c54a8fdaff7f4545099c8e36bd80b57be9d29"
LEGACY_PACKED_SHA = '0c78296141e9bd05f4eb3617cc94995095914039c276d90c8e68b30f13178a71'
"""Prepare the optional, CPU-compatible reciprocal dispersion path for MBX 1.4.0."""
import argparse
import hashlib
from pathlib import Path
from prepare_local_dispersion import add_local_dispersion

HERE = Path(__file__).resolve().parent
HELPME = Path("src/potential/electrostatics/helpme.h")
MAKEFILE = Path("src/Makefile.am")
SYSTEM = Path("src/bblock/system.h")
DISPERSION = Path("src/potential/dispersion/dispersion.cpp")
PRIVATE_HEADER = DISPERSION.parent / "mc_dispersion.inc"
MESH_HEADER = HELPME.parent / "raspa_mesh_delta.inc"  # included in the class body of helPME's PMEInstance

HELPME_SHA = "ca4e005435bb8c1d5b9946f142ff68a4dc5f6ad28dae98b96a1fff1663638c54"
MAKEFILE_SHA = "329b19ac7cc52d2b42d4c106aba34fd17696b7cdcf60814fff63773d197ce47f"
SYSTEM_SHA = "9700898f91bd6e33923e1d931155a9974ef8bc18d1dcc58a4ac620e1ba586024"
DISPERSION_SHA = "a140b56ce1cec0ebc55d4d0e9607ea8578029fa43b96927144a04d6a1842f6e8"
PREVIOUS_DISPERSION_SHA = "edfe29d140a3a3ba82b6a8b8c5e359d02149c77fe6f1d9ada56a5b7a12a1cd40"

PREPARED_DISPERSION_SHA = "8106d8ceaddad9587df42887efb45b9988f8d351a0f761efc9dc33a06ddb57e1"
LEGACY_PREPARED_SHA = "ce0d04842ea4dbdf0012ee0c406a5e2d7b8efb90625d5be067e7f74bf020871f"

# All helpme.h users must preserve other live double-precision FFTW plans.
# Individual plan destruction is unchanged. Other precisions retain FFTW cleanup.
_CLEANUP_CALL = "        typeinfo::CleanupFFTW();"
_CLEANUP_COMMENT = "        // fftw_cleanup invalidates other owners' live plans process-wide.\n"
_PREVIOUS_CLEANUP = _CLEANUP_COMMENT + "        if (std::is_same<Real, double>::value && raspaDispersionEnergyOnly()) return;\n"


# The planner of FFTW is not thread safe, and the plans of every PMEInstance<double> now stay alive: planning is
# serialized for every caller. (An earlier overlay locked only for energy-only dispersion.)
_PLANNER_LOCK = "    std::unique_lock<std::mutex> lock(planner);\n"
_PREVIOUS_PLANNER_LOCK = ("    std::unique_lock<std::mutex> lock(planner, std::defer_lock);\n"
                          "    if (raspaDispersionEnergyOnly()) lock.lock();\n")


# The energy-only reciprocal dispersion is the default; MBX_DISPERSION_ENERGY_ONLY=0 asks for the routine of MBX.
# (An earlier overlay used it only for MBX_DISPERSION_ENERGY_ONLY=1.)
_ENERGY_ONLY = '        return !value || std::strcmp(value, "0") != 0;\n'
_PREVIOUS_ENERGY_ONLY = '        return value && std::strcmp(value, "1") == 0;\n'


_PLANNER = ("    // (never destroyed: a thread that ends after the statics of the process still destroys its plans)\n"
            "    static std::mutex& planner = *new std::mutex;\n")
_PREVIOUS_PLANNER = "    static std::mutex planner;\n"


def undo_previous_cleanup(text):
    """Accept the earlier overlays: live plans protected, and planning locked, only for energy-only dispersion,
    which was used only on request."""
    return (text.replace(_PREVIOUS_CLEANUP + _CLEANUP_CALL, _CLEANUP_CALL, 1)
                .replace(_PREVIOUS_PLANNER_LOCK, _PLANNER_LOCK, 1)
                .replace(_PREVIOUS_ENERGY_ONLY, _ENERGY_ONLY, 1)
                .replace(_PREVIOUS_PLANNER, _PLANNER, 1))


HELPME_EDITS = [
    ('#include <fftw3.h>\n// #include "memory.h"', "#include <cstdlib>\n#include <cstring>\n#include <mutex>\n"),
    ("/*!\n * \\brief The FFTWTypes class is a placeholder", """inline bool raspaDispersionEnergyOnly() {
    static const bool enabled = [] {
        const char* value = std::getenv("MBX_DISPERSION_ENERGY_ONLY");
        return !value || std::strcmp(value, "0") != 0;
    }();
    return enabled;
}

inline std::unique_lock<std::mutex> raspaFFTWPlannerLock() {
    // (never destroyed: a thread that ends after the statics of the process still destroys its plans)
    static std::mutex& planner = *new std::mutex;
    std::unique_lock<std::mutex> lock(planner);
    return lock;
}

"""),
    ("        forwardPlan_ =\n            typeinfo::MakeComplexToComplexPlan(",
     "        auto raspaPlannerLock = raspaFFTWPlannerLock();\n"),
    ("        typeinfo::DestroyPlan(forwardPlan_);", "        auto raspaPlannerLock = raspaFFTWPlannerLock();\n"),
    (_CLEANUP_CALL, _CLEANUP_COMMENT + "        if (std::is_same<Real, double>::value) return;\n"),
    # the mesh potential, kernel and site splines for the energy of moved sites (dispersion/mesh_delta.inc)
    ("    /*!\n     * \\brief Runs a PME reciprocal space calculation, computing energies.\n",
     '#include "raspa_mesh_delta.inc"\n\n'),
]
# (helpme.h is installed, and includes raspa_mesh_delta.inc: an installation needs it next to it)
MAKEFILE_EDITS = [
    ("# Buckingham sources and headers", "elec_headers += potential/electrostatics/raspa_model_traits.hpp\n\n"),
    ("# Buckingham sources and headers", "disp_headers += potential/dispersion/local_real_dispersion.inc potential/dispersion/reciprocal_dispersion_api.hpp\n\n"),
    ("# Buckingham sources and headers", "disp_headers += potential/dispersion/mc_dispersion.inc\n\n"),
    ("# Buckingham sources and headers", "elec_headers += potential/electrostatics/raspa_mesh_delta.inc\n\n"),
]
SYSTEM_EDITS = [
    ("#include <vector>", '#define MBX_HAS_RASPA_LOCAL_DISPERSION 1\nextern "C" int raspa_mbx_set_local_real_dispersion(int);\nextern "C" int raspa_mbx_set_dispersion_profile(int);\nextern "C" int raspa_mbx_set_gpu_reciprocal_dispersion(int);\n\n'),
    ("#include <vector>", '#define MBX_HAS_RASPA_MC_DISPERSION 1\nextern "C" double raspa_mbx_mc_dispersion(void* system);\n\n'),
    # (its own name: an installation of an earlier preparation has the energy and not this)
    ("#include <vector>", '#define MBX_HAS_RASPA_MC_DISPERSION_FORGET 1\nextern "C" void raspa_mbx_mc_dispersion_forget();\n\n'),
]

def contents(path):
    return path.read_bytes().replace(b"\r\n", b"\n").decode("utf-8")

def digest(value):
    return hashlib.sha256(value.encode("utf-8")).hexdigest()

def undo_prefixes(text, edits):
    for anchor, prefix in reversed(edits):
        text = text.replace(prefix + anchor, anchor, 1)
    return text

def insert_prefixes(text, edits):
    for anchor, prefix in edits:
        if anchor not in text:
            raise ValueError(f"Missing MBX source anchor {anchor!r}")
        text = text.replace(anchor, prefix + anchor, 1)
    return text

def require_digest(path, value, expected):
    if digest(value) != expected:
        raise ValueError(f"{path}: unexpected source. Use the pinned MBX 0e01b75 checkout.")

def reciprocal_source(original):
    original = original.replace("namespace disp {", '#include "mc_dispersion.inc"\n\nnamespace disp {', 1)
    entry = original.index("void Dispersion::CalculateDispersion(bool")
    first = original.index("        helpme::PMEInstance<double> pme_solver_;", entry)
    geometry = original.index("        // Compute the reciprocal space terms", first)
    setup = original.index("        pme_solver_.setup(", geometry)
    matrices = original.index("        // N.B.", setup)
    forces = original.index("        auto forces =", matrices)
    end = original.index("        // The Ewald self energy", forces)
    legacy = original[first:geometry] + original[setup:matrices] + original[forces:end]
    legacy = legacy.replace("double rec_energy =", "rec_energy =", 1)
    legacy = "".join(("    " + line if line.strip() else line) for line in legacy.splitlines(keepends=True))
    branch = """        double rec_energy;
        if (mc_dispersion::energy_requested && !do_grads_ && !do_field_) {
            if (mc_dispersion::statistics_enabled()) ++mc_dispersion::counts.energy_only;
            auto& solver = mc_dispersion::cache.acquire({{A, B, C, alpha, beta, gamma}, {grid_A, grid_B, grid_C},
                                                          user_fft_grid_, ewald_alpha_, pme_spline_order_, nthreads});
            // Source parameters and coordinates are reassigned for every call, including population changes.
            rec_energy = solver.computeERec(0, params, coords);
        } else {
            if (mc_dispersion::statistics_enabled()) ++mc_dispersion::counts.legacy;
"""
    return original[:first] + original[geometry:setup] + original[matrices:forces] + branch + legacy + "        }\n" + original[end:]

def changes(source, fetched=None):
    """Return pending private/header/source edits. The caller applies shared header/Automake edges separately.

    With `fetched` (the sources as they were fetched), a file that an earlier version of this script prepared and
    that this version can not take back to the pinned text starts again from the fetched one.
    """
    updates = {}
    system = source / SYSTEM
    current = contents(system)
    pristine = undo_prefixes(current, SYSTEM_EDITS)
    if digest(pristine) != SYSTEM_SHA and fetched:
        pristine = contents(fetched / SYSTEM)
    require_digest(system, pristine, SYSTEM_SHA)
    updated = insert_prefixes(pristine, SYSTEM_EDITS)
    if updated != current:
        updates[system] = updated.encode()
    dispersion = source / DISPERSION
    current = contents(dispersion)
    from packed_dispersion import packed_source
    # Upgrade only the two pinned pre-traits overlays. Verify the entire transformed file below.
    if digest(current) in (LEGACY_PREPARED_SHA, LEGACY_PACKED_SHA):
        current = current.replace('(mon_id_[0]=="h2o" || mon_id_[0]=="co2" || mon_id_[0]=="co2cm590")',
                                  'raspa_mbx::modelTraits(mon_id_[0]).known()', 1)
        if digest(current) == PACKED_DISPERSION_SHA:
            updates[dispersion] = current.encode()
    if digest(current) == PACKED_DISPERSION_SHA:
        current = None
    if current is not None and digest(current) != PREPARED_DISPERSION_SHA:
        if digest(current) == PREVIOUS_DISPERSION_SHA:
            updated = add_local_dispersion(current)
        else:
            if digest(current) != DISPERSION_SHA and fetched:
                current = contents(fetched / DISPERSION)
            require_digest(dispersion, current, DISPERSION_SHA)
            updated = add_local_dispersion(reciprocal_source(current))
        require_digest(dispersion, updated, PREPARED_DISPERSION_SHA)
        updates[dispersion] = packed_source(updated).encode()
    elif current is not None:
        updates[dispersion] = packed_source(current).encode()
    if dispersion in updates:
        require_digest(dispersion, updates[dispersion].decode(), PACKED_DISPERSION_SHA)
    # Both the portable dispersion hook and the device solver use the same model definitions.
    traits = source / HELPME.parent / "raspa_model_traits.hpp"
    definitions = contents(HERE.parent / "model_traits.hpp")
    if not traits.exists() or contents(traits) != definitions:
        updates[traits] = definitions.encode()
    # (the headers are ours: a copy of an earlier version is replaced)
    for private, name in ((source / PRIVATE_HEADER, PRIVATE_HEADER.name), (source / MESH_HEADER, "mesh_delta.inc"),
                          (dispersion.parent / "local_real_dispersion.inc", "local_real_dispersion.inc"),
                          (dispersion.parent / "reciprocal_dispersion_api.hpp", "reciprocal_dispersion_api.hpp")):
        code = contents(HERE / "dispersion" / name)
        if not private.exists() or contents(private) != code:
            updates[private] = code.encode()
    return updates

def standalone(source):
    updates = changes(source)
    for relative, expected, edits in ((HELPME, HELPME_SHA, HELPME_EDITS), (MAKEFILE, MAKEFILE_SHA, MAKEFILE_EDITS)):
        path = source / relative
        current = contents(path)
        preimage = undo_previous_cleanup(current) if relative == HELPME else current
        without_dispersion = undo_prefixes(preimage, edits)
        if digest(without_dispersion) != expected:
            # A previously prepared GPU tree also receives the two portable hooks.
            # Retain its own insertions, verifying the pinned preimage before applying ours.
            from prepare import FILES
            gpu_edits = [edit for edit in FILES[relative][1] if edit not in edits]
            require_digest(path, undo_prefixes(without_dispersion, gpu_edits), expected)
        updated = insert_prefixes(without_dispersion, edits)
        if updated != current:
            updates[path] = updated.encode()
    return updates

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("working_source", type=Path)
    parser.add_argument("--check", action="store_true", help="Verify the installed overlay without modifying the tree.")
    args = parser.parse_args()
    try:
        updates = standalone(args.working_source)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    if args.check and updates:
        parser.exit(1, "Dispersion overlay has pending changes.\n")
    for path, data in updates.items():
        path.write_bytes(data)
