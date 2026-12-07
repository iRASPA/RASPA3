"""Apply the CUDA-PME hooks to a working copy of paesanilab/MBX 0e01b75 (1.4.0)."""

import argparse
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ELEC = Path("src/potential/electrostatics")
FILES = {
    ELEC / "helpme.h": (
        "ca4e005435bb8c1d5b9946f142ff68a4dc5f6ad28dae98b96a1fff1663638c54",
        [
            ("#include <algorithm>", '#include <type_traits>\n#include "guest_pme_cuda.h"\n'),
            ("    /*!\n     * \\brief Runs a PME reciprocal space calculation, computing the potential and, optionally, its derivatives as",
             '#include "guest_pme_bridge.inc"\n\n'),
            ("        // Note: we're calling the version of spread parameters that computes its own splines here.",
             "        if (tryCudaPotential(parameterAngMom, onlyOneShellForInput, parameters, coordinates, gridPoints,\n"
             "                             derivativeLevel, onlyOneShellForOutput, potential, virial)) return;\n"),
        ],
    ),
    ELEC / "electrostatics.cpp": (
        "452d43e3134df76234cec46a6badf286bed5c4c65c616d1a076ae44870040c80",
        [("//#define DEBUG", 'extern "C" int mbx_gpu_pme_hook_version() { return 1; }\n\n')],
    ),
    Path("src/Makefile.am"): (
        "329b19ac7cc52d2b42d4c106aba34fd17696b7cdcf60814fff63773d197ce47f",
        [("# Dispersion sources and headers",
          "elec_headers += potential/electrostatics/guest_pme_cuda.h potential/electrostatics/guest_pme_bridge.inc\n\n")],
    ),
}


def apply(source):
    changes = {}
    for relative, (expected, edits) in FILES.items():
        path = source / relative
        original = path.read_bytes().replace(b"\r\n", b"\n").decode("utf-8")
        # Support a previously prepared copy. Only remove the exact insertions we own.
        pristine = original
        for anchor, prefix in reversed(edits):
            pristine = pristine.replace(prefix + anchor, anchor, 1)
        if hashlib.sha256(pristine.encode()).hexdigest() != expected:
            raise SystemExit(f"{path}: unexpected source. Use a checkout of MBX 0e01b75.")
        patched = pristine
        for anchor, prefix in edits:
            if anchor not in patched:
                raise SystemExit(f"{path}: missing source anchor {anchor!r}")
            patched = patched.replace(anchor, prefix + anchor, 1)
        if patched != original:
            changes[path] = patched.encode()
    for name in ("guest_pme_bridge.inc", "guest_pme_cuda.h"):
        path = source / ELEC / name
        contents = (HERE / name).read_bytes()
        if not path.exists() or path.read_bytes() != contents:
            changes[path] = contents
    for path, contents in changes.items():
        path.write_bytes(contents)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("working_source", type=Path)
    apply(parser.parse_args().working_source)
