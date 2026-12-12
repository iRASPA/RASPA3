"""Inventory the native MBX 0e01b75 energy selectors, without exporting fit data.

Run with the MBX source root as the sole argument to emit JSON. Entries describe
fitted terms in the source. A particular calculation can still disable a term
through its cutoffs, ignore lists, or compile-time configuration.
"""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import re


# The regular expressions below are specific to the pinned selector grammar.
# Fail closed on changed conditionals, includes or preprocessor guards.
_LAYOUT = "450cc2b903ac33acdfdb7e6d724019adc9dfab590419022e1df43191063b3274"
_DISPATCH = {
    1: "7f39bfaeb091ece2cbe8e1a7c4096fad9beb9ae0a458c7f90625988ac02e7cf6",
    2: "5f0a77f6281c253f2241a861005cb33bb3645b485ca6c4ae8c7b20bb0e5ca929",
    3: "aca4d24d8bfddcf3d791aca9adc79ad9876bfc9824bc19817c15b05f1b469b65",
    4: "a50a77e341c7f3fda85a9de459b5a6409e2db103642aee6b190a2290095108e8",
}
_TEST_IDS = {"dp1", "dp1p", "dp2", "dummy", "h4_dummy"}
_SPECIAL_HOLDERS = {
    "x2o::x2b_v9x": "x2b-v9x",
    "x2o::x3b_v2x": "x3b-v2x",
    "h2o_ion::x2b_h2o_ion_v2x": "x2b-A1B2Z2_C-v1x",
    "x3b_h2o_ion_v1x_deg4_filtered": "x3b-h2o-ion-v1x-deg4-filtered",
}


def _checked(path, digest):
    text = path.read_text(encoding="utf-8")
    if hashlib.sha256(text.encode()).hexdigest() != digest:
        raise ValueError(f"Unaudited MBX selector {path}, expected MBX 0e01b75")
    return text


def _holder(order, body):
    if "ps::pot_nasa" in body:
        return "ps"
    match = re.search(r"([\w:]+)\s+pot[;(]", body)
    if not match:
        raise ValueError("No fitted potential in MBX dispatch branch")
    name = match[1]
    if name in _SPECIAL_HOLDERS:
        return _SPECIAL_HOLDERS[name]
    namespace, cls = name.split("::")
    if cls.startswith("mbnrg_"):
        return cls.replace("mbnrg_", f"mbnrg_{order}b_", 1)
    # Legacy namespaces carry the degree. Two holder filenames omit it.
    legacy = {
        "x2b_A1B2Z2_C1D2_deg4": "x2b_A1B2Z2_C1D2",
        "x2b_A1B2_A1B2_deg5": "x2b_A1B2_A1B2",
    }
    return legacy.get(namespace, namespace) + "_v1x"


def _branches(source, order, text, start, end):
    result = {}
    # The pinned predicates are conjunctions of one or more alternative IDs
    # at each position. Each OR is confined to a single monomer position.
    pattern = re.compile(r'\bif\s*\((\(?mon1 == [^{};]+)\)\s*\{([^{}]*)', re.S)
    for branch in pattern.finditer(text, start, end):
        condition, body = branch.groups()
        line = text.count("\n", 0, branch.start()) + 1
        axes = [re.findall(rf'mon{i} == "([^"]+)"', condition) for i in range(1, order + 1)]
        if not all(axes):
            raise ValueError(f"Incomplete MBX selector at {source}:{line}")
        holder = _holder(order, body)
        path = f"src/potential/{order}b/{holder}.cpp"
        optional = "#ifdef HAVE_POTENTIAL_NMA" in body
        shared_co2 = re.search(r'\bpot\([^;]*"co2"', body)
        for models in itertools.product(*axes):
            if tuple(sorted(models)) != models or models in result or optional != ("nma" in models):
                raise ValueError(f"Inconsistent MBX selector at {source}:{line}")
            # All CM5 IDs use the standard CO2 1B and water cross term.
            # The archive variant shares the 1B but has a distinct water fit.
            fits = ["co2" if shared_co2 and m.startswith("co2") else m for m in models]
            result[models] = dict(order=order, models=list(models), optional_nma=optional,
                                  source=source, line=line, fit_models=fits, fit_sources=[path])
    return result


def inventory(root):
    """Return the pinned source-level catalog, including build-optional NMA."""
    root = Path(root)
    tools = _checked(root / "src/bblock/sys_tools.cpp", _LAYOUT)
    setup = tools.split("size_t SetUpMonomers(", 1)[1].split("return count;", 1)[0]
    ids = set(re.findall(r'mon\[i\] == "([^"]+)"', setup))
    monomers = ids - _TEST_IDS
    makefile = root / "src/Makefile.am"
    build = makefile.read_text(encoding="utf-8").split() if makefile.is_file() else None
    terms = []
    for order, digest in _DISPATCH.items():
        src = f"src/potential/{order}b/energy{order}b.cpp"
        text = _checked(root / src, digest)
        scalar, grad = [m.start() for m in re.finditer(rf"double get_{order}b_energy\(", text)]
        energy = _branches(src, order, text, scalar, grad)
        derivative = _branches(src, order, text, grad, len(text))
        if energy.keys() != derivative.keys() or len(energy) != (16, 45, 14, 1)[order - 1]:
            raise ValueError(f"MBX scalar/gradient coverage mismatch in {src}")
        for key, item in sorted(energy.items()):
            other = derivative[key]
            line = other.pop("line")
            if dict(other, line=item["line"]) != item:
                raise ValueError(f"MBX scalar/gradient fit mismatch for {key}")
            for path in item["fit_sources"]:
                if not (root / path).is_file() or (build is not None and path[4:] not in build):
                    raise ValueError(f"Missing or inactive fit source {path}")
            terms.append(dict(item, gradient_line=line))
    if not _TEST_IDS <= ids or monomers != {m for term in terms for m in term["models"]}:
        raise ValueError("Inconsistent MBX monomer and energy tables")
    return dict(monomers=sorted(monomers), test_ids=sorted(_TEST_IDS), terms=terms)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="MBX 0e01b75 source root")
    print(json.dumps(inventory(parser.parse_args().root), indent=2))
