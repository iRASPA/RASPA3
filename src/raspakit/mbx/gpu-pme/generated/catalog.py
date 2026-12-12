"""Build the MBX model catalog or extract the pinned parameters outside the source trees.

Input must be a clean, unpatched checkout. The public index deliberately contains
no fitted coefficients. Run the parameter export locally before the CUDA build.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import tempfile

from native_inventory import inventory
from pair_parameters import pair_parameters
from pef_presets import presets
from site_parameters import site_parameters


COMMIT = "0e01b75b47611d7d51f27a34b112bdc5e2090a50"
SOURCE_SHA256 = "7f8a01fe5a73fa38251f061fae70139df951434131b6089e923ba97cb8956631"
HERE = Path(__file__).resolve().parent
TABLE = HERE / "catalog.json"
SETTINGS = HERE / "pef-settings.json"
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
SCALARS = re.compile(r"^\s*(?:const\s+)?(?:double\s+)?([\w:]+)\s*=\s*(" + NUMBER + r")\s*;", re.M)
FIT = re.compile(r"\b(?:coefficients|twobodyfit|thefit|the_poly)\s*(?:\[\s*\])?\s*=\s*"
                 r"(?:std::vector<double>)?\s*\{(.*?)\}\s*;", re.S)
SELECTOR = re.compile(r'if\s*\(([^()]*?"[^()]*?)\)\s*\{')


def paths(root):
    files = ["LICENSE", "README.md", "configure.ac", "src/Makefile.am"]
    for folder in ("potential", "bblock", "tools"):
        files.extend(p.relative_to(root).as_posix() for p in (root / "src" / folder).rglob("*")
                     if p.is_file() and p.suffix in {".h", ".cpp", ".hpp", ".inc"})
    return sorted(files)


def snapshot(root):
    index = hashlib.sha256()
    for name in paths(root):
        path = root / name
        if path.is_symlink() or root not in path.resolve().parents:
            raise ValueError(f"Unexpected source link at {name}")
        digest = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        index.update(f"{digest}  {name}\n".encode())
    return index.hexdigest()


def number_list(raw):
    fields = raw.strip().rstrip(",").split(",")
    if not all(re.fullmatch(NUMBER, token.strip()) for token in fields):
        raise ValueError("Unexpected coefficient expression")
    numbers = list(map(float, fields))
    if not all(map(math.isfinite, numbers)):
        raise ValueError("Nonfinite coefficient")
    return numbers


def water_one_body(code):
    # Use the original tables, including the dipole surface. Do not replace
    # their native scaling or polynomial convention by the PIP convention.
    tables = {}
    pattern = r"^const (double|size_t) (\w+)\[(\d+)\]\s*=\s*\{(.*?)\};"
    for dtype, name, size, text in re.findall(pattern, code, re.M | re.S):
        values = number_list(text)
        if len(values) != int(size):
            raise ValueError(name)
        tables[name] = list(map(int, values)) if dtype == "size_t" else values
    if len(tables) != 11:
        raise ValueError("Incomplete Partridge-Schwenke tables")
    return dict(tables=tables, constants=dict((k, float(v)) for k, v in SCALARS.findall(code)
                                             if re.search(r"^const double " + k + r" =", code, re.M)))


def fitted_blocks(root, native):
    """Keep MBX coefficient order. Keys are sorted for lookup only."""
    result = {}
    for rel in sorted({term["fit_sources"][0] for term in native["terms"]}):
        path = root / rel
        text = re.sub(r"//[^\n]*", "", path.read_text(encoding="utf-8"))
        if path.name == "ps.cpp":
            result["h2o"] = dict(source=rel, **water_one_body(text))
            continue
        defaults = {k: float(v) for k, v in SCALARS.findall(
            re.sub(r"//[^\n]*", "", path.with_suffix(".h").read_text(encoding="utf-8")))}
        selectors = list(SELECTOR.finditer(text))
        fits = list(FIT.finditer(text))
        if not fits or (selectors and len(selectors) != len(fits)):
            raise ValueError(f"Unrecognized parameter layout in {rel}")
        for i, match in enumerate(fits):
            if selectors:
                selector = selectors[i]
                names = re.findall(r'==\s*"([^"]+)"', selector[1])
                if path.name.startswith("x3b-h2o-ion"):
                    names = ["h2o", "h2o"] + names
                # Match the braces of the constructor branch, including
                # nested coefficient arrays and assignments after them.
                start = selector.end()
                depth = 1
                for brace in re.finditer(r"[{}]", text[start:]):
                    depth += 1 if brace[0] == "{" else -1
                    if depth == 0:
                        break
                if depth or not start <= match.start() < start + brace.start():
                    raise ValueError(f"Ambiguous switch in {rel}")
                block = text[start:start + brace.start()]
            else:
                names = {"x2b-v9x.cpp": ["h2o"] * 2, "x3b-v2x.cpp": ["h2o"] * 3,
                         "x1b_A1B2_deg4_v1x.cpp": ["co2"]}[path.name]
                block = text
            key = "|".join(sorted(names))
            if key in result:
                raise ValueError(f"Duplicate parameter block for {key}")
            constants = {k: float(v) for k, v in SCALARS.findall(block)
                         if k not in ("e", "g", "sw", "energy")}
            for k, v in SCALARS.findall(text):
                if k in {"w12", "wcross", "w13"}:
                    constants[k] = float(v)
            if not constants:
                raise ValueError(f"No non-linear parameters in {key}")
            result[key] = dict(source=rel, line=text.count("\n", 0, match.start()) + 1,
                               selector=names, coefficients=number_list(match[1]),
                               constants=constants, header_defaults=defaults)
    expected = {"|".join(t["fit_models"]): t["fit_sources"][0] for t in native["terms"]}
    if {k: v["source"] for k, v in result.items()} != expected:
        raise ValueError("Holder and selector inventories disagree")
    return result


def serialize(value):
    return json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def public_tables(native, fits, examples, sites):
    # Allowlisted fields only. Never include parameter arrays or MBX source.
    terms = []
    for t in native["terms"]:
        key = "|".join(t["fit_models"])
        fit = fits[key]
        terms.append({"models": t["models"], "fit": key, "file": fit["source"],
                      "line": t["line"], "gradient_line": t["gradient_line"],
                      "n_coefficients": len(fit["coefficients"]) if "coefficients" in fit else None,
                      "generated_cuda": len(t["models"]) in (2, 3) and not t["optional_nma"]})
    catalog = dict(mbx_commit=COMMIT, source_sha256=SOURCE_SHA256,
                   monomers={k: {"atoms": sites[k]["atoms"], "sites": sites[k]["sites"],
                                 "requires_nma_build": k == "nma"} for k in native["monomers"]},
                   selectors={str(i): f"src/potential/{i}b/energy{i}b.cpp" for i in range(1, 5)},
                   terms=terms)
    settings = {e["id"]: {"path": e["path"], "models": e["models"], "settings": e["settings"]}
                for e in examples}
    return {TABLE: catalog, SETTINGS: settings}


def discover(root):
    if snapshot(root) != SOURCE_SHA256:
        raise ValueError(f"Expected a clean MBX checkout at {COMMIT} before preparation")
    native = inventory(root)
    fits = fitted_blocks(root, native)
    sites = site_parameters(root, native["monomers"])
    dispersion = pair_parameters(root, native["monomers"])
    examples = presets(root)
    tables = public_tables(native, fits, examples, sites)
    local = {"fits.json": fits, "sites.json": sites, "dispersion.json": dispersion,
             "examples.json": examples, "native.json": native}
    return tables, local


def export(root, dest, tables, local):
    if dest.is_symlink() or dest.exists():
        raise FileExistsError(f"Choose a new empty path for the parameter archive: {dest}")
    dest = dest.resolve()
    if root == dest or root in dest.parents or HERE.parents[4] in dest.parents or any(
            (p / ".git").exists() for p in dest.parents):
        raise ValueError("Keep extracted parameters outside the source trees and Git checkouts")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as staging:
        data = Path(staging) / "bundle"
        data.mkdir()
        # Retain the original code for the operator definitions, switches,
        # damping and exclusions. The JSON files alone cannot reproduce MBX.
        for name in paths(root):
            target = data / "upstream" / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, target)
        if snapshot(data / "upstream") != SOURCE_SHA256:
            raise ValueError("Source changed during export")
        presets(root, data / "upstream")
        shutil.copyfile(root / "LICENSE", data / "LICENSE")
        for name, collection in list(local.items()) + [(p.name, x) for p, x in tables.items()]:
            (data / name).write_bytes(serialize(collection).encode())
        (data / "README.md").write_bytes((
            "# Local MBX parameter export\n\n"
            f"Source https://github.com/paesanilab/MBX/tree/{COMMIT}\n\n"
            "Keep LICENSE and the file-level notices with this local research copy. "
            "Use the upstream README for model references and availability.\n\n"
            "Look up a term by the sorted MBX identifiers in catalog.json. Its fit key indexes fits.json. "
            "The selector records the constructor order. Coefficients retain the source order. "
            "Header defaults apply only where a constructor has no override. "
            "The water one-body record holds the Partridge-Schwenke tables and the dipole surface. "
            "The tabulated values use MBX native conventions. See upstream/src for the defining expressions.\n\n"
            "sites.json gives charges in units of e, polarizability in cubic angstroms and the real and virtual "
            "sites. Evaluate the water charge surface at each geometry. dispersion.json covers GetC6. "
            "A missing table is not evidence for a physical zero. "
            "Native term dispatch, switches and model-specific exclusions remain authoritative. "
            "The archive is a reference, not a replacement for a compiled MBX library.\n"
        ).encode())
        records = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(data).as_posix()}\n"
                   for p in sorted(data.rglob("*")) if p.is_file()]
        (data / "SHA256SUMS").write_bytes("".join(records).encode())
        data.rename(dest)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", nargs="?", type=Path, help="Clean MBX 1.4.0 source root")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--export", type=Path, help="New local directory outside any Git checkout")
    group.add_argument("--write-index", action="store_true", help="Refresh public metadata and example settings")
    group.add_argument("--example", metavar="ID", help="Print an upstream MBX JSON example, e.g. 012")
    group.add_argument("--model", metavar="ID", help="Show all indexed terms involving a monomer")
    ap.add_argument("--periodic", action="store_true", help="Select mbx_pbc.json with --example")
    args = ap.parse_args()
    if args.periodic and not args.example:
        ap.error("--periodic requires --example")
    if args.example:
        cases = json.loads(SETTINGS.read_bytes())
        if args.example not in cases:
            ap.error("No such MB-nrg example. Use a three-digit ID from pef-settings.json")
        key = "mbx_pbc.json" if args.periodic else "mbx.json"
        print(serialize({"MBX": cases[args.example]["settings"][key]}), end="")
        return
    if args.model:
        index = json.loads(TABLE.read_bytes())
        if args.model not in index["monomers"]:
            ap.error("Unknown monomer ID. See catalog.json")
        print(serialize({"id": args.model, **index["monomers"][args.model],
                         "terms": [t for t in index["terms"] if args.model in t["models"]]}), end="")
        return
    if not args.source:
        ap.error("Supply the MBX source directory")
    root = args.source.resolve(strict=True)
    tables, local = discover(root)
    for path, content in tables.items():
        if args.write_index:
            path.write_bytes(serialize(content).encode())
        elif json.loads(path.read_bytes()) != content:
            raise ValueError(f"Catalog and upstream disagree in {path.name}")
    if args.export:
        export(root, args.export, tables, local)
    print(f"{len(local['sites.json'])} monomer IDs, {len(local['native.json']['terms'])} terms, "
          f"{len(local['fits.json'])} parameter sets, {len(local['examples.json'])} examples")


if __name__ == "__main__":
    main()
