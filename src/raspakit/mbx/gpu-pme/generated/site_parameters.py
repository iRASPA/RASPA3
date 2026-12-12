"""Read the built-in MBX site parameters without embedding parameter tables.

Values describe one monomer in MBX order, before any user JSON overrides.
The long-range dispersion factors apply to real atoms only. Pair-specific
short-range C6 values and damping are separate from this per-site catalog.
"""

import hashlib
import math
from pathlib import Path
import re


_CPP = "src/bblock/sys_tools.cpp"
_HEADER = "src/bblock/sys_tools.h"
_DMS = "src/potential/1b/ps.cpp"
_PINS = {
    _CPP: "450cc2b903ac33acdfdb7e6d724019adc9dfab590419022e1df43191063b3274",
    _HEADER: "6459e045a8b461692d887dab89f6bafca0d1c8a60d23310a771d0448e945b8c8",
    _DMS: "6b32ef7cb68764f5cee44c740e2a7c954b119f9585aa1a9459d66c82ba6076cb",
}


def _source(root, name):
    text = (root / name).read_text(encoding="utf-8")
    if hashlib.sha256(text.encode()).hexdigest() != _PINS[name]:
        raise ValueError(f"Unaudited site parameters in {name}, expected MBX 0e01b75")
    return text


def _branches(text, function, key="mon_id"):
    start = text.index(function + "(")
    end = text.index("\n}", start)
    pattern = rf'\bif\s*\(({re.escape(key)} == "[^()]+)\)\s*\{{'
    matches = list(re.finditer(pattern, text[start:end]))
    result = {}
    for i, match in enumerate(matches):
        stop = start + matches[i + 1].start() if i + 1 < len(matches) else end
        line = 1 + text.count("\n", 0, start + match.start())
        for name in re.findall(r'"([^"]+)"', match[1]):
            if name in result:
                raise ValueError(f"Ambiguous selector {name} in {function}")
            result[name] = (line, text[start + match.end():stop])
    return result


def _array(body, field, size):
    pairs = re.findall(rf"\b{field}\[([^]]+)\]\s*=\s*([-+.\deE]+)(?:\s*\*\s*CHARGECON)?;", body)
    values = {}
    for index, literal in pairs:
        offset = re.search(r"\+\s*(\d+)\s*$", index)
        pos = int(offset[1]) if offset else 0
        if pos in values or pos >= size:
            raise ValueError(f"Invalid assignment to {field}[{index}]")
        values[pos] = float(literal)
    if len(values) != size:
        raise ValueError(f"Incomplete {field} vector")
    return [values[i] for i in range(size)]


def _water_pol(body, field):
    # Local temporary vectors are initialized to zero. SetPol sets O,H,H
    # and leaves M at the initializer. SetPolfac also assigns the M entry.
    var = field + "2"
    default = float(re.search(rf"{var}\(n_mon \* nsites, ([\d.]+)\)", body)[1])
    values = [float(x) for x in re.findall(rf"\b{var}\[[^]]+\]\s*=\s*([\d.]+);", body)]
    oxygen, hydrogen, virtual = values if field == "polfac" else [*values, default]
    return [oxygen, hydrogen, hydrogen, virtual]


def _water_sites(row, model, gamma, body):
    row["site_order"] = ["O", "H1", "H2", "M"]
    row["virtual_site"] = dict(gammaM=gamma, position="(1-gammaM)*O + gammaM*(H1+H2)/2")
    ratio = (gamma / 2) / (1 - gamma)
    row["gamma21"] = ratio
    row["source_lines"]["gammaM"] = f"{_HEADER}:77"
    if model == "h2o":
        row["charge_model"] = "geometry-dependent"
        row["source_lines"]["dipole_surface"] = f"{_DMS}:641"
        row["notes"].append("qO, qH1 and qH2 are outputs of ps::dms_nasa for the current O,H1,H2 coordinates.")
        row["charges"] = [0.0, "qH1 + gamma21*(qH1+qH2)", "qH2 + gamma21*(qH1+qH2)", "qO/(1-gammaM)"]
    else:
        # The final MB-PBE assignments overwrite the temporary DMS charges.
        h1, h2, m = [float(x) for x in re.findall(r"chg2\[(?:hy1|hy2|msite)\] = CHARGECON \* \(([-.\d]+)", body)]
        row["charges"] = [0.0, h1 + ratio * (h1 + h2), h2 + ratio * (h1 + h2), m / (1 - gamma)]
        row["notes"].append("MBX sets constant charges after evaluating the dipole surface. No charge renormalization.")


def _site_order(name):
    if name.startswith("co2"):
        return ["C", "O1", "O2"]
    if name.startswith("nh3"):
        return ["N", "H1", "H2", "H3"]
    return {
        "h2": ["H1", "H2"],
        "ch4": ["C", "H1", "H2", "H3", "H4"],
        "n2o5": ["O1", "N1", "N2", "O2", "O3", "O4", "O5"],
        "nma": ["A", "B", "C", "D1", "D2", "D3", "E", "F", "G", "H1", "H2", "H3"],
    }.get(name, [name])


def _exclusions(table, name, sites):
    if name not in table and sites != 1:
        raise ValueError(f"Missing intramolecular exclusions for {name}")
    line, body = table.get(name, (673, ""))
    grouped = {k: [] for k in ("12", "13", "14")}
    for pair, i, j in re.findall(r"exc(1[234])\.insert\(std::make_pair\((\d+), (\d+)\)\)", body):
        if not 0 <= int(i) < int(j) < sites:
            raise ValueError(f"Invalid intramolecular pair in {name}")
        grouped[pair].append([int(i), int(j)])
    return line, grouped


def site_parameters(root, monomers):
    """Return per-ID data for the specified native models in MBX 0e01b75."""
    root = Path(root)
    text = _source(root, _CPP)
    header = _source(root, _HEADER)
    _source(root, _DMS)
    gamma = float(re.search(r"const double gammaM = ([.\d]+);", header)[1])
    layout = _branches(text, "SetUpMonomers", "mon[i]")
    fields = {
        "charges": _branches(text, "SetCharges"),
        "pol": _branches(text, "SetPol"),
        "polfac": _branches(text, "SetPolfac"),
        "c6lr": _branches(text, "SetC6LongRange"),
    }
    exclusions = _branches(text, "GetExcluded", "mon")
    rows = {}
    for name in monomers:
        line, body = layout[name]
        atoms = int(re.search(r"nat.push_back\((\d+)\)", body)[1])
        sites = int(re.search(r"sites.push_back\((\d+)\)", body)[1])
        row = dict(atoms=atoms, sites=sites, charge_model="fixed", notes=[], source_lines={"layout": f"{_CPP}:{line}"})
        for key, table in fields.items():
            line, body = table[name]
            row["source_lines"][key] = f"{_CPP}:{line}"
            if key == "c6lr":
                row[key] = _array(body, "c6_lr", atoms)
            elif name not in ("h2o", "mbpbe"):
                row[key] = _array(body, key, sites)
            elif key == "charges":
                _water_sites(row, name, gamma, body)
            else:
                row[key] = _water_pol(body, key)
            if len(row[key]) != (atoms if key == "c6lr" else sites):
                raise ValueError(f"Unexpected {key} length for {name}")
        if "site_order" not in row:
            row["site_order"] = _site_order(name)
        if len(row["site_order"]) != sites:
            raise ValueError(f"Unexpected site count for {name}")
        line, row["exclusions_zero_based"] = _exclusions(exclusions, name, sites)
        row["source_lines"]["exclusions"] = f"{_CPP}:{line}"
        if row["charge_model"] == "fixed":
            row["net_charge_e"] = math.fsum(row["charges"])
        row["C6"] = [x * x for x in row["c6lr"]]
        row["C6_definition"] = "Long-range atomic C6_AA = c6lr squared, per real atom (kcal/mol angstrom^6)"
        if name == "n2o5":
            row["notes"].append("Single-monomer values. In a multi-N2O5 group sys_tools.cpp:1971 uses "
                                "fst_ind + nv for the first atom instead of fst_ind + nv*natoms.")
        if name == "nma":
            row["notes"].append("The optional built-in NMA fit differs from the published solvated NMA model.")
        rows[name] = row
    return rows
