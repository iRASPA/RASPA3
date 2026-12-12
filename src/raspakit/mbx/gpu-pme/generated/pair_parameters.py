"""Extract the built-in dispersion tables from the pinned MBX source.

The pair tables describe GetC6 before user exclusions or replacement data.
The long-range PME site factors are available separately in SetC6LongRange.
"""

import hashlib
from itertools import combinations_with_replacement
from pathlib import Path
import re


_SOURCE = "src/potential/dispersion/disptools.cpp"
_SHA256_LF = "0ed63ebc00bcdd9c2e2c5c4aeb7d6c5a03cd98c57ace723baf067a45bc806715"
_BRANCH = re.compile(r'if \(mon_id1 == "([^"]+)"\s+(?:and|&&)\s+mon_id2 == "([^"]+)"\) \{([^{}]*)\}')


def _table(body):
    """Preserve MBX's actual index stride, even when type counts suggest another."""
    table = {}
    for key in ("types1", "types2", "C6", "d6", "C8", "C10"):
        values = re.findall(rf"\b{key}\.push_back\(\s*([-+\d.eE]+)\s*\)", body)
        convert = int if key.startswith("types") else float
        table[key] = [convert(x) for x in values]
    stride = int(re.search(r"\bnt2\s*=\s*(\d+);", body)[1])
    table["nt2"] = stride
    koide = "use_koide = true;" in body
    table["damping"] = "Koide" if koide else "Tang-Toennies"
    active = ["C6"] + ([] if koide else ["d6"])
    active.extend(k for k in ("C8", "C10") if koide and f"use_{k} = true;" in body)
    table["active_arrays"] = active
    indices = [[i * stride + j for j in table["types2"]] for i in table["types1"]]
    table["atom_pair_indices"] = indices
    used = {k for row in indices for k in row}
    if not used or any(max(used) >= len(table[key]) for key in active):
        raise ValueError("Invalid MBX dispersion parameter indexing")
    unused = {k: sorted(set(range(len(table[k]))) - used) for k in active}
    table["unused_indices"] = {k: v for k, v in unused.items() if v}
    table["type_index_collision"] = len(used) < len(set(table["types1"])) * len(set(table["types2"]))
    return table


def pair_parameters(root, monomers):
    """Read GetC6 for each unordered pair, respecting branch priority and aliases."""
    text = (Path(root) / _SOURCE).read_text(encoding="utf-8")
    if hashlib.sha256(text.encode()).hexdigest() != _SHA256_LF:
        raise ValueError("Unsupported MBX dispersion source, expected commit 0e01b75")
    start = text.index("bool GetC6(")
    aliases = {}
    for side in (1, 2):
        condition, replacement = re.search(
            rf'if \((mon_id{side} == "[^()]+?)\)\s*mon_id{side} = "([^"]+)";', text[start:]).groups()
        mapping = {name: replacement for name in re.findall(r'"([^"]+)"', condition)}
        if side == 2 and aliases != mapping:
            raise ValueError("Inconsistent GetC6 aliases")
        aliases = mapping

    tables = {}
    shadowed = []
    for match in _BRANCH.finditer(text, start):
        a, b, body = match.groups()
        entry = dict(line=text.count("\n", 0, match.start()) + 1, **_table(body))
        if (a, b) in tables:
            shadowed.append(dict(models=[a, b], active_line=tables[a, b]["line"], **entry))
        else:
            tables[a, b] = entry
    if len(tables) != 36 or len(shadowed) != 1 or len(aliases) != 6:
        raise ValueError("Incomplete MBX dispersion tables")

    pairs, absent = [], []
    for a, b in combinations_with_replacement(sorted(set(monomers)), 2):
        # MBX sorts the original names before mapping both CM5 aliases.
        key = (aliases.get(a, a), aliases.get(b, b))
        if key in tables:
            pairs.append(dict(models=[a, b], lookup_models=list(key), **tables[key]))
        else:
            absent.append([a, b])
    return {
        "source": _SOURCE,
        "sha256_lf": _SHA256_LF,
        "units": {"C6": "kcal/mol * angstrom^6", "d6": "angstrom^-1",
                  "C8": "kcal/mol * angstrom^8", "C10": "kcal/mol * angstrom^10"},
        "lookup": "Zero-based atom_pair_indices[i][j] selects the entry of each active array. "
                  "GetC6 returns zero for inactive fields. Empty arrays have no stored coefficients.",
        "scope": "Built-in short-range values. ignore_dispersion and repdisp_j can override dispatch. "
                 "An absent pair has no built-in GetC6 table. This does not establish its total energy.",
        "aliases": aliases,
        "pairs": pairs,
        "no_builtin_table": absent,
        "shadowed": shadowed,
    }
