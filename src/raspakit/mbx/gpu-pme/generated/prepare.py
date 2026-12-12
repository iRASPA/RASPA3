#!/usr/bin/env python3
"""Compile MBX fitted polynomial source to compact CUDA programs with reverse gradients.

Inputs are read from the configured MBX source. No fit data is stored in RASPA.
Extraction of a new monomer layout requires an audited geometry adapter and a
fingerprint. Qualified coefficients can then share the same operator program.
"""
import argparse
import ast
import hashlib
import json
import re
from pathlib import Path

PINS = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
IONS = ("li+", "na+", "k+", "rb+", "cs+")
CARBON = ("co2", "co2cm5100", "co2cm595", "co2cm590", "co2cm5875", "co2cm585", "co2cm580")


class Program:
    # Slots [0,ncoord) are the imaged real atomic coordinates. Negative
    # operand IDs select constant memory. Each instruction writes one new slot.
    def __init__(self, sizes):
        self.sizes = sizes
        self.ncoord = 3 * sum(sizes)
        self.ops = []
        self.constants = []
        self.distances = {}
        self.host_radials = []

    def op(self, opcode, a, b=0):
        self.ops.append((opcode, a, b))
        return self.ncoord + len(self.ops) - 1

    def const(self, value):
        self.constants.append(float(value))
        return -len(self.constants)

    def r(self, a, b):
        key = tuple(sorted((a, b)))
        if key not in self.distances:
            xyz = [self.op("Sub", i, j) for i, j in zip(a, b)]
            x, y, z = [self.op("Mul", i, i) for i in xyz]
            self.distances[key] = self.op("Sqrt", self.op("Add", self.op("Add", x, y), z))
        return self.distances[key]

    def switch(self, a, b, inner, outer):
        i = self.const(inner)
        self.const(outer)
        return self.op("Switch", self.r(a, b), i)

    def lone_pairs(self, o, h1, h2, plane, cross):
        op = self.op
        oh1 = [op("Sub", j, i) for i, j in zip(o, h1)]
        oh2 = [op("Sub", j, i) for i, j in zip(o, h2)]
        x, y = [], []
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            p = op("Add", o[i], op("Mul", self.const(plane * 0.5), op("Add", oh1[i], oh2[i])))
            v = op("Sub", op("Mul", oh1[j], oh2[k]), op("Mul", oh1[k], oh2[j]))
            c = op("Mul", self.const(cross), v)
            x.append(op("Add", p, c))
            y.append(op("Sub", p, c))
        return tuple(x), tuple(y)

    def polynomial(self, source, coeffs, variables):
        """Lower the original MBX expression tree in order. Ignore gradient-only subgraphs."""
        source = re.sub(r"x\[nv\s*\+\s*nd\s*\*\s*(\d+)\]", r"x[\1]", source)
        source = re.sub(r"\bt\[(\d+)\]", r"t\1", source)
        source = re.sub(r"^\s*(t\d+) =\s*", r"const double \1 = ", source, flags=re.M)
        assignments = dict(re.findall(r"const double (t\d+)\s*=\s*([^;]+);", source))
        root = re.search(r"(?:double e =|energy\[nv\] =|return\s*(?=[(\w]))([^;]+);", source)[1]
        slots = {"a": [self.const(c) for c in coeffs], "x": variables}
        cache = {}

        def lower(node):
            if isinstance(node, ast.Name):
                if node.id not in cache:
                    cache[node.id] = lower(parse(assignments[node.id]))
                return cache[node.id]
            if isinstance(node, ast.Subscript):
                index = node.slice.value if isinstance(node.slice, ast.Index) else node.slice
                return slots[node.value.id][ast.literal_eval(index)]
            if isinstance(node, ast.BinOp):
                kind = {ast.Mult: "Mul", ast.Add: "Add", ast.Sub: "Sub"}[type(node.op)]
                left, right = lower(node.left), lower(node.right)
                # Only contract a multiply written in the same expression.
                # Preserve assignments as rounding boundaries.
                if self.host_radials and kind == "Add":
                    if isinstance(node.left, ast.BinOp) and isinstance(node.left.op, ast.Mult):
                        return self.op("Mac", left, right)
                    if isinstance(node.right, ast.BinOp) and isinstance(node.right.op, ast.Mult):
                        return self.op("Mac", right, left)
                return self.op(kind, left, right)
            if isinstance(node, ast.Constant):
                return self.const(node.value)
            raise ValueError(ast.dump(node))

        def parse(rhs):
            return ast.parse(" ".join(rhs.split()), mode="eval").body

        return lower(parse(root))


def extract(model, species):
    marker = f'== "{species}") {{'
    block = model.split(marker, 1)[1].split("\n    }", 1)[0]
    raw = re.search(r"(?:vector<double>|the_poly\[\] = )\{(.*?)\};", block, re.S)[1]
    coeff = [float(x.strip()) for x in re.sub(r"//[^\n]*", "", raw).split(",") if x.strip()]
    par = {k: float(v) for k, v in re.findall(r"^\s*(\w+) = ([-+.\deE]+);", block, re.M)}
    return coeff, par


def xyz(i):
    return (3*i, 3*i+1, 3*i+2)


def build(model, polynomial, species, mode):
    water = species == "h2o"
    if water:
        raw = re.search(r"const double thefit\[\] = \{(.*?)\};", model, re.S)[1]
        coefficients = [float(x) for x in re.sub(r"//[^\n]*", "", raw).split(",") if x.strip()]
        p = {k: float(v) for k,v in re.findall(r"const double x\db_v\dx::(\w+) = ([^;]+);", model)}
        p.update({k: float(v) for k,v in re.findall(r"const double (d0_\w+) = ([^;]+);", model)})
        polynomial = polynomial.replace("x[nv]", "x[0]")
    else:
        coefficients, p = extract(model, species)
    if mode.endswith("3"):
        prog = Program((3, 3, 3 if water else 1))
        labels = "Oa Ha1 Ha2 Ob Hb1 Hb2 " + ("Oc Hc1 Hc2" if water else "X")
        sites = dict(zip(labels.split(), map(xyz, range(9))))
        pre = "" if water else "m_"
        r = [prog.switch(xyz(i), xyz(j), p[pre+'r3i'], p[pre+'r3f']) for i, j in [(0, 3), (0, 6), (3, 6)]]
        a, b, c = [prog.op("Mul", r[i], r[j]) for i, j in [(0, 1), (0, 2), (1, 2)]]
        sw = prog.op("Add", prog.op("Add", a, b), c)
        rules = [(i, "exp", d, k, a, b)
                 for i,k,d,a,b in re.findall(r"[vx]\[(\d+)\] = (?:v_main|v_intra|var)\((\w+), (\w+), (\w+), (\w+)\);", model)[:36 if water else 21]]
    else:
        prog = Program((3, 3 if water else 1, 0))
        if water:
            sites = dict(zip("Oa Ha1 Ha2 Ob Hb1 Hb2".split(), map(xyz, range(6))))
            for suffix, i in (("a", 0), ("b", 3)):
                sites["X"+suffix+"1"], sites["X"+suffix+"2"] = prog.lone_pairs(
                    xyz(i), xyz(i+1), xyz(i+2), p["in_plane_gamma"], p["out_of_plane_gamma"])
        else:
            sites = dict(zip("O H1 H2 X".split(), map(xyz, range(4))))
            sites["lp1"], sites["lp2"] = prog.lone_pairs(xyz(0), xyz(1), xyz(2),
                                                        p["in_plane_gamma"], p["out_of_plane_gamma"])
        sw = prog.switch(xyz(0), xyz(3), p["r2i"], p["r2f"])
        rules = re.findall(r"v\[(\d+)\] = \w+\[\d+\]\.v_(exp|coul)\((\w+), (\w+), xcrd, (\w+), (\w+)\);", model)[:31 if water else 8]
    prog.switch_slot = sw
    variables = []
    for i, kind, d, k, a, b in rules:
        if int(i) != len(variables):
            raise ValueError("MBX variable index mismatch")
        r = prog.r(sites[a], sites[b])
        exponent = prog.op("Mul", prog.const(p[k]), prog.op("Sub", prog.const(p[d]), r))
        v = prog.op("Exp", exponent)
        variables.append(v if kind == "exp" else prog.op("Mul", v, prog.op("Inv", r)))
    value = prog.polynomial(polynomial, coefficients, variables)
    prog.op("Mul", value, sw)
    return prog


def mbnrg_models(source, polynomial):
    """Generate operators for MB-Fit mbnrg_2b/3b layouts, including lone-pair sites."""
    body = re.sub(r"//[^\n]*", "", source.split("return energy;", 1)[0])
    blocks = re.findall(r"if \((mon1 == .*?)\) \{(.*?)\n\s*}", body, re.S)
    sizes = [int(s)//3 for s in re.findall(r"\*\s*mon\d+\s*=\s*xyz\d+\s*\+\s*(\d+)", body)]
    if len(sizes) == 2:
        sizes.append(0)
    starts = [0, sizes[0], sizes[0] + sizes[1]]
    for condition, params in blocks:
        names = re.findall(r'== "([^"]+)"', condition)
        if len(names) == 2:
            names.append("")
        if len(names) != 3 or len(sizes) != 3:
            raise ValueError(condition)
        p = {k: float(v) for k,v in re.findall(r"^\s*(m_\w+)\s*=\s*([-+.\deE]+);", params, re.M)}
        raw = re.search(r"vector<double>\s*\{(.*?)\};", params, re.S)[1]
        coeff = [float(a) for a in raw.split(",") if a.strip()]
        prog = Program(tuple(sizes))
        op = prog.op
        sites = {key: xyz(int(offset)//3) for key,offset in
                 re.findall(r"\*\s*(coords_\w+)\s*=\s*xyz.data\(\)\s*\+\s*(\d+);", body)}
        if sorted(i for triple in sites.values() for i in triple) != list(range(prog.ncoord)):
            raise ValueError("Incomplete MBX coordinate layout: " + condition)
        for o, lp1, lp2 in re.findall(r"\.setup\((\w+), w12, wcross, (\w+), (\w+)\);", body):
            plane, cross = [float(re.search(r"double " + k + r"\s*=\s*([-+.\deE]+);", body)[1])
                            for k in ("w12", "wcross")]
            origin = sites[o][0] // 3
            sites[lp1], sites[lp2] = prog.lone_pairs(sites[o], xyz(origin+1), xyz(origin+2), plane, cross)
        sw = prog.switch(xyz(0), xyz(starts[1]), p["m_ri"], p["m_ro"])
        if sizes[2]:
            s = re.sub(r"\s+", "", body)
            a = sw
            b = prog.switch(xyz(0), xyz(starts[2]), p["m_ri"], p["m_ro"])
            c = prog.switch(xyz(starts[1]), xyz(starts[2]), p["m_ri"], p["m_ro"])
            if "sw=sw12*sw13+sw12*sw23+sw13*sw23" in s:
                sw = op("Add", op("Add", op("Mul", a, b), op("Mul", a, c)), op("Mul", b, c))
                if "-2*sw12*sw23*sw13" in s:
                    sw = op("Sub", sw, op("Mul", op("Mul", op("Mul", prog.const(2), a), c), b))
            elif "sw=1.0-sw*sw" in s:
                sw = op("Blend", op("Add", op("Add", a, b), c))
            else:
                raise ValueError("Unknown switch: " + condition)
        prog.switch_slot = sw
        variables = []
        radial_inputs = []
        for i,kind,args in re.findall(r"xs\[(\d+)\]\s*=\s*vs\[\d+\]\.v_(\w+)\(([^;]+)\);", body):
            if int(i) != len(variables) or kind not in ("exp", "exp0", "coul", "coul0"):
                raise ValueError("Unknown radial variable: " + condition)
            *d,k,a,b = [v.strip() for v in args.split(",")]
            r = prog.r(sites[a], sites[b])
            exponent = op("Mul", prog.const(p[k]), op("Sub", prog.const(p[d[0]] if d else 0.0), r))
            v = op("Exp", exponent)
            variables.append(op("Mul", v, op("Inv", r)) if kind.startswith("coul") else v)
            if kind.startswith("exp") and len(d) == 1 and max(sites[a]+sites[b]) < prog.ncoord:
                radial_inputs.append((sites[a][0], sites[b][0], p[d[0]], p[k]))
        # The 15-variable triatomic dimer PIPs can amplify a one-ulp change in
        # exp into ~1e-9 kcal/mol. Match MBX host libm for that expression
        # layout. All polynomial arithmetic and the reverse sweep stay on CUDA.
        if prog.sizes == (3, 3, 0) and len(variables) == len(radial_inputs) == 15:
            prog.host_radials = radial_inputs
            for j, slot in enumerate(variables):
                # Exp's otherwise unused second operand indexes the input row.
                prog.ops[slot - prog.ncoord] = ("Exp", prog.ops[slot - prog.ncoord][1], -1 - j)
        if len(variables) != int(re.search(r"double xs\[(\d+)\]", body)[1]):
            raise ValueError("Incomplete radial variables: " + condition)
        value = prog.polynomial(polynomial, coeff, variables)
        op("Mul", value, sw)
        yield [names], prog
    if not blocks:
        raise ValueError("No fitted coefficients")


def legacy_dimers(src, polynomial, read, file):
    """Normalize older MB-Fit variable syntax and reuse the layout parser."""
    source = re.sub(r"//[^\n]*", "", src.split("return energy;", 1)[0])
    source = source.replace("m_r2i", "m_ri").replace("m_r2f", "m_ro")
    source = re.sub(r"if\s*\(\s*mon1\s*==", "if (mon1 ==", source)
    source = re.sub(r"double mon(\d+)\[(\d+)\];", r"double* mon\1 = xyz\1 + \2*j;", source)
    source = re.sub(r"\bvr\[", "vs[", source)
    source = re.sub(r"\bv\[", "xs[", source)
    source = re.sub(r"\*\s*(\w+)\s*=\s*xcrd\s*\+\s*", r"*coords_\1 = xyz.data() + ", source)
    source = re.sub(r"\.setup\((\w+), w12, wcross,\s*", r".setup(coords_\1, w12, wcross, ", source)
    source = re.sub(r"(?<=, )([A-Z]_\d+_[ab])\b", lambda m: "coords_" + m[1] if not m[1].startswith("Z") else m[1], source)
    source = source.replace("double xs[3] = {", "double aux[3] = {")
    if 'mon2 == "co2_archive"' in source and 'mon1 == "h2o"' in source:
        # The archive branch inherits these default radii from its pinned header.
        header = read(file.replace(".cpp", ".h"))
        radii = re.findall(r"double m_r2([if]) = ([\d.]+);", header)
        init = "\n".join("m_r" + ("i" if k == "i" else "o") + " = " + r + ";" for k, r in radii)
        source = source.replace('mon2 == "co2_archive") {', 'mon2 == "co2_archive") {\n' + init + "\n")
    for groups, program in mbnrg_models(source, polynomial):
        names = groups[0]
        if names[:2] == ["h2o", "n2o5"]:
            names[0], names[1] = names[1], names[0]
        if names[:2] == ["h2o", "co2"]:
            groups = [["h2o", alias, ""] for alias in CARBON]
        yield groups, program


def generate(read):
    cases = [("water2", "2b/x2b-v9x.cpp", "2b/poly-2b-v6x-nogrd.cpp", ("h2o",)),
             ("water3", "3b/x3b-v2x.cpp", "3b/poly-3b-v2x-nogrd.cpp", ("h2o",)),
             ("ion2", "2b/x2b-A1B2Z2_C-v1x.cpp", "2b/poly-2b-A1B2Z2_C-v1.cpp", IONS),
             ("ion3", "3b/x3b-h2o-ion-v1x-deg4-filtered.cpp", "3b/poly-3b-h2o-ion-v1x_deg4_filtered.cpp", IONS),
            ]
    for file in PINS:
        if "/x2b_" in file and file.endswith(".cpp"):
            poly = file.replace("x2b_", "poly_2b_").replace("_v1x.", "_v1.")
            cases.append(("legacy", file, poly, ()))
        if "/mbnrg_" in file:
            poly = file.replace("mbnrg_", "poly_").replace("_v1.", "_nograd_v1.").replace("_vmbpbe.", "_nograd_vmbpbe.")
            cases.append(("mbnrg", file, poly, ()))
    rows = []
    data = []
    opcodes = {}
    for mode, model, poly, species in cases:
        src, polynomial = read(model), read(poly)
        data.append(src.split("#include", 1)[0])
        data.append(polynomial.split("#include", 1)[0])
        if mode == "mbnrg":
            variants = mbnrg_models(src, polynomial)
        elif mode == "legacy":
            variants = legacy_dimers(src, polynomial, read, model)
        else:
            variants = [([["h2o", "h2o", n] if mode.endswith("3") else ["h2o", n, ""]],
                         build(src, polynomial, n, mode)) for n in species]
        for aliases, program in variants:
            ops = tuple(program.ops)
            if ops not in opcodes:
                key = f"ops{len(opcodes)}"
                opcodes[ops] = key
                data.append(f"static constexpr Instruction {key}[] = {{\n" +
                            "".join(f"  {{{op},{a},{b}}},\n" for op, a, b in ops) + "};")
            label = f"constants{len(rows)}"
            data.append(f"static constexpr double {label}[] = {{\n" +
                        "".join(f"  {v!r},\n" for v in program.constants) + "};")
            radial = "nullptr"
            if program.host_radials:
                radial = f"radial{len(rows)}"
                data.append(f"static constexpr Radial {radial}[] = {{\n" +
                            "".join(f"  {{{a},{b},{r!r},{k!r}}},\n" for a,b,r,k in program.host_radials) + "};")
            for names in aliases:
                rows.append("  {" + json.dumps(names).replace("[", "{").replace("]", "}") +
                            ", {" + ",".join(map(str, program.sizes)) + "}, " +
                            f"{opcodes[ops]}, {label}, {len(ops)}, {len(program.constants)}, {program.switch_slot}, " +
                            f"{radial}, {len(program.host_radials)}" + "},")
    return "\n".join(data + ["static constexpr Model models[] = {", *rows, "};\n"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()

    def read(file):
        text = (args.source / "src" / "potential" / file).read_text(encoding="utf-8")
        if hashlib.sha256(text.encode()).hexdigest() != PINS[file]:
            raise ValueError("Unreviewed MBX fit or layout in " + file)
        return text

    header = generate(read)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "generated_models.inc").write_text(header, encoding="utf-8")


if __name__ == "__main__":
    main()
