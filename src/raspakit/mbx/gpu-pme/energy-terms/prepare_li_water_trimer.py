"""Generate the energy-only Li+/H2O/H2O CUDA evaluator from the MBX source used to build the library."""
import argparse
import hashlib
from pathlib import Path
import re


def read_pinned(path, digest):
    source = path.read_text(encoding="utf-8")
    if hashlib.sha256(source.encode("utf-8")).hexdigest() != digest:
        raise ValueError("Unrecognized MBX model source: " + str(path))
    return source


def energy_expression(poly):
    # The native generator emits energy and derivatives together. Keep exactly
    # the assignment DAG used by its scalar return value, in native order.
    assignments = re.findall(r"\bconst double (t\d+) =\s*([^;]+);", poly)
    root = re.search(r"\bdouble e = (t\d+);", poly).group(1)
    required = {root}
    ordered = []
    for name, expression in reversed(assignments):
        if name in required:
            required.remove(name)
            required.update(re.findall(r"\bt\d+\b", expression))
            ordered.append("    const double " + name + " = " + expression + ";")
    if required or not ordered:
        raise ValueError("Unresolved energy polynomial")
    ordered.reverse()
    return "\n".join(ordered) + "\n    return " + root + ";"


def generate(root, output):
    directory = root / "src/potential/3b"
    model = read_pinned(directory / "x3b-h2o-ion-v1x-deg4-filtered.cpp",
                        "fc35728d4a37fa2d59908a5783d94364a6cc3783be3023ce3143bb70c5c2003d")
    poly = read_pinned(directory / "poly-3b-h2o-ion-v1x_deg4_filtered.cpp",
                       "382aaa378c1df96fd0407ff05e405699d558036dc0062d97e89243041fb7465b")
    lithium = model.split('if (m3 == "li+") {', 1)[1].split("} else", 1)[0]
    coeffs = re.search(r"const double the_poly\[\] = \{(.*?)\};", lithium, re.S).group(1)
    params = re.findall(r"^\s*(m_[\w]+) = ([\deE.+-]+);", lithium, re.M)
    variables = re.findall(r"v\[(\d+)\] = v_(?:intra|main)\((\w+), (\w+), (\w+), (\w+)\);", model)[:21]
    if (len(re.sub(r"//[^\n]*", "", coeffs).split(",")) != 1016 or len(params) != 16
            or [int(v[0]) for v in variables] != list(range(21))):
        raise ValueError("Unexpected Li-water-water model dimensions")
    pieces = [
        model[:model.index("#include")], poly[:poly.index("#include")], "#pragma once",
        "namespace li_water_trimer_model {",
        "__device__ __constant__ double coefficients[1016] = {" + coeffs + "};",
        "__device__ __noinline__ double polynomial(const double* a, const double* x) {",
        energy_expression(poly), "}",
    ]
    pieces.extend("constexpr double " + name + " = " + value + ";" for name, value in params)
    pieces.append("""
__device__ inline double distance(const double* a, const double* b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return sqrt(x*x + y*y + z*z);
}
__device__ inline double variable(double k, double d, const double* a, const double* b) {
    return exp(-k * (distance(a, b) - d));
}
__device__ inline double switched(double r) {
    if (r > m_r3f) return 0.0;
    if (r <= m_r3i) return 1.0;
    return (1.0 + cos((r - m_r3i) * (3.14159265358979323846 / (m_r3f - m_r3i)))) / 2.0;
}
__device__ inline double energy(const double* Oa, const double* Ob, const double* X) {
    const double ab = distance(Oa, Ob), ax = distance(Oa, X), bx = distance(Ob, X);
    if ((ab > m_r3f && ax > m_r3f) || (ab > m_r3f && bx > m_r3f) ||
        (ax > m_r3f && bx > m_r3f)) return 0.0;
    const double sab = switched(ab), sax = switched(ax), sbx = switched(bx);
    const double s = sab * sax + sab * sbx + sax * sbx;
    const double *Ha1 = Oa + 3, *Ha2 = Oa + 6, *Hb1 = Ob + 3, *Hb2 = Ob + 6;
    double v[21];
""")
    pieces.extend("    v[" + i + "] = variable(" + ", ".join([k, d, a, b]) + ");"
                  for i, k, d, a, b in variables)
    pieces.extend(["    return polynomial(coefficients, v) * s;", "}", "}"])
    output.write_text("\n".join(pieces) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mbx_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.mbx_root, args.output)
