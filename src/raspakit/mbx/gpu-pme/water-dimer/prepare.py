"""Generate the energy-only CUDA MB-pol water dimer from unmodified MBX 1.4.0 sources."""
import argparse
from hashlib import sha256
from pathlib import Path
import re


def pinned(folder, name, digest):
    text = (folder / name).read_text(encoding="utf-8")
    if sha256(text.encode()).hexdigest() != digest:
        raise ValueError(f"{name}: expected the MBX 1.4.0 source at 0e01b75")
    return text


def generate(source):
    folder = source / "src/potential/2b"
    x2b = pinned(folder, "x2b-v9x.cpp", "b9e22e3ac099e54a05f9698734e4123c8e421ee146c835631e1aa8dec82604e5")
    poly = pinned(folder, "poly-2b-v6x-nogrd.cpp", "1ffb87ad34efa0dea7795b1e604880ef615680086490771d311f5a428e2df1a9")
    notice = poly[:poly.index("*/") + 2]
    coefficients = x2b[x2b.index("const double thefit[]"):].split("};", 1)[0] + "};"
    coefficients = coefficients.replace("const double thefit[]", "__constant__ double coefficients[]")
    constants = "\n".join(f"constexpr double {name} = {value};" for name, value in
                         re.findall(r"const double x2b_v9x::(\w+) = ([^;]+);", x2b))
    # Keep the native expression order. Each GPU thread evaluates a single dimer.
    expr = poly[poly.index("        const double t1 ="):poly.index("    }\n    return energy;")]
    expr = re.sub(r"x\[nv \+ nd \* (\d+)\]", r"x[\1]", expr)
    expr = expr.replace("x[nv]", "x[0]").replace("a[", "coefficients[").replace("energy[nv] =", "return")
    if "nv" in expr or "nd *" in expr:
        raise ValueError("unexpected vectorized index in native MB-pol polynomial")
    geom = x2b[x2b.index("        const int Oa ="):x2b.index("        for (size_t j = 0; j < 31; j++)")]
    geom = geom.replace("std::copy(w1 + sh9, w1 + sh9 + 9, xcrd);", "for (int j=0; j<9; ++j) xcrd[j]=w1[j];")
    geom = geom.replace("std::copy(w2 + sh9, w2 + sh9 + 9, xcrd + 9);", "for (int j=0; j<9; ++j) xcrd[j+9]=w2[j];")
    geom = geom.replace("monomer ma, mb;", "").replace("ma.setup(", "extraSites(").replace("mb.setup(", "extraSites(")
    geom = geom.replace("variable ctxt[31];", "")
    geom = re.sub(r"ctxt\[\d+\]\.v_(exp|coul)\(", r"v_\1(", geom)
    extra = x2b[x2b.index("void monomer::setup("):].split("\n}", 1)[0] + "\n}"
    extra = extra.replace("void monomer::setup(", "__device__ void extraSites(").replace("    for (", "    double oh1[3], oh2[3];\n    for (", 1)
    extra = extra.replace("const double& in_plane_g", "double in_plane_g").replace("const double& out_of_plane_g", "double out_of_plane_g")
    functions = """
__device__ double distance3(const double* x, const double* y) {
    double a=x[0]-y[0], b=x[1]-y[1], c=x[2]-y[2];
    return sqrt(a*a+b*b+c*c);
}
__device__ double v_exp(double r0, double k, const double* x, int i, int j) {
    return exp(k*(r0-distance3(x+i,x+j)));
}
__device__ double v_coul(double r0, double k, const double* x, int i, int j) {
    double r=distance3(x+i,x+j);
    return exp(k*(r0-r))*(1.0/r);
}
"""
    switch = x2b[x2b.index("double x2b_v9x::f_switch("):].split("\n}", 1)[0] + "\n}"
    switch = switch.replace("double x2b_v9x::f_switch(", "__device__ double switching(").replace("constants::MY_PI", "3.14159265358979323846").replace("std::","")
    return "\n".join((notice, coefficients, constants, functions, extra, switch,
                      "__device__ double polynomial(const double* x) {", expr, "}",
                      "__device__ double dimer(const double* w1, const double* w2) {",
                      "    const double r = distance3(w1,w2); if (r > r2f) return 0.;", geom,
                      "    double derivative; return switching(r,derivative)*polynomial(v);", "}")) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mbx_source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(generate(args.mbx_source), encoding="utf-8")
