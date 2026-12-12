"""Generate the energy-only H2O/H2O/H2O CUDA PIP from the pinned MBX 1.4.0 sources."""
from trimer_program import cuda_program
import hashlib
from pathlib import Path
import re
import sys


def pinned(path, digest):
    text = path.read_text(encoding='utf-8')
    if hashlib.sha256(text.encode()).hexdigest() != digest:
        raise ValueError('Unexpected water trimer source: ' + str(path))
    return text


def generate(root, out):
    src = root / 'src/potential/3b'
    model = pinned(src / 'x3b-v2x.cpp', 'e1ba46b48e84fb383f1799f0d78826069103a9817fa140232cec837e29970413')
    poly = pinned(src / 'poly-3b-v2x-nogrd.cpp', '7d541d4322ae7f8b4ff8e0ac0afc16de58447fc73032521e73e6383830a8fda8')
    coeffs = re.search(r'const double thefit\[\] = \{(.*?)\};', model, re.S).group(1)
    expression = poly.split('double poly_3b_v2x::eval(const double* a, const double* x)', 1)[1].split('\n}', 1)[0] + '\n}'
    params = re.findall(r'^const double x3b_v2x::(\w+) = ([\deE.+-]+);', model, re.M)
    vars_ = re.findall(r'^        x\[(\d+)\] = var\((\w+), (\w+), (\w+), (\w+)\);', model, re.M)[:36]
    if len(params)!=12 or [int(v[0]) for v in vars_]!=list(range(36)) or len(re.sub(r'//[^\n]*','',coeffs).split(','))!=1163:
        raise ValueError('Unexpected MB-pol model dimensions')
    # Keep the coefficient source and generated native PIP license notices intact.
    pieces = [model[:model.index('#include')], poly[:poly.index('#include')], 'namespace water_trimer_model {',
              '__device__ __constant__ double coeffs[1163] = {' + coeffs + '};',
              '__device__ __noinline__ double polynomial(const double* a, const double* x)' + expression]
    pieces.extend('constexpr double '+p+' = '+v+';' for p,v in params)
    pieces.append('''__device__ inline double distance(const double* a, const double* b) {
    const double x=a[0]-b[0], y=a[1]-b[1], z=a[2]-b[2];
    return sqrt(x*x+y*y+z*z);
}
__device__ inline double variable(double k,double r0,const double* a,const double* b) {
    return exp(-k*(distance(a,b)-r0));
}
__device__ inline double switched(double r) {
    if (r>r3f) return 0.;
    if (r<=r3i) return 1.;
    return (1.+cos((r-r3i)*(3.14159265358979323846/(r3f-r3i))))/2.;
}
__device__ inline double variables(const double* xyz, double* x) {
    const double *Oa=xyz, *Ha1=xyz+3, *Ha2=xyz+6, *Ob=xyz+9, *Hb1=xyz+12, *Hb2=xyz+15;
    const double *Oc=xyz+18, *Hc1=xyz+21, *Hc2=xyz+24;
    const double rab=distance(Oa,Ob), rac=distance(Oa,Oc), rbc=distance(Ob,Oc);
    if ((rab>r3f && rac>r3f) || (rab>r3f && rbc>r3f) || (rac>r3f && rbc>r3f)) return 0.;
    const double sab=switched(rab), sac=switched(rac), sbc=switched(rbc);
''')
    pieces.extend('    x['+i+']=variable('+','.join((k,r,a,b))+');' for i,k,r,a,b in vars_)
    pieces.extend(['    return sab*sac+sab*sbc+sac*sbc;','}','__device__ inline double energy(const double* xyz) { double x[36]; const double sw=variables(xyz,x); return sw==0.0 ? 0.0 : sw*polynomial(coeffs,x); }','}',cuda_program(expression,"water_trimer_program",36,1163)])
    # Use the native variable ordering in both the scalar and gradient CUDA paths.
    sites = {name: i for i, name in enumerate(('Oa', 'Ha1', 'Ha2', 'Ob', 'Hb1', 'Hb2', 'Oc', 'Hc1', 'Hc2'))}
    specs = [f'{{{sites[a]}, {sites[b]}, {k}, {r}}}' for _, k, r, a, b in vars_]
    pieces.extend(['namespace water_trimer_model {',
                   'struct VariablePair { int first, second; double decay, reference; };',
                   '__device__ __constant__ VariablePair gradient_pairs[36] = {' + ','.join(specs) + '};',
                   '}'])
    out.write_text('\n'.join(pieces)+'\n', encoding='utf-8')


if __name__=='__main__':
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
