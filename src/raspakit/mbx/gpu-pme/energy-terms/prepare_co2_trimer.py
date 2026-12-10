"""Generate the CO2 MB-nrg trimer energy kernel from the pinned native model."""
from trimer_program import cuda_program
import hashlib
import re
import sys
from pathlib import Path


def checked(path, checksum):
    source = path.read_text(encoding='utf-8')
    if hashlib.sha256(source.encode()).hexdigest() != checksum:
        raise ValueError('Unexpected MBX revision: ' + str(path))
    return source


def generate(root, out):
    src = root / 'src/potential/3b'
    model = checked(src/'mbnrg_3b_A1B2_A1B2_A1B2_deg4_v1.cpp',
                    'cda845079803ebd3d2ab0f05af82ff33a448199324f062d6fb05fa6dc95aad03')
    poly = checked(src/'poly_3b_A1B2_A1B2_A1B2_deg4_nograd_v1.cpp',
                   '3aee9b02864e2888320e02d03a86752d78f9a98d98167414351bbf2ef0fdbde8')
    coeffs = re.search(r'coefficients = std::vector<double>\{(.*?)\};', model, re.S)[1]
    coeffs = re.sub(r'//[^\n]*', '', coeffs)
    assert len(coeffs.split(',')) == 1067
    expr = poly.split('::eval(const double x[27], const double a[1067])', 1)[1].split('\n}', 1)[0] + '\n}'
    switch = model.split('::f_switch(const double r, double& g)',1)[1].split('\n}',1)[0] + '\n}'
    switch = re.sub(r'^\s*g = .*?;','',switch,flags=re.M).replace('std::cos','cos').replace('constants::MY_PI','3.14159265358979323846')
    params = re.findall(r'^\s*(m_\w+) = ([\deE.+-]+);', model, re.M)
    assert len(params) == 5
    offsets = re.findall(r'const double\* (coords_\w+) = xyz\.data\(\) \+ (\d+);', model)
    variables = re.findall(r'xs\[(\d+)\] = vs\[\d+\]\.v_exp\((\w+), (\w+), (\w+)\);', model)
    offsets,variables=offsets[:9],variables[:27]
    assert len({o[0] for o in offsets})==9 and [int(v[0]) for v in variables]==list(range(27))
    header = poly[:poly.index('#include')]
    lines = [header, 'namespace co2_trimer_poly {',
             '__device__ __constant__ double coeffs[1067] = {' + coeffs + '};',
             '__device__ __noinline__ double evaluate(const double* x, const double* a)' + expr]
    lines.extend('constexpr double '+name+' = '+value+';' for name,value in params)
    lines += ['__device__ inline double switched(double r)' + switch,
              '''__device__ inline double distance(const double* a, const double* b) {
    const double x=a[0]-b[0], y=a[1]-b[1], z=a[2]-b[2];
    return sqrt(x*x + y*y + z*z);
}
__device__ inline double variables(const double* xyz, double* x) {''']
    lines.extend('    const double* '+name+' = xyz+'+num+';' for name,num in offsets)
    lines += ['    const double a=distance(xyz,xyz+9), b=distance(xyz,xyz+18), c=distance(xyz+9,xyz+18);',
              '    if (a>m_ro && b>m_ro && c>m_ro) return 0.0;',
              '    const double s1=switched(a), s2=switched(b), s3=switched(c);',
              '    const double sw=s1*s2+s1*s3+s2*s3-2*s1*s3*s2;',
              ]
    for i,k,p,q in variables:
        lines.append('    x['+i+']=exp('+k+'*(-distance('+p+','+q+')));')
    lines += ['    return sw;', '}', '__device__ inline double energy(const double* xyz) { double x[27]; const double sw=variables(xyz,x); return sw==0.0 ? 0.0 : evaluate(x,coeffs)*sw; }', '}', cuda_program(expr,'co2_trimer_program',27,1067)]
    out.write_text('\n'.join(lines)+'\n', encoding='utf-8')

if __name__=='__main__':
    generate(Path(sys.argv[1]),Path(sys.argv[2]))
