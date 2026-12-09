"""Generate an FP64 CUDA evaluator from the pinned plain CO2-CO2 MB-nrg function."""
import hashlib
from pathlib import Path
import re
import sys

def text_sha(path,expected):
    txt=path.read_text(encoding='utf-8')
    if hashlib.sha256(txt.encode()).hexdigest()!=expected:
        raise ValueError('Unexpected MBX source: '+str(path))
    return txt

def generate(root,out):
    sub=root/'src/potential/2b'
    src=text_sha(sub/'x2b_A1B2_A1B2_v1x.cpp','268e11ee04078e510545f0d52eae0bff3d676c993c8a1101c1caaec6b91a638b')
    poly=text_sha(sub/'poly_2b_A1B2_A1B2_v1.cpp','7ff1b2bf41e8870254e8b42cc9e6c984dc27be0a6423d7994ff4f45dd0f4b621')
    branch=src.split('if (mon1 == "co2" && mon2 == "co2") {',1)[1].split('\n    }',1)[0]
    coeff=re.search(r'coefficients\s*=\s*std::vector<double>\{(.*?)\};',branch,re.S).group(1)
    clean=re.sub(r'//[^\n]+','',coeff)
    if len(clean.split(','))!=2269: raise ValueError('CO2 model size')
    parameters=re.findall(r'\b(m_\w+)\s*=\s*([+\-\d.eE]+);',branch)
    if len(parameters)!=12: raise ValueError('CO2 nonlinear constants')
    signature='double poly_2b_A1B2_A1B2_deg5_v1x::eval(const double a[2269], const double x[15])'
    body=poly.split(signature,1)[1].split('\n}',1)[0]+'\n}'
    variables=re.findall(r'v\[(\d+)\] = vr\[\d+\]\.v_exp\(([^;]+)\);',src[src.index('double x2b_A1B2_A1B2_v1x::eval'):])[:15]
    if [int(v[0]) for v in variables]!=list(range(15)):raise ValueError('CO2 variables')
    license=poly[:poly.index('#include')]
    generated=license+'\n__device__ __constant__ double coeff[2269]={'+clean+'};\n'
    generated+='__device__ __noinline__ double poly(const double* a,const double* x) '+body+'\n'
    generated+='''
__device__ double distance(const double* a,const double* b) {
    const double x=a[0]-b[0],y=a[1]-b[1],z=a[2]-b[2];
    return sqrt(x*x+y*y+z*z);
}
__device__ double var(double d,double k,const double* a,const double* b) { return exp(k*(d-distance(a,b))); }
__device__ double dimer(const double* a,const double* b) {
    const double *A_1_a=a,*B_1_a=a+3,*B_2_a=a+6,*A_1_b=b,*B_1_b=b+3,*B_2_b=b+6;
'''
    generated+=''.join('    constexpr double '+n+' = '+v+';\n' for n,v in parameters)
    generated+='    const double r=distance(a,b); if(r>m_r2f) return 0.0;\n    double v[15];\n'
    generated+=''.join('    v['+num+']=var('+args+');\n' for num,args in variables)
    generated+='    const double sw=r>m_r2i?(1+cos((r-m_r2i)*(3.14159265358979323846/(m_r2f-m_r2i))))/2:1;\n'
    generated+='    return sw*poly(coeff,v);\n}\n'
    out.write_text(generated,encoding='utf-8')
if __name__=='__main__':generate(Path(sys.argv[1]),Path(sys.argv[2]))
