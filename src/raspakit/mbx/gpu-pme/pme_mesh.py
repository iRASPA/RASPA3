"""Configure matched electrostatic and dispersion meshes in a fixed serial MBX cell."""
import argparse
import json
import math
from pathlib import Path

def hel_pme_size(n):
    if n < 1:
        raise ValueError("mesh dimensions must be positive")
    while True:
        v = n
        for p in (2, 3, 5, 7):
            while v % p == 0:
                v //= p
        if v in (1, 11, 13):
            return n
        n += 1

def smooth_up(n, even=False):
    if n < 1:
        raise ValueError("mesh dimensions must be positive")
    while True:
        v = n
        for p in (2, 3, 5, 7):
            while v % p == 0:
                v //= p
        if v == 1 and (not even or n % 2 == 0):
            return n
        n += 1

def automatic_shape(lengths, density):
    return tuple(hel_pme_size(max(1, int(length * density))) for length in lengths)

def shared_density(lengths, dims):
    """An interior value in the intersection of the three helPME rounding intervals."""
    lower, upper = 0.0, math.inf
    for length, n in zip(lengths, dims):
        if hel_pme_size(n) != n:
            return None
        first = n
        while first > 1 and hel_pme_size(first - 1) == n:
            first -= 1
        lower = max(lower, first / length)
        upper = min(upper, (n + 1) / length)
    if lower >= upper:
        return None
    mid = (lower + upper) / 2
    return mid if automatic_shape(lengths, mid) == tuple(dims) else None

def configure(config, dims, lengths, alpha=None, allow_even_padding=False):
    s = config['MBX']
    if len(lengths) != 3 or not all(math.isfinite(v) and v > 0 for v in lengths):
        raise ValueError("three finite positive cell-vector lengths in angstroms are required")
    if len(dims) != 3 or any(not isinstance(k, int) or k < max(s.get('spline_order_elec',6),s.get('spline_order_disp',6)) for k in dims):
        raise ValueError("three integer FFT dimensions at least as large as the spline orders are required")
    dims = tuple(dims)
    if alpha is not None:
        if not math.isfinite(alpha) or alpha <= 0:
            raise ValueError("alpha must be finite and positive")
        for term in ('elec','disp'):
            s['alpha_ewald_' + term] = alpha
    old = s.get('grid_density_elec',2.5)
    if automatic_shape(lengths,old)==dims and s.get('grid_density_disp',2.5)==old:
        density = old
    else:
        density = shared_density(lengths,dims) if any(n % 2 for n in dims) else None
    if density is None and any(n % 2 for n in dims):
        # Fixed odd dimensions are disallowed by MBX's CheckFFTDimension. Preserve padding.
        if not allow_even_padding:
            raise ValueError("no isotropic density realizes these odd dimensions with serial helPME")
        dims=tuple(smooth_up(n,even=True) for n in dims)
    for term in ('elec','disp'):
        if density is not None:
            s['grid_density_'+term]=density
            s.pop('grid_fftdim_'+term,None)
        else:
            s['grid_fftdim_'+term]=list(dims)
    return dims

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--cell',type=float,nargs=3,required=True,metavar=('A','B','C'),help='full simulation cell-vector lengths in angstroms, including replication')
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--pad-smooth',action='store_true',help='round original native mesh dimensions up to 2/3/5/7-smooth lengths')
    group.add_argument('--explicit',type=int,nargs=3,metavar=('NA','NB','NC'),help='target a specific mesh; axes may shrink')
    p.add_argument('--alpha',type=float,help='set both Ewald splitting parameters in inverse angstroms')
    opts=p.parse_args()
    conf=json.loads(opts.input.read_text(encoding='utf-8'));s=conf['MBX']
    native=[s.get('grid_fftdim_'+v) or automatic_shape(opts.cell,s.get('grid_density_'+v,2.5)) for v in ('elec','disp')]
    shape=tuple(smooth_up(max(a,b)) for a,b in zip(*native)) if opts.pad_smooth else opts.explicit
    actual=configure(conf,shape,opts.cell,opts.alpha,opts.pad_smooth)
    with opts.output.open('x', encoding='utf-8') as f:
        json.dump(conf,f,indent=2);f.write('\n')
    print('fixed-cell mesh:', ' x '.join(map(str,actual)))

if __name__=='__main__':
    main()
