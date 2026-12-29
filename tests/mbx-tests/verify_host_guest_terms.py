"""Validate retained-state component logs against frames and optional old-binary run.

Usage: python verify_host_guest_terms.py <run-dir> [--reference <pre-patch-dir>]
Requires NumPy. For short replays only. Inputs must use one rigid triatomic AB2 component, X-aligned periodic cell,
unshifted pair terms and MBXWriteProductionFrames. Angular Morse rows can have 10, 11, 13 or 14
values (or named SwitchOn / ShiftParameters keys).
HMC uses paired uff-host.xyz frames only.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np

HG = 'X_wall_C X_core_O link_r12 link_r6 link_exp X_Morse X_local link_radial link_P2'.split()
MB = 'E2b E3b E4b Edisp Eelec_perm Eelec_ind'.split()
CONV = 1.6605402e-27 * 1e4 * 6.0221419947e23 / 1000.0
R = 8.314464919e-3
SUF = '_kJ_mol'
LOG = 'output/host_guest_terms.s0.csv'
EVENTS = 'output/energy_terms.s0.csv'


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def js(p):
    return json.loads(p.read_bytes())


def vectors(box):
    a, b, c = (box['length-'+k] for k in 'abc')
    alpha, beta, gamma = (math.radians(box['angle-'+k]) for k in ('alpha', 'beta', 'gamma'))
    ca, cb, cg = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sg = math.sin(gamma)
    check(sg > 1e-8, 'Invalid cell angle gamma')
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz_sq = c * c - cx * cx - cy * cy
    check(cz_sq > 1e-12, 'Degenerate cell volume')
    return np.array([[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, math.sqrt(cz_sq)]])


def hosts(path, system, unit):
    if (path/'uff-host.xyz').exists():
        with (path/'uff-host.xyz').open() as f:
            for line in f:
                head = f.readline().split()
                xyz = [f.readline().split() for _ in range(int(line))]
                if head[0] == 'prod':
                    yield int(head[1].split('=')[1]), np.array([r[0] for r in xyz]), np.array([r[1:] for r in xyz], float)
    else:
        # Rigid smoke test uses the explicit P1 atomic-site loop in the provided CIF.
        xyz = [s.split() for s in (path/(system['Name']+'.cif')).read_text().splitlines() if 'Uiso' in s and not s.startswith('_')]
        dims = np.array(system['NumberOfUnitCells'])
        base = np.array([r[2:5] for r in xyz], float)
        indices = np.indices(dims).reshape(3,-1).T
        frac = ((indices[:,None,:]+base)/dims).reshape(-1,3)
        yield None, np.tile([r[1] for r in xyz], int(dims.prod())), frac@unit


def independent(ff, unit, types, host, gas, guest_sites=None):
    """Evaluate the nine terms without calling a RASPA routine or using the component log."""
    inv = np.linalg.inv(unit)
    def mic(z):
        frac = z@inv
        return (frac - np.rint(frac))@unit
    result = np.zeros(len(HG))
    if gas.size == 0:
        return result
    morse_terms = ff['FrameworkMoleculeAngularMorse']['Terms']
    centers = {r['names'][0] for r in morse_terms}
    center_guest, terminal_guest = morse_terms[0]['names'][1], morse_terms[0]['names'][2]
    ic, it1, it2 = 0, 1, 2
    if guest_sites and len(guest_sites) == 3:
        ic = guest_sites.index(center_guest)
        it1, it2 = [idx for idx, s in enumerate(guest_sites) if s == terminal_guest]
    gas = np.asarray(gas).reshape(-1,3,3)
    sites = gas.transpose(1,0,2)
    c, o1, o2 = sites[ic], sites[it1], sites[it2]
    axis = mic(o1-c) - mic(o2-c)
    cut = ff['CutOffFrameworkVDW']
    for entry in ff['BinaryInteractions']:
        kind, guest = entry['names']
        if guest not in (center_guest, terminal_guest) or entry['type'] == 'none':
            continue
        p = entry['parameters']
        h = host[types == kind]
        if not len(h):
            continue
        for pos in ([c] if guest == center_guest else [o1, o2]):
            dr = mic(h[:,None] - pos)
            dist = np.linalg.norm(dr,axis=-1)
            idx = np.nonzero(dist < cut)
            r = dist[idx]
            if kind in centers and entry['type'] == 'morse':
                w = np.exp(p[1]*(p[2]-r))
                v = np.array([(p[0]*(w*w - 2*w)).sum(), 0., 0.])
            elif entry['type'] == 'hydrated-ion-water':
                check(p[2] == 0, 'Nonzero r^-4 term')
                v = np.array([-p[4]/r**12, -p[3]/r**6, p[0]*np.exp(-p[1]*r)]).sum(axis=1)
            elif entry['type'] == '12-6':
                v = np.array([(p[0]/r**12).sum(), -(p[1]/r**6).sum(), 0])
            else:
                check(entry['type'] == 'lennard-jones', entry['type'])
                v = 4*p[0]*np.array([((p[1]/r)**12).sum(), -((p[1]/r)**6).sum(), 0])
            if kind in centers:
                result[int(guest == terminal_guest)] += sum(v)
            else:
                result[2:5] += v
    for entry in morse_terms:
        h = host[types == entry['names'][0]]
        D, a, r0, k, c0, A, b, d, t, rc, *opt = entry['parameters']
        check(len(opt) in (0, 1, 3, 4), 'Unknown angular Morse format')
        sw = opt[0] if len(opt) == 1 else (opt[3] if len(opt) == 4 else entry.get('SwitchOn'))
        sh = opt[:3] if len(opt) in (3, 4) else entry.get('ShiftParameters')
        for pos in (o1, o2):
            dr = mic(h[:,None] - pos)
            dist = np.linalg.norm(dr,axis=-1)
            idx = np.nonzero(dist < rc)
            r = dist[idx]
            oc = mic(c - pos)[idx[1]]
            x = (dr[idx]*oc).sum(1)/(r*np.linalg.norm(oc,axis=1))
            scale, shift = 1., 0.
            if sw is not None:
                check(0 < sw < rc, 'Invalid angular Morse switch radius')
                u = np.clip((r-sw)/(rc-sw), 0., 1.)
                scale = 1. - 10*u**3 + 15*u**4 - 6*u**5
            if sh is not None and entry.get('AngleDependentR0', True):
                shift = sh[0]*np.exp(-0.5*((x-sh[1])/sh[2])**2)
            y = np.exp(-a*(r-r0-shift))
            result[5] += (scale*D*((1-y)**2-1)*np.exp(-k*(x-c0)**2)).sum()
            result[6] -= (scale*A*np.exp(-b*(r-d)-t*(x-c0)**2)).sum()
    orientation = ff.get('FrameworkMoleculeOrientation', {})
    basis = orientation.get('Terms', []) if orientation.get('Enabled', True) else []
    for kind in set(types):
        terms = [p['parameters'] for p in basis if p['names'][0] == kind]
        if not terms:
            continue
        dr = mic(host[types == kind,None] - c)
        dist = np.linalg.norm(dr,axis=-1)
        idx = np.nonzero(dist < max(p[4] for p in terms))
        r = dist[idx]
        vec = axis[idx[1]]
        p2 = 1.5*((dr[idx]*vec).sum(1)/(r*np.linalg.norm(vec,axis=1)))**2 - .5
        for mu, width, A, B, cutoff in terms:
            g = np.exp(-0.5*((r-mu)/width)**2)*(r < cutoff)
            result[7] += (A*g).sum()
            result[8] += (B*g*p2).sum()
    return result*R


def verify(d, ref=None):
    cfg = js(d/'simulation.json')
    s, = cfg['Systems']
    comp, = cfg['Components']
    ff = js(d/'force_field.json')
    data = rows(d/LOG)
    n = int(cfg['NumberOfProductionCycles'])
    check([int(t['cycle']) for t in data] == list(range(1,n+1)), 'Incomplete or duplicated production records')
    count = [int(t['N']) for t in data]
    counts_file = d/'number_of_molecules_evolution/number_of_molecules_evolution.s0.txt'
    if counts_file.exists():
        check(count == list(map(int,counts_file.read_text().split()))[-n:], 'N mismatch')
    centers = {r['names'][0] for r in ff['FrameworkMoleculeAngularMorse']['Terms']}
    elements = {p['element'] for p in ff['PseudoAtoms'] if p['name'] in centers}
    check({r['X_element'] for r in data} == elements and len(elements)==1, 'Wrong X element')
    check(all(r['field_split_valid']=='1' for r in data), 'Expected a separate framework field')
    vals = {key[:-len(SUF)]:np.array([float(row[key]) for row in data]) for key in data[0] if key.endswith(SUF)}
    check(all(np.isfinite(v).all() for v in vals.values()), 'Non-finite energy')
    checks = dict(HG=vals['hg_VDW']-sum(vals[k] for k in HG),
                  MBX=vals['mbx_tot']-sum(vals[k] for k in MB),
                  permanent=vals['Eelec_perm']-vals['Eperm_hg']-vals['Eperm_gg'],
                  induction=vals['Eelec_ind']-vals['Eind_host_field']-vals['Eind_guest_field']-vals['Eind_solver'],
                  total=vals['U_total']-vals['U_host']-vals['hg_tail']-vals['hg_VDW']-vals['mbx_tot'])
    err = {k:float(max(abs(v))) for k,v in checks.items()}
    saved = {k:float(max(abs(vals[k+'_residual']))) for k in ('hg','mbx','total')}
    check(max(*err.values(),*saved.values())<1e-7, 'Energy residual')
    for k in HG+MB+['Eperm_hg','Eperm_gg','Eind_host_field','Eind_guest_field','Eind_solver']:
        check(np.all(abs(vals[k][np.array(count)==0]) < 1e-7), 'N=0: '+k)
    info = dict(seed=cfg['RandomSeed'], prod=n, N=count, residual=err, logged_residual=saved)
    if (d/'uff-hmc.csv').exists():
        hmc = [r for r in rows(d/'uff-hmc.csv') if r['phase']=='prod']
        retained = {int(r['cycle']):float(r['Uff_kcal_mol'])*4.184 for r in hmc}
        info.update(hmc_trials=len(hmc), hmc_accepted=sum(int(r['keep']) for r in hmc),
                    host_max_abs=float(max(abs(vals['U_host'][i]-retained[i+1]) for i in range(n))))
        check(info['host_max_abs'] < 1e-7, 'Host energy mismatch')
    frames = {j['production_cycle']:j for j in map(js,sorted((d/'production_frames').glob('s0-c*.json')))}
    check(len(frames)>0,'No frames to verify')
    unit = vectors(next(iter(frames.values()))['SimulationBox'])
    accepted = (d/EVENTS).read_bytes() if (d/EVENTS).exists() else b''
    last = None
    max_error = 0.
    nchecked = 0
    for c,j in frames.items():
        check(count[c-1]*3 == len(j.get(comp['Name'],[])), 'Guest count mismatch')
        end = j.get('accepted_energy_log_bytes')
        if end and last is not None and end > last and accepted:
            check(accepted[end-1:end] == b'\n','Invalid guest event boundary')
            event = accepted[:end].splitlines()[-1].decode().split(',')
            check(int(event[2])==count[c-1], 'Guest event N mismatch')
            for k, raw in zip(['U_total','hg_VDW','hg_tail','mbx_tot',*MB],event[3:13]):
                max_error = max(max_error,float(abs(float(raw)*CONV-vals[k][c-1])))
            nchecked += 1
        last = end
    info.update(legacy_checked=nchecked,legacy_max_abs=max_error if nchecked else None)
    check(max_error < 1e-7, 'Legacy event mismatch '+str(max_error))
    comp_file = d / (comp['Name'] + '.json')
    comp_js = js(comp_file) if comp_file.exists() else {}
    guest_sites = [row[0] for row in comp_js.get('Atoms', [])] if isinstance(comp_js.get('Atoms'), list) else None
    ds = []
    for c,types,h in hosts(d,s,unit):
        for i in ([c] if c else frames):
            if i not in frames:
                continue
            g = np.asarray(frames[i].get(comp['Name'],[]),float)
            dst = independent(ff,unit,types,h,g,guest_sites)
            diff = abs(dst-[vals[k][i-1] for k in HG])
            ds.append(diff)
            check(max(diff)<1e-7, f'{d} cycle {i}, max error {max(diff)}, terms {diff}')
    check(len(ds)>0, 'No paired frames')
    info['paired_frames'] = len(ds)
    info['max_abs_by_term'] = dict(zip(HG,map(float,np.max(ds,axis=0))))
    if ref:
        check(js(ref/'simulation.json')['RandomSeed'] == cfg['RandomSeed'], 'Mismatched random seed')
        for fname in ('force_field.json', 'mbx.json', s['Name']+'.cif',comp['Name']+'.json'):
            check((ref/fname).read_bytes()==(d/fname).read_bytes(),'Mismatched input '+fname)
        for frame in sorted((d/'production_frames').glob('s0-c*.json')):
            old = js(ref/'production_frames'/frame.name)
            new = js(frame)
            for key in ('SimulationBox',comp['Name'],'production_cycle'):
                check(old.get(key) == new.get(key), 'Production state changed at '+frame.name)
        a, b = (rows(p/EVENTS) for p in (d,ref))
        moves = lambda x: [(t['type'], t['component'], t['N']) for t in x]
        check(moves(a)==moves(b),'Accepted MC event sequence changed')
        de = max((abs(float(x['total'])-float(y['total']))*CONV for x,y in zip(a,b)),default=0.)
        dp = max((abs(float(x['Pacc'])-float(y['Pacc'])) for x,y in zip(a,b)),default=0.)
        check(de < 1.e-7 and dp < 1.e-9, 'Old vs new energy or acceptance probability mismatch')
        restarts = [next((p/'output').glob('restart*.json')).read_bytes() for p in (d,ref)]
        check(restarts[0]==restarts[1], 'Restart file changed')
        info['reference'] = dict(source=ref.name, accepted_events=len(a), moves=dict(Counter(t['type'] for t in a)),
                                 max_abs_total=de,max_abs_Pacc=dp,restart_sha256=hashlib.sha256(restarts[0]).hexdigest())
        if (d/'uff-hmc.csv').exists():
            decisions = lambda p: [(t['phase'],t['cycle'],t['attempt'],t['keep']) for t in rows(p/'uff-hmc.csv')]
            check(decisions(d)==decisions(ref),'HMC acceptance decisions changed')
            h = (d/'uff-host.xyz').read_bytes()
            check(h == (ref/'uff-host.xyz').read_bytes(), 'HMC trajectory changed')
            info['reference'].update(host_sha256=hashlib.sha256(h).hexdigest(),decisions=len(decisions(d)))
    return info


def check_field_derivatives(minus, mid, plus, step=1e-4):
    """Fixed coordinates, all CIF charges scaled by 1-step, 1, 1+step. Use converged mutual induction."""
    dirs = minus, mid, plus
    check(0 < step < 1, 'Bad perturbation')
    cfg = [js(p/'simulation.json') for p in dirs]
    check(cfg[0] == cfg[1] == cfg[2], 'Mismatched simulation inputs')
    model = cfg[1]['Components'][0]['Name']
    for key in ['force_field.json', 'mbx.json', model+'.json']:
        check(len({(p/key).read_bytes() for p in dirs}) == 1, 'Mismatched '+key)
    cif = cfg[1]['Systems'][0]['Name']+'.cif'
    lines = [[s.split() for s in (p/cif).read_text().splitlines() if 'Uiso' in s] for p in dirs]
    check(len({str([r[:-1] for r in group]) for group in lines}) == 1, 'Nonmatching frameworks')
    charges = np.array([[float(r[-1]) for r in group] for group in lines])
    check(np.any(charges[1]) and np.allclose(charges, np.array([1-step,1,1+step])[:,None]*charges[1],
          atol=1e-11, rtol=0), 'Incorrect framework charge scaling')
    check(all(not (p/'uff-hmc.csv').exists() for p in dirs), 'Use a rigid host for this test')
    observations = [rows(p/LOG) for p in dirs]
    errors = []
    for group in zip(*observations, strict=True):
        frames = [js(p/'production_frames'/f"s0-c{int(r['cycle']):06}.json") for p,r in zip(dirs,group)]
        if any(r['field_split_valid'] != '1' for r in group) or not int(group[1]['N']):
            continue
        if any(f[model] != frames[1][model] or f['SimulationBox'] != frames[1]['SimulationBox'] for f in frames):
            continue
        def derivative(term):
            return (float(group[2][term+SUF]) - float(group[0][term+SUF])) / (2*step)
        errors.append([derivative('Eelec_perm')-float(group[1]['Eperm_hg'+SUF]),
                       0.5*derivative('Eelec_ind')-float(group[1]['Eind_host_field'+SUF])])
    check(len(errors)>0, 'No matched nonempty configurations')
    err = np.abs(errors).max(axis=0)
    check(max(err)<1e-6, f'Charge derivative error {err} kJ/mol')
    return dict(matched=len(errors), permanent_max_abs=float(err[0]), induction_max_abs=float(err[1]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--charge-scan', nargs=2, type=Path, metavar=('MINUS','PLUS'))
    args = parser.parse_args()
    result = verify(args.run,args.reference)
    if args.charge_scan:
        result['field_check'] = check_field_derivatives(args.charge_scan[0],args.run,args.charge_scan[1])
    print(json.dumps(result,indent=2))
