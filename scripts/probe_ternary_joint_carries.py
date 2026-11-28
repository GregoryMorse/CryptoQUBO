"""Test joint majority-carry readouts on exact promised ternary core words."""

import argparse
from itertools import product
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_carry_layer import local_states, scan_private_carry_windows
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.search_two_state_ternary_mod9 import exact_rejection, replay_rejection


def residue_recharts():
    """List compensated 0/1 carry charts modulo 3, up to local offsets."""
    local = local_states()
    bits = np.array([b for b, c in local],dtype=np.int64)
    target = np.array([c for b,c in local],dtype=np.int64)
    coeff = np.array(list(product(range(3),repeat=7)),dtype=np.int64)
    delta = (target-(coeff[:,:6]@bits.T+coeff[:,-1,None]))%3
    yes = np.flatnonzero(np.all(delta<2,axis=1))
    charts = {tuple(map(int,delta[i])):tuple(map(int,coeff[i])) for i in yes}
    if any(len(set(r))==1 for r in charts):
        raise ValueError('a local carry is already affine mod 3')
    return charts


def all_compensations():
    """Every affine carry residual up to its constant, including ternary ones."""
    local = local_states()
    bits = np.array([b for b,c in local],dtype=np.int64)
    target = np.array([c for b,c in local],dtype=np.int64)
    coeff = np.array(list(product(range(3),repeat=6)),dtype=np.int64)
    delta = target-coeff@bits.T
    delta = (delta-delta[:,:1])%3
    return {tuple(map(int,r)):tuple(map(int,f)) for r,f in zip(delta,coeff,strict=True)}


def joint_geometry(terms,modulus,weights,residuals):
    """Keep all cared-for states; labels are least residues of weighted sums."""
    local = local_states()
    if len(residuals) != terms or any(len(r)!=len(local) for r in residuals):
        raise ValueError('one carry residual per local input')
    menu = tuple(sum(((word>>j)&1)*w for j,w in enumerate(weights))%modulus
                 for word in range(1<<len(weights)))
    cnts, sums, words, opts = [], [], [], []
    for keys in product(range(len(local)),repeat=terms):
        b = tuple(x for k in keys for x in local[k][0])
        val = sum(r[k] for r,k in zip(residuals,keys))
        w = sum(x<<j for j,x in enumerate(b))
        sums.append(val)
        cnts.append(val%modulus)
        opts.append(tuple(i for i,c in enumerate(menu) if c==val%modulus))
        words.append(w)
    width = terms*6+len(weights)
    cared = [w+(z<<(terms*6)) for w in words for z in range(len(menu))]
    _,H = features(cared,width)
    H = H.astype(np.int64)
    b = np.array([int(z not in row) for row in opts for z in range(len(menu))],dtype=np.int64)
    return H,b,opts,tuple(sums),tuple(cnts)


def screen(H,b,pinned,seconds):
    Z = H[np.asarray(pinned,dtype=np.int64)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        raw = linprog(np.zeros(H.shape[1]), A_ub=-H, b_ub=-b, A_eq=Z,
                      b_eq=np.zeros(len(Z)), bounds=(None,None), method='highs',
                      options={'threads':1,'time_limit':seconds})
    row = dict(lp_status=int(raw.status), pinned=len(pinned), certificate=None)
    if raw.status==2:
        cert = exact_rejection(H,b,Z)
        if cert is not None:
            replay_rejection(H,b,Z,cert)
            row['certificate']=cert
    elif raw.success:
        E=H@raw.x
        row['numerical_positive_gap']=float((E[b!=0]).min())
        row['coefficients']=raw.x.tolist()
    return row


def interval_rows(digit):
    """Affine span extremum test for a single binary residual."""
    if set(digit)-{-1}!={0,1} or any(x not in (-1,0,1) for x in digit):
        raise ValueError('a genuinely binary residual is required')
    H,b=[],[]
    for (row,_),v in zip(local_states(),digit,strict=True):
        if v<0:
            continue
        # Variables: six affine coefficients, min/max for 0, min/max for 1.
        left=[*row,0,0,0,0];left[6+2*v]=-1
        right=[*(-x for x in row),0,0,0,0];right[7+2*v]=1
        H.extend((left,right));b.extend((0,0))
    # min(1)-max(0) must exceed the sum of within-class spans.
    H.append([0]*6+[1,-2,2,-1]);b.append(1)
    return np.array(H,dtype=np.int64),np.array(b,dtype=np.int64)


def screen_binary_residuals(seconds):
    """Proof bank for affine compensation, not merely the original carry."""
    records=[]
    for digit,coeff in sorted(residue_recharts().items()):
        H,b=interval_rows(digit)
        row=screen(H,b,[],seconds)
        records.append(dict(residual=digit,compensator=coeff,**row))
    return records


def complete_interval_bank(seconds):
    """Choose a locally obstructed ordered two-label slice of each chart."""
    bank, uncovered, charts = {}, [], []
    for residual,coeff in sorted(all_compensations().items()):
        for start in range(3):
            if not {start,(start+1)%3}<=set(residual):
                continue
            slice_ = tuple(-1 if (x-start)%3==2 else (x-start)%3 for x in residual)
            if slice_ not in bank:
                bank[slice_]=screen(*interval_rows(slice_),[],seconds)
            if bank[slice_]['certificate']:
                charts.append(dict(residual=residual,compensator=coeff,start=start,interval=slice_))
                break
        else:
            uncovered.append(dict(residual=residual,compensator=coeff))
    return dict(status='all_residuals_have_obstructed_slice' if not uncovered else 'incomplete_interval_bank',
                total_residual_charts=len(charts)+len(uncovered),proved_charts=charts,uncovered=uncovered,
                interval_certificates=[dict(interval=i,certificate=row['certificate'])
                                       for i,row in bank.items() if row['certificate']],
                numerical_holes=sum(row['lp_status']==2 and not row['certificate'] for row in bank.values()))


def cases(terms=3):
    r0 = tuple(c for b,c in local_states())
    return (('original', (r0,)*terms),)


def run(seconds):
    table = cases()
    rows = []
    for name,residuals in table:
        H,b,opts,sums,cnts = joint_geometry(3,3,(1,2),residuals)
        if not all(opts):
            raise ValueError('two-bit decoder misses a raw carry sum')
        pinned = [4*i+row[0] for i,row in enumerate(opts) if len(row)==1]
        check = screen(H,b,pinned,seconds)
        row=dict(readout=name,scope='all zero transversals relaxed on digit zero',
                 total_rows=len(H), **check)
        rows.append(row)
        if not check['certificate']:
            for low,high in product((0,3),repeat=2):
                chosen = [4*i+(k if k in (1,2) else low if t==0 else high)
                          for i,(t,k) in enumerate(zip(sums,cnts,strict=True))]
                check=screen(H,b,chosen,seconds)
                rows.append(dict(readout=name,zero_count_word=low,three_count_word=high,**check))
    charts=residue_recharts()
    binary=screen_binary_residuals(seconds)
    return dict(status='carry_packet_lp_or_exact_dual',terms=3,prior_states_per_pair=2,
                new_states=2,modulus=3,weights=[1,2],residual_charts=len(charts),
                binary_chart_exact_obstructions=sum(bool(r['certificate']) for r in binary),
                binary_chart_screens=binary,
                records=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,16),default=5)
    p.add_argument('--all-residuals',action='store_true')
    p.add_argument('--exact-windows',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh output required')
    if a.exact_windows:
        r=scan_private_carry_windows()
        atomic_json(a.output,r)
        print([(x['exponent'],len(x['windows']['left']),len(x['windows']['right']))
               for x in r['runs']],flush=True)
        sys.exit(0)
    if a.all_residuals:
        r=complete_interval_bank(a.seconds)
        atomic_json(a.output,r)
        print(r['status'], len(r['proved_charts']),len(r['uncovered']),len(r['interval_certificates']),r['numerical_holes'],flush=True)
        sys.exit(0)
    r=run(a.seconds)
    atomic_json(a.output,r)
    for x in r['records']:
        print({k:v for k,v in x.items() if k not in ('certificate','coefficients')}, bool(x['certificate']),flush=True)
    print('binary affine residual charts:',r['residual_charts'],flush=True)
    print('exact interval exclusions:',r['binary_chart_exact_obstructions'],flush=True)
