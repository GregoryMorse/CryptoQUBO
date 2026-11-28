"""Remove a unit affine dependency from the paid-literal dyadic section."""

import argparse
from collections import Counter,defaultdict
from copy import deepcopy
from itertools import combinations
from math import gcd,lcm
import json
from pathlib import Path
import sys

import numpy as np
import sympy

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.probe_frozen_joint_count import SHARED_CATALOG,certified_chart,inverse_leaf_fingerprint
from scripts.probe_dyadic_paired_paid_phase import phase_grid,retained_axes,replay_rule
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_terms
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def mod_independent_rows(A,prime=257):
    X = A.copy()%prime
    p = np.arange(len(X))
    rank = 0
    for j in range(X.shape[1]):
        ix = np.flatnonzero(X[rank:,j])
        if not len(ix):
            continue
        i = rank+ix[0]
        X[[i,rank]] = X[[rank,i]]
        p[[i,rank]] = p[[rank,i]]
        head = X[rank]*pow(int(X[rank,j]),-1,prime)%prime
        X[rank+1:] = (X[rank+1:]-X[rank+1:,j,None]*head)%prime
        rank += 1
    return p[:rank]


def exact_affine_dependency(B):
    A = np.c_[np.ones(len(B),dtype=np.int64),B]
    row = mod_independent_rows(A)
    if len(row)!=A.shape[1]-1:
        raise ValueError('expected a one-dimensional affine kernel at prime 257')
    terms = sympy.Matrix(A[row].tolist()).nullspace()
    if len(terms)!=1:
        raise AssertionError('inconsistent exact rank calculation')
    w = terms[0]
    multiplier = lcm(*(int(f.q) for f in w))
    w = list(map(int,multiplier*w))
    mult = gcd(*w)
    w = [v//mult for v in w]
    if next(v for v in w if v)<0:
        w = [-v for v in w]
    if sum(map(abs,w))>=2**30 or np.any(A@w):
        raise ValueError('candidate affine identity failed exact full-chart replay')
    return w,row


def affine_product(a,b):
    """Multiply two affine forms, reducing Boolean squares."""
    p,q = a
    h,k = b
    out = defaultdict(int)
    out[()] = p*h
    for i,v in q.items():
        out[(i,)] += h*v
    for i,v in k.items():
        out[(i,)] += p*v
    for i,u in q.items():
        for j,v in k.items():
            out[(i,) if i==j else tuple(sorted((i,j)))] += u*v
    return dict(out)


def substitute(polynomial,forms):
    out = defaultdict(int)
    for axes,weight in polynomial.items():
        if not axes:
            out[()] += weight
        else:
            ext = (1,{}) if len(axes)==1 else forms[axes[1]]
            for term,w in affine_product(forms[axes[0]],ext).items():
                out[term] += weight*w
    return {k:v for k,v in out.items() if v}


def energy(poly,B):
    E = np.full(len(B),poly.get((),0),dtype=np.int64)
    for ids,w in poly.items():
        if ids:
            E += w*np.prod(B[:,ids],axis=1)
    return E


def guarded_elimination(poly,n,pivot,offset,weights):
    """Restrict bit pivot to U; guard invalid U with a proved exact scale."""
    if pivot in weights or not 0<=pivot<n:
        raise ValueError('bad affine substitution')
    index = {j:i for i,j in enumerate(i for i in range(n) if i!=pivot)}
    forms = [(0,{index[i]:1}) if i!=pivot else (offset,{index[j]:v for j,v in weights.items()})
             for i in range(n)]
    t = [w for ids,w in poly.items() if len(ids)==2 and pivot in ids]
    base = poly.get((pivot,),0)
    span = (base+sum(min(0,w) for w in t),base+sum(max(0,w) for w in t))
    scale = max(map(abs,span))//2+1
    sub = substitute(poly,forms)
    u = forms[pivot]
    guard = affine_product(u,(u[0]-1,u[1]))
    for ids,w in guard.items():
        sub[ids] = sub.get(ids,0)+scale*w
    return {k:v for k,v in sub.items() if v},forms,dict(delta_range=span,guard_scale=scale)


def measure(poly,n):
    raw = [w for term,w in poly.items() if term]
    incident = [0]*n
    pair = []
    for ids,w in poly.items():
        if len(ids)==2:
            pair.append(w)
            for i in ids:
                incident[i] += w
    return dict(maxQ=max(map(abs,raw),default=0),nonzeros=len(raw),l1=sum(map(abs,raw)),
                couplers=len(pair),max_abs_ising_J=max(map(abs,pair),default=0)/4,
                max_abs_ising_field=max(abs(2*poly.get((i,),0)+v) for i,v in enumerate(incident))/4)


def packed(poly):
    return [[list(ids),w] for ids,w in sorted(poly.items())]


def run(source,receipt):
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp:
        raise ValueError('paid-alias digest mismatch')
    chart = certified_chart(source)
    B = chart['B']
    x,y = (chart[k]%65536 for k in ('L','R'))
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    old_index = {j:i for i,j in enumerate(kept)}
    grid = phase_grid(B,x,frozen)
    c,h,J = _zero_auxiliary_terms(source['coefficients'],source['variables'])
    old = {():c,**{(i,):w for i,w in enumerate(h) if w},**J}
    old_decoders = [{():source[side+'_offset'],**{(i,):w for i,w in enumerate(source[side+'_weights']) if w}}
                    for side in ('left','right')]
    result = []
    for rec in receipt['replayed_rules']:
        rule = rec['rule']
        selected = replay_rule(B,grid,frozen,rule)
        b = B[np.ix_(selected,kept)]
        forms = [(0,{old_index[j]:1}) if j in old_index else None for j in range(source['variables'])]
        for i,v in zip(rule['fixed_slots'],rule['fixed_values']):
            forms[frozen[i]] = (v,{})
        for i,(j,inv) in zip(rule['frozen_slots'],rule['aliases']):
            forms[frozen[i]] = (int(inv),{old_index[j]:1-2*inv})
        E = substitute(old,forms)
        D = [substitute(d,forms) for d in old_decoders]
        if np.any(energy(E,b)):
            raise AssertionError('frozen-literal substitution did not preserve energy')
        w,independent = exact_affine_dependency(b)
        candidates = []
        for p in range(len(kept)):
            unit = w[p+1]
            if abs(unit)!=1:
                continue
            u = {j:-v*unit for j,v in enumerate(w[1:]) if j!=p and v}
            offset = -w[0]*unit
            new,second,proof = guarded_elimination(E,len(kept),p,offset,u)
            d = [substitute(a,second) for a in D]
            bits = np.delete(b,p,axis=1)
            if (np.any(energy(new,bits)) or np.any(energy(d[0],bits)%65536!=x[selected])
                    or np.any(energy(d[1],bits)%65536!=y[selected])):
                raise AssertionError('shifted affine offset or energy failed replay')
            if not np.array_equal(x[selected]%4096,np.arange(1,4096,2)):
                raise AssertionError('exact unique cover of low residues lost')
            m = measure(new,len(kept)-1)
            candidates.append(((m['maxQ'],m['nonzeros'],m['l1']),dict(physical_removed_port=kept[p],
                offset=offset,old_port_terms={kept[j]:v for j,v in u.items()},metrics=m,
                proof=proof,energy=packed(new),decoders=[packed(a) for a in d])))
        if not candidates:
            raise ValueError('no unit pivot to remove integrally')
        _,best = min(candidates,key=lambda a:a[0])
        summary = dict(rule=rule,variables_before=len(kept),variables=len(kept)-1,
                       rank_mod257=len(independent),independent_row_indices=independent.tolist(),
                       affine_relation=w,old_port_order=kept,before=measure(E,len(kept)),
                       best=best,unit_pivots_tested=len(candidates),verified_low_residues=len(b))
        result.append(summary)
        print('AFFINE ELIMINATION',best['physical_removed_port'],best['offset'],best['old_port_terms'],
              summary['before']['maxQ'],best['metrics'],flush=True)
    return dict(source_fingerprint=stamp,scaffolds=result,
                scope='Exact 43-bit restricted penalty, preserving the 2,048 certified inverse rows and both offsets. Not a full mod-131072 leaf. The guard certifies against spurious zeros off the binary affine section.')


def rank_neighborhood(source,receipt):
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp:
        raise ValueError('paid-alias digest mismatch')
    ctx = certified_chart(source)
    B,x = ctx['B'],ctx['L']%65536
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    grid = phase_grid(B,x,frozen)
    menu = {}
    for r in receipt['replayed_rules']:
        rule = r['rule']
        for slot in range(len(rule['aliases'])):
            for j in kept:
                for p in (False,True):
                    variant = deepcopy(rule)
                    variant['aliases'][slot] = [j,p]
                    menu[json.dumps(variant,sort_keys=True)] = variant
        for slot in range(len(rule['fixed_values'])):
            variant = deepcopy(rule)
            variant['fixed_values'][slot] ^= 1
            menu[json.dumps(variant,sort_keys=True)] = variant
    if len(menu)>600:
        raise ValueError('local rank-neighbor menu exceeded guard')
    freq = Counter()
    nb = Counter()
    two = []
    seen = set()
    for rule in menu.values():
        try:
            k = replay_rule(B,grid,frozen,rule)
        except ValueError:
            continue
        nb['unique_cover'] += 1
        token = k.astype('uint16').tobytes()
        if token in seen:
            continue
        seen.add(token)
        nb['distinct_covering_sections'] += 1
        b = B[np.ix_(k,kept)]
        d2 = len(BinarySpan(((1<<len(b))-1,*map(pack,b.T))).basis)
        if d2==len(kept)+1:
            freq[(d2,d2)] += 1
            continue
        rank = len(mod_independent_rows(np.c_[np.ones(len(b),dtype=np.int64),b]))
        freq[d2,rank] += 1
        if rank<len(kept):
            # Modular loss alone is not a second affine dependency.
            M = np.c_[np.ones(len(b),dtype=np.int64),b]
            rows = mod_independent_rows(M)
            basis = sympy.Matrix(M[rows].tolist()).nullspace()
            w = [list(map(int,lcm(*(int(f.q) for f in col))*col)) for col in basis]
            if any(sum(map(abs,row))>=2**60 or np.any(M@row) for row in w):
                nb['ambiguous_mod257_rank'] += 1
            else:
                two.append(dict(rule=rule,rank_mod2=d2,rank_mod257=rank,rank_rational=rank))
    return dict(source_fingerprint=stamp,distinct_rules=len(menu),**nb,
                ranks=[[a,b,n] for (a,b),n in sorted(freq.items())],confirmed_multi_drop=two,
                scope='All one-edit neighbors in the two-aliased/two-fixed phase rule, retaining only unique-cover sections. Full modular rank is a certificate of full rational rank; lower modular rank alone is not reported as a drop.')


def two_flip_gauge(source,receipt):
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp:
        raise ValueError('paid-alias digest mismatch')
    out = []
    for row in receipt['scaffolds']:
        best = row['best']
        en = {tuple(ids):w for ids,w in best['energy']}
        d = [{tuple(ids):w for ids,w in d} for d in best['decoders']]
        n = row['variables']
        cap = max((abs(w) for k,w in en.items() if len(k)==2),default=0)
        J = np.zeros((n,n),dtype=np.int64)
        for (i,j),w in ((k,w) for k,w in en.items() if len(k)==2):
            J[i,j] = J[j,i] = w
        raw = np.array([en.get((i,),0) for i in range(n)],dtype=np.int64)
        h = 2*raw+J.sum(axis=1)
        chosen = min(((len(ids),ids) for k in range(3) for ids in combinations(range(n),k)
                      if np.max(np.abs(h-J.sum(axis=1)+2*J[:,ids].sum(axis=1)))<=2*cap),default=None)
        if chosen is None:
            out.append(dict(rule=row['rule'],before=best['metrics'],pair_floor=cap,at_floor=False))
            continue
        ids = chosen[1]
        forms = [(int(i in ids),{i:(-1 if i in ids else 1)}) for i in range(n)]
        q = substitute(en,forms)
        m = measure(q,n)
        if m['maxQ']!=cap or m['max_abs_ising_field']!=best['metrics']['max_abs_ising_field']:
            raise AssertionError('gauge did not meet its invariant peak')
        # Complementation must be an exact, self-inverse energy and
        # decoder substitution, not merely an Ising metric estimate.
        dq = [substitute(a,forms) for a in d]
        if substitute(q,forms)!=en or any(substitute(v,forms)!=w for v,w in zip(dq,d)):
            raise AssertionError('complement did not preserve the paired affine layouts')
        out.append(dict(rule=row['rule'],before=best['metrics'],after=m,pair_floor=cap,at_floor=True,
                        flipped_compressed_indices=ids,energy=packed(q),decoders=[packed(v) for v in dq]))
    return dict(source_fingerprint=stamp,gauges=out,
                scope='Gauge search up to two complements on the already guarded 43-variable scaffold. Attaining the pair floor is optimal over all Boolean complements of that polynomial.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('output',type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--rank-neighborhood',action='store_true')
    mode.add_argument('--gauge-polish',action='store_true')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    leaf = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    fn = rank_neighborhood if a.rank_neighborhood else two_flip_gauge if a.gauge_polish else run
    result = fn(leaf,json.loads(a.receipt.read_bytes()))
    atomic_json(a.output,result)
    if a.rank_neighborhood:
        print('RANK NEIGHBORHOOD',result['distinct_rules'],result['ranks'],len(result['confirmed_multi_drop']),flush=True)
    if a.gauge_polish:
        print('GAUGE',[(r['before']['maxQ'],r['pair_floor'],r['at_floor']) for r in result['gauges']],flush=True)


if __name__=='__main__':
    main()
