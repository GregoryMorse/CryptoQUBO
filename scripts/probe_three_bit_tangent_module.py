"""Test whether a three-bit dyadic lift is in the affine/small-count module."""

import argparse
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.three_bit_tangent_module import Mod8Basis, ZERO8, digit8, planes8, tangent8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.probe_carry_quadratic_rank import relation_coset
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay_decoder(chart, choice, kernels):
    """Verify the actual affine decoder and all branches, not the bit-plane equation."""
    M, B, L, R = (chart[k] for k in ('modulus','B','L','R'))
    A = np.column_stack((np.ones(len(B),dtype=np.int64), B))
    x, y = L.copy(), R.copy();shared=[*B.T]
    for c in choice:
        w = c.get('weight')
        if c['kind'] == 'affine':
            y += M*w*A[:,c['axis']]
        elif c['kind'] == 'translation':
            D = c['D']; C = kernels[D][:,c['column']]
            a,b = np.split(C,2)
            x -= w*D*(A@a)
            y -= w*D*(A@b)
        elif c['kind'] == 'count':
            raw = (B[:,c['axes']] ^ [(c['mask']>>i)&1 for i in range(len(c['axes']))]).sum(axis=1)-c['offset']
            if np.any((raw<0)|(raw>3)):
                raise AssertionError('three-bit cell lacks a unique zero extension')
            shared.append(raw//2);y += M*w*shared[-1]
        elif c['kind'] == 'count_pair':
            ms=c.get('multiplicities',[1]*len(c['axes']))
            raw=(B[:,c['axes']]^[(c['mask']>>i)&1 for i in range(len(c['axes']))])@ms-c['offset']
            if np.any((raw<0)|(raw>7)):
                raise AssertionError('bundle lacks a unique two-bit zero extension')
            for w,v,u in zip(c['weights'],(raw>>1&1,raw>>2),c.get('reuse',(None,None))):
                if u is not None and not np.array_equal(v,shared[u[0]]^u[1]):
                    raise AssertionError('reused decoder digit is not the required output')
                y+=M*w*v
        else:
            raise ValueError('unknown three-bit cell')
    # All terms are integer penalties t(t-1)/2. On the parent zero chart,
    # raw states 0..3 have exactly the indicated zero output per cell.
    x%=8*M; y%=8*M
    orbit=[]
    for t in range(8):
        u = (x+M*t)%(8*M)
        v = (y-M*t)%(8*M)
        if np.any((u*v)%(8*M)!=1):
            raise AssertionError('three-bit assembled decoder changed inverse semantics')
        orbit.extend(map(int,u))
    if sorted(orbit)!=list(range(1,8*M,2)):
        raise AssertionError('three-bit assembled decoder does not cover every unit once')
    return dict(unit_pairs=len(orbit), all_eight_branches=True,
                all_counts_have_unique_zero_extension=True)


def run(source, modulus, output, fingerprint=None):
    if modulus not in (16, 64, 256, 4096, 8192, 16384) or output.exists():
        raise ValueError('reviewed three-bit diagnostic input and new output required')
    d = json.loads(source.read_bytes())
    choices=[x for x in d['entries'] if x['modulus']==modulus and x['target']==1
             and (fingerprint is None or inverse_leaf_fingerprint(x)==fingerprint)]
    if not choices:raise ValueError('requested parent fingerprint is absent from the portfolio')
    parent=choices[0]
    n = parent['variables']
    chart = certified_chart(parent)
    chart['modulus'] = modulus
    B,L,R = (chart[k] for k in ('B','L','R'))
    target = planes8(-L*((L*R-1)//modulus) % 8)
    G = Mod8Basis()
    descriptors = []
    scales = []
    kernels = {}

    def add(col, desc):
        G.insert(col)
        descriptors.append(desc)

    def stage(k):
        rem, witness = G.solve(target)
        return dict(basis=k, ranks=G.ranks(), status='member' if rem == ZERO8 else 'nonmember',
                    residual_bit_counts=list(map(int.bit_count, rem)),
                    correction_cells=sum(digit8(witness, i) != 0 for i, c in enumerate(descriptors)
                                         if c['kind'] == 'count') if witness is not None else None)

    start = time.monotonic()
    add(planes8(B[:,0]*0+1), dict(kind='affine', axis=0))
    for i, b in enumerate(B.T):
        add(planes8(b), dict(kind='affine', axis=i+1))
    for j in range(3, modulus.bit_length()-1):
        D = 1 << j
        if D*D < 4*modulus or modulus//D > 128:
            continue
        cols, kernels[D], info = tangent8(chart, D)
        scales.append(info)
        for c,col in enumerate(cols):
            add(col, dict(kind='translation', D=D, column=c))
    stages = [stage('affine_and_translations')]
    odd_columns = []
    for k in (2, 3):
        for axes in combinations(range(n), k):
            v = planes8(B[:,axes].sum(axis=1)//2)
            if k == 3:
                low, middle, _ = reduce(v)
                if low:
                    raise AssertionError('majority deviated from its quadratic parity')
                if middle:
                    odd_columns.append((axes,middle))
            add(v, dict(kind='count', axes=axes, mask=0, offset=0))
        stages.append(stage('through_unsigned_arity_'+str(k)))
        if k == 2:
            reduce = G.quotient()
    residual, w = G.solve(target)
    choice = [] if w is None else [dict(c, weight=digit8(w, i)) for i,c in enumerate(descriptors) if digit8(w, i)]
    result = dict(parent_modulus=modulus, child_modulus=8*modulus, parent_variables=n,
                  parent_fingerprint=inverse_leaf_fingerprint(parent), scales=scales, stages=stages,
                  coefficients=choice, candidates=G.count, wall_seconds=time.monotonic()-start,
                  scope='affine, bounded tangent translations, two-input AND and three-input majority')
    if residual==ZERO8:
        result['decoder_replay']=replay_decoder(chart, choice, kernels)
        result['constructed_variable_count']=n+3+stages[-1]['correction_cells']
    low, target_middle, _ = reduce(target)
    if not low:
        # Only odd-weight majority cells can fix plane one after the ANDs
        # and free translations are factored out. This is a necessary
        # projection, never a full three-bit feasibility claim.
        witness, chosen = projected_seed(odd_columns, target_middle, n)
        result['projected_odd_majority'] = dict(nonzero_columns=len(odd_columns),
            trials=12, best_witness_count=None if witness is None else len(witness),
            example_axes=witness, used_odd_majorities_in_full_witness=sum(
                c['kind']=='count' and len(c['axes'])==3 and c['weight']&1 for c in choice),
            density_samples=chosen, exact_full_lift=False)
        if witness:
            anchors = set.intersection(*(set(axes) for axes in witness))
            profiles = []
            for j in sorted(anchors):
                pair = []
                for keep in (True,False):
                    scope = [(axes,col) for axes,col in odd_columns if (j in axes)==keep]
                    rem,w,_,_ = relation_coset([col for _,col in scope],target_middle)
                    pair.append(dict(contains_anchor=keep, columns=len(scope), member=not rem,
                                     witness_count=None if rem else w.bit_count()))
                profiles.append(dict(axis=j, scopes=pair))
            result['projected_odd_majority']['shared_anchor_controls'] = profiles
    atomic_json(output,result)
    print(json.dumps({k:v for k,v in result.items() if k!='coefficients'}), flush=True)


def projected_seed(columns, target, n):
    best=None
    counts=[]
    indices=list(range(len(columns)))
    rng=Random(2710+n)
    for i in range(12):
        if i:
            rng.shuffle(indices)
        residual, w, _, _ = relation_coset([columns[j][1] for j in indices],target)
        if residual:
            return None,counts
        axes=[columns[j][0] for k,j in enumerate(indices) if w>>k&1]
        counts.append(len(axes))
        if best is None or len(axes)<len(best):
            best=axes
    return best,counts


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')
    p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--fingerprint')
    a = p.parse_args()
    run(a.source, a.modulus, a.output, a.fingerprint)
