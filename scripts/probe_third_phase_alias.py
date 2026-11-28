"""Search for a second free affine port via a third dynamic orbit substitution."""

import argparse
from collections import Counter
from copy import deepcopy
import json
from math import gcd,lcm
from pathlib import Path
import sys

import numpy as np
import sympy

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.certify_dyadic_affine_alias import (
    BinarySpan, SHARED_CATALOG, certified_chart, inverse_leaf_fingerprint,
    mod_independent_rows, pack, phase_grid, replay_rule, retained_axes,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def upgrade(rule,kept):
    """Change one fixed phase wire to a signed, already existing port."""
    for p in rule['fixed_slots']:
        remain = [j for j in rule['fixed_slots'] if j!=p]
        for i in kept:
            for sign in (False,True):
                if len(remain)<2:
                    values = [[0],[1]] if remain else [[]]
                else:
                    raise ValueError('expected a two- or three-dynamic section')
                for vals in values:
                    child = deepcopy(rule)
                    child['fixed_slots'],child['fixed_values'] = remain,vals
                    child['frozen_slots'] = [*rule['frozen_slots'],p]
                    child['aliases'] = [*rule['aliases'],[i,sign]]
                    order = sorted(zip(child['frozen_slots'],child['aliases']))
                    child['frozen_slots'] = [k for k,_ in order]
                    child['aliases'] = [v for _,v in order]
                    yield child


def primitive_nulls(A,independent):
    """Modular pivots prove the lower bound; integer nulls prove equality."""
    null = []
    for v in sympy.Matrix(A[independent].tolist()).nullspace():
        w = list(map(int,lcm(*(int(q.q) for q in v))*v))
        d = gcd(*w)
        w = [q//d for q in w]
        if sum(map(abs,w))>=2**60 or np.any(A@w):
            return None
        if next(q for q in w if q)<0:
            w = [-q for q in w]
        null.append(w)
    return null


def run(source,receipt,depth):
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp:
        raise ValueError('incompatible source digest')
    ctx = certified_chart(source)
    B,x = ctx['B'],ctx['L']%65536
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    grid = phase_grid(B,x,frozen)
    src = receipt['replayed_rules'] if depth==3 else receipt['multi_elimination_candidates']
    menu = {}
    for r in src[:(3 if depth==3 else 12)]:
        for child in upgrade(r['rule'],kept):
            menu[json.dumps(child,sort_keys=True)] = child
    if len(menu)>1200:
        raise ValueError('bounded 1200-rule menu required')
    stats = Counter()
    rank = Counter()
    archive = []
    seen = set()
    full = (1<<len(grid))-1
    for rule in menu.values():
        try:
            k = replay_rule(B,grid,frozen,rule)
        except ValueError:
            continue
        stats['unique_cover'] += 1
        token = k.astype('uint16').tobytes()
        if token in seen:
            continue
        seen.add(token)
        sub = B[np.ix_(k,kept)]
        r2 = len(BinarySpan((full,*map(pack,sub.T))).basis)
        if r2>=44:
            rank[r2] += 1  # lower bound suffices to rule out saving two
            continue
        A = np.c_[np.ones(len(sub),dtype=np.int64),sub]
        basis = mod_independent_rows(A)
        r = len(basis)
        rank[r] += 1
        if r>=44:
            continue
        null = primitive_nulls(A,basis)
        if null is None:
            stats['rank_ambiguous'] += 1
            continue
        stats['two_or_more_exact'] += 1
        if not any(abs(q)==1 for w in null for q in w[1:]):
            continue
        ar = dict(rule=rule,affine_rank=r,affine_deficit=45-r,old_axis_order=kept,
                  primitive_nulls=null,independent_rows=basis.tolist())
        if len(archive)<96 or r<archive[-1]['affine_rank']:
            archive.append(ar)
            archive.sort(key=lambda a:(a['affine_rank'],sum(sum(abs(q) for q in j) for j in a['primitive_nulls'])))
            archive = archive[:96]
    print('DYNAMIC ALIASES',depth,len(menu),len(seen),dict(stats),dict(rank),flush=True)
    return dict(source_fingerprint=stamp,dynamic_aliases=depth,rules=len(menu),distinct_unique_covers=len(seen),
                tally=dict(stats),rank_lower_bounds=dict(sorted(rank.items())),multi_elimination_candidates=archive,
                scope='All signed substitutions into one more previously fixed phase port on the retained seed menu. Cover checked exactly. Lower ranks are only asserted when null vectors replay on all 2048 rows.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--depth',type=int,choices=(3,4),default=3)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    leaf = next(e for e in json.loads(SHARED_CATALOG.read_bytes())['entries'] if e['modulus']==65536)
    result = run(leaf,json.loads(a.receipt.read_bytes()),a.depth)
    atomic_json(a.output,result)


if __name__=='__main__':
    main()
