"""Construct neighboring wide counters subject to exact shared output ports."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.probe_paid_counter_gate import (
    Mod32Basis, SHARED_CATALOG, alias_context, block_geometry, certified_chart,
    combine, common_fit, gate_fit, inverse_leaf_fingerprint, pack,
)
from scripts.probe_wide_counter_lift import wide_digits
from scripts.polish_streaming_fixed_leaf import atomic_json


def packed_count(words):
    s = (0,0,0,0)
    for w in words:
        s = add_literal(s,w)
    return s


def add_literal(p,w):
    out = []
    for k in p:
        out.append(k^w)
        w &= k
    return tuple(out)


def signed_neighbors(axes,signs,cols,full,mode):
    """One change to the signed sum, evaluated on the actual old chart."""
    base = tuple((j,signs>>i&1) for i,j in enumerate(axes))
    wl = tuple(cols[j]^(full if s else 0) for j,s in base)
    already = {tuple(sorted(base))}
    if mode in ('insert','all'):
        old = packed_count(wl)
        for j,w in enumerate(cols):
            for sign in (0,1):
                key = tuple(sorted((*base,(j,sign))))
                if key not in already:
                    already.add(key)
                    yield key,add_literal(old,w^(full if sign else 0))[1:],'insert'
    if mode in ('swap','drop','all'):
        for k in range(len(axes)):
            old = packed_count((*wl[:k],*wl[k+1:]))
            support = (*base[:k],*base[k+1:])
            if mode in ('drop','all'):
                key = tuple(sorted(support))
                if key not in already:
                    already.add(key)
                    yield key,old[1:],'drop'
            if mode in ('swap','all'):
                for j,w in enumerate(cols):
                    for sign in (0,1):
                        key = tuple(sorted((*support,(j,sign))))
                        if key in already:
                            continue
                        already.add(key)
                        yield key,add_literal(old,w^(full if sign else 0))[1:],'swap'


def two_edit_shared(axes,signs,cols,full,wanted,stop=None):
    """Join two replacement literals with an exact shared-digit constraint.

    After fixing the first literal, rows can require exactly zero or
    one for the second, allow both, or reject both. Intersect those
    conditions before evaluating a full counter or a decoder module.
    """
    pool = tuple(((j,s),v^(full if s else 0)) for j,v in enumerate(cols) for s in (0,1))
    base = tuple((j,signs>>i&1) for i,j in enumerate(axes))
    viewed = tuple(cols[j]^(full if s else 0) for j,s in base)
    goals = tuple(sorted({x for w in wanted for x in (w,w^full)}))
    used = set()
    rhs_rows = {}
    capacities = (1<<len(pool))-1
    original = Counter(base)

    def row_mask(p):
        # p is a single care-row bit. Lazily collect the donor literals
        # whose truth words are set there; only a few rows are needed.
        if p not in rhs_rows:
            rhs_rows[p] = sum(1<<i for i,(_,w) in enumerate(pool) if w&p)
        return rhs_rows[p]

    for i,j in combinations(range(len(base)),2):
        if stop is not None and time.monotonic()>=stop:
            return
        prefix = tuple(t for k,t in enumerate(base) if k not in (i,j))
        old = packed_count(v for k,v in enumerate(viewed) if k not in (i,j))
        for k,(f,c) in enumerate(pool):
            now = add_literal(old,c)
            low,high = now[1:],add_literal(now,full)[1:]
            for a,b in zip(low,high):
                for goal in goals:
                    ones,zeros = a^goal,b^goal
                    if ones&zeros:
                        continue
                    can = capacities&(-1<<k)
                    for q,lit in ((ones,1),(zeros,0)):
                        for _ in range(3):
                            if not q or not can:
                                break
                            p = q&-q
                            cm = row_mask(p)
                            can &= cm if lit else capacities^cm
                            q ^= p
                    while can:
                        l = can&-can
                        can ^= l
                        g,d = pool[l.bit_length()-1]
                        if d&ones!=ones or d&zeros:
                            continue
                        window = tuple(sorted((*prefix,f,g)))
                        if window in used or sum((original&Counter(window)).values())!=len(base)-2:
                            continue
                        used.add(window)
                        yield window,add_literal(now,d)[1:],'double'


def affine_neighbors(axes,signs,bits):
    """Reuse the same signed input linear form with a scaled/shifted count."""
    count = (bits[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
    lo,hi = int(count.min()),int(count.max())
    if lo==hi:
        return
    limit = 15//(hi-lo)
    for a in range(-limit,limit+1):
        if not a:
            continue
        minc,maxc = sorted((a*lo,a*hi))
        for z in range(-minc,16-maxc):
            if (a,z)==(1,0):
                continue
            vals = a*count+z
            yield (a,z),tuple(pack(vals>>i&1) for i in (1,2,3)),'affine'


def run(source,receipt,scaffold,seconds,mode):
    stamp = inverse_leaf_fingerprint(source)
    alias = receipt.get('alias_rule')
    if stamp!=receipt['source_fingerprint'] or stamp!=scaffold['source_fingerprint'] or alias is None:
        raise ValueError('expected matching all-address and compressed-chart receipts')
    old = next(row for row in scaffold['scaffolds'] if row['rule']==alias)
    if old['variables']!=43 or old['verified_low_residues']!=2048:
        raise ValueError('this budget requires the exact one-port removal')
    b,x,y,ad = alias_context(certified_chart(source),source,alias)
    cols = tuple(map(pack,b.T))
    full = (1<<len(b))-1
    canonical = lambda w: min(w,w^full)
    existing = {0,*map(canonical,cols)}
    chunks,target = block_geometry(b,x,y,ad)

    def array(w):
        return np.unpackbits(np.frombuffer(w.to_bytes((len(b)+7)//8,'little'),dtype='uint8'),
                             bitorder='little')[:len(b)].astype(np.int64)

    @lru_cache(maxsize=16384)
    def project(w):
        return combine(chunks(array(w)))

    t = Counter()
    shapes = set()
    passing = []
    stop = time.monotonic()+seconds
    seeds = receipt['arithmetic_seeds']
    if len(seeds)>128:
        raise ValueError('bounded 128-window menu required')
    for axes,signs in seeds:
        if time.monotonic()>=stop or len(passing)>=128:
            break
        a = set(map(canonical,wide_digits(tuple(cols[j] for j in axes),signs,full)))-existing
        base = Mod32Basis()
        for word in a:
            for plane in project(word):
                base.insert(plane)
        if base.solve(target)[1] is not None:
            raise AssertionError('archived seed unexpectedly solves the common local problem')
        t['seed_windows_started'] += 1
        complete = True
        actions = (two_edit_shared(axes,signs,cols,full,a,stop) if mode=='double' else
                   affine_neighbors(axes,signs,b) if mode=='affine' else
                   signed_neighbors(axes,signs,cols,full,mode))
        for signed,d,kind in actions:
            if time.monotonic()>=stop or len(passing)>=128:
                complete = False
                break
            t['signed_'+kind+'_visited'] += 1
            z = set(map(canonical,d))-existing
            if a&z:
                t['signed_'+kind+'_with_shared_paid_output'] += 1
            # Constants or already-paid retained ports are free, even
            # if this makes the two cells' own digit sets disjoint.
            if not z-a or len(a|z)>5:
                continue
            t['signed_'+kind+'_within_budget'] += 1
            key = tuple(sorted(a|z))
            if key in shapes:
                continue
            if len(shapes)>=30000:
                complete = False
                t['shape_limit'] = 1
                break
            shapes.add(key)
            if gate_fit(base,[c for w in z-a for c in project(w)],target):
                t['coupled_'+kind+'_fits'] += 1
                second = {'scale_offset':signed} if kind=='affine' else {'second_signed_literals':signed}
                label = dict(first=[axes,signs],**second,edit=kind,
                             shared_paid=len(a&z),distinct_paid_outputs=len(key),
                             total_variables_after_affine_removal=50+len(key))
                passing.append((label,np.column_stack([array(w) for w in key])))
        if complete and (mode!='double' or time.monotonic()<stop):
            t['seed_windows_completed'] += 1
        else:
            break
    print('NEIGHBORS',dict(t),'distinct menus',len(shapes),flush=True)
    actual = common_fit(b,x,y,passing)
    return dict(source_fingerprint=stamp,alias_rule=alias,mode=mode,scaffold_bits=old['variables'],
                tally=dict(t),distinct_menus=len(shapes),complete=t['seed_windows_completed']==len(seeds),
                local_witnesses=[label for label,_ in passing],full_common_witnesses=actual,
                scope='Signed edits or same-support affine recoding of a seed count. Double mode enforces a shared nonconstant paid output during generation. Pair digits may be identical, complemented, constant or old on the certified chart; at most five new digits. A shared-coefficient local pass still permits arbitrary slice quartics and old shifts.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('scaffold',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,56),default=42)
    p.add_argument('--mode',choices=('swap','drop','insert','all','double','affine'),default='swap')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    src = next(e for e in json.loads(SHARED_CATALOG.read_bytes())['entries'] if e['modulus']==65536)
    out = run(src,json.loads(a.receipt.read_bytes()),json.loads(a.scaffold.read_bytes()),a.seconds,a.mode)
    atomic_json(a.output,out)
    print('FULL',len(out['full_common_witnesses']),out['complete'],flush=True)


if __name__=='__main__':
    main()
