"""Exact small-support scan over all signed root sections, not just axis cuts."""

import argparse
from itertools import combinations
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.anchored_prime_square import _directions
from compiler.prime_square_parent_lift import PARENT_FIELDS, _parent_chart
from sat_qubo.shared_inverse_leaf import shared_inverse_portfolio
from scripts.polish_streaming_fixed_leaf import atomic_json


def orientation_words(rows, orbits, axes):
    """Injective orientations modulo simultaneous global complementation.

    Distinct signed root pairs in a prime inverse chart have distinct
    projective slopes. Three roots with the same pair of complementary
    control masks cannot all choose distinct masks, regardless of the QUBO.
    """
    s = len(axes)
    full = (1<<s)-1
    codes = rows[:,[j+1 for j in axes]]@(1<<np.arange(s))
    groups = {}
    for i,(u,v) in enumerate(orbits):
        a,b = int(codes[u]),int(codes[v])
        if a^b!=full:
            raise ValueError('root complement did not complement its controls')
        groups.setdefault(min(a,b),[]).append((i,int(a>b)))
    if any(len(g)>2 for g in groups.values()):
        return None
    indices = np.empty(len(orbits),dtype=np.int64)
    shift = np.empty(len(orbits),dtype=np.int64)
    for k,g in enumerate(groups.values()):
        for j,(i,b) in enumerate(g):
            indices[i] = k
            shift[i] = b^j
    return indices,shift,1<<(len(groups)-1)


def singular_batches(A, p):
    """Find nontrivial kernels by pivoting independently in each batch row."""
    A = A.astype(np.int16,copy=True)
    count,m,n = A.shape
    rank = np.zeros(count,dtype=np.intp)
    seq = np.arange(count)
    ids = np.arange(m)
    inv = np.array([0,*[pow(k,-1,p) for k in range(1,p)]],dtype=np.int16)
    for j in range(n):
        possible = (A[:,:,j]!=0)&(ids[None,:]>=rank[:,None])
        good = possible.any(axis=1)
        has = seq[good]
        q = np.argmax(possible[good],axis=1)
        at = rank[good]
        save = A[has,q].copy()
        A[has,q] = A[has,at]
        row = save * inv[save[:,j],None] % p
        A[has,at] = row
        below = ids[None,:]>at[:,None]
        A[has] = (A[has] - (A[has,:,j]*below)[:,:,None]*row[:,None,:])%p
        rank[good] += 1
    return rank<n


def run(parent, s, seconds):
    p,d,z,rows,l,r,x,y = _parent_chart(parent,None)
    mask = (1<<d)-1
    lookup = {w:i for i,w in enumerate(z)}
    if any((w^mask) not in lookup or x[lookup[w^mask]]!=(-x[i])%p
           for i,w in enumerate(z)):
        raise ValueError('not a signed complementary root chart')
    orbit = np.array([(i,lookup[w^mask]) for i,w in enumerate(z) if w<(w^mask)])
    if len(orbit)!=(p-1)//2 or len(orbit)>18:
        raise ValueError('bounded signed-section census supports up to eighteen pairs')
    end = time.monotonic()+seconds
    skipped, checked, tested, singular = 0,0,0,0
    rec = []
    with_deadline = False
    for axes in combinations(range(d),s):
        if time.monotonic()>=end:
            with_deadline = True
            break
        index = orientation_words(rows,orbit,axes)
        if index is None:
            skipped += 1
            continue
        group,flip,total = index
        D = rows[:,[0,*(j+1 for j in axes)]]
        feature = np.c_[-y[:,None]*D,x[:,None]*D]%p
        checked += 1
        for lo in range(0,total,256):
            if time.monotonic()>=end:
                with_deadline = True
                break
            select = (np.arange(lo,min(lo+256,total),dtype=np.int64)[:,None]<<1 >>group[None,:])&1
            picked = orbit[np.arange(len(orbit))[None,:],select^flip]
            good = singular_batches(feature[picked],p)
            tested += len(picked)
            singular += int(good.sum())
            for seek in picked[good]:
                specification = next(_directions(D[seek],x[seek],y[seek],p,range(1<<s),
                                                 require_full_support=False),None)
                if specification is not None:
                    a,row = specification
                    rec.append(dict(axes=axes,selected_words=sorted(z[i] for i in seek),
                                    anchor=a,projective_row=row.tolist()))
        if with_deadline:
            break
    return dict(prime=p,root_width=d,support_width=s,collision_excluded_supports=skipped,
                examined_supports=checked,tested_orientation_supports=tested,
                nontrivial_kernel_candidates=singular,deadline_reached=with_deadline,records=rec)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--prime',type=int,choices=(29,31),default=31)
    cli.add_argument('--width',type=int,choices=(5,6),default=5)
    cli.add_argument('--seconds',type=int,choices=range(1,91),default=45)
    args = cli.parse_args()
    if args.output.exists():
        cli.error('fresh result file required')
    found = []
    menu = shared_inverse_portfolio(include_adapter_variants=True)[args.prime]
    for key,parent in menu.items():
        if parent['variables']>11 or parent['auxiliary_bits']:
            continue
        try:
            report = run({k:parent[k] for k in PARENT_FIELDS},args.width,args.seconds)
        except ValueError as e:
            report = dict(status='unsupported',reason=str(e))
        report['parent'] = key
        found.append(report)
        atomic_json(args.output,dict(records=found))
        print({k:v for k,v in report.items() if k!='records'},'candidates',len(report.get('records',[])),flush=True)
