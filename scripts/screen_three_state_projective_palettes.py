"""Find seven-bit projective digit banks with antipodal-disjoint witnesses."""

import argparse
from itertools import combinations, combinations_with_replacement, islice, product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


UNIVERSAL_DIGITS={7:(1,3),11:(1,1,5),13:(1,2,4),23:(1,1,3,13),29:(1,2,3,13),31:(1,2,7,15)}
DEFAULT_BANK={7:4,11:5,13:5,23:7,29:7,31:7}

def good_ratios(p, digits):
    """Whether the four weighted ternary digits cover F_p for {0,1,k}."""
    good=[]
    for k in range(2,p):
        v={sum(a*b for a,b in zip(values,digits,strict=True))%p
           for values in product((0,1,k),repeat=len(digits))}
        if len(v)==p:
            good.append(k)
    return tuple(good)


def group_pairs(left, right, slopes, p, ratios):
    out=[]
    for slope in slopes:
        words=np.flatnonzero((left!=0)&((right-slope*left)%p==0)).tolist()
        pairs=[(i,j) for i,j in combinations(words,2)
               if int(left[j])*pow(int(left[i]),-1,p)%p in ratios]
        used=[(a,b) for a,b in combinations(pairs,2) if not set(a)&set(b)]
        if not used:
            return None
        relevant=sorted({pair for a,b in used for pair in (a,b)})
        out.append(relevant)
    return out


def run(p,n,seed,keep,complement=False,geometric=False,bank_width=None,exact=False):
    raw=compile_shared_inverse_leaf(p)
    e={k:raw[k] for k in PARENT_FIELDS}
    p,d,words,R,_,_,x,y=_parent_chart(e,None)
    if len(words)!=p-1 or any((w^((1<<d)-1)) not in words for w in words):
        raise ValueError('complement-paired parent chart required')
    s=bank_width or DEFAULT_BANK[p];digits=(1,3,9,27) if geometric else UNIVERSAL_DIGITS[p]
    ratios=frozenset(good_ratios(p,digits))
    if set(map(int,ratios))!={pow(i,-1,p) for i in ratios}:
        raise ValueError('ratio admissibility must be symmetric')
    if not geometric and len(ratios)!=p-2:
        raise ValueError('universal schedule does not replay')
    slope=tuple(int(yy)*pow(int(xx),-1,p)%p for xx,yy in zip(x,y,strict=True))
    classes=sorted(set(slope));rng=np.random.default_rng(seed)
    if any(slope.count(k)!=2 for k in classes):
        raise ValueError('quadratic inverse slope does not form signed pairs')
    bits=(np.arange(1<<s)[:,None]>>np.arange(s))&1
    seen=set();rows=[];screened=0;passed=0
    if exact:
        if (p,s)!=(7,4):
            raise ValueError('exhaustive palette census is bounded to p=7, width=4')
        scan=combinations_with_replacement(range(1,p*p),s)
        n=comb(p*p+s-2,s)
    for start in range(0,n,2048):
        if exact:
            symbols=np.array(list(islice(scan,2048)),dtype=np.int64)
            batch=np.stack((symbols//p,symbols%p),axis=1)
            if complement:
                batch=batch[((batch.sum(axis=2)%p)==0).all(axis=1)]
        else:
            batch=rng.integers(0,p,(min(n-start,2048),2,s),dtype=np.int64)
            # A common affine prefix with powers of two is interleaved
            # with unconstrained coefficient pairs.
            batch[::3,0,:]=2**np.arange(s)%p
            if complement:
                batch[:,:,-1]=(-batch[:,:,:-1].sum(axis=2))%p
        L=batch[:,0]@bits.T % p; V=batch[:,1]@bits.T % p
        valid=np.any(batch!=0,axis=1).all(axis=1)
        for k in classes:
            valid &= ((L!=0)&((V-k*L)%p==0)).sum(axis=1)>=4
        screened+=int(valid.sum())
        for i in np.flatnonzero(valid):
            layout=group_pairs(L[i],V[i],classes,p,ratios)
            if layout is None:
                continue
            if complement:
                # Each selected pair for one root maps to its complement
                # for the opposite root. Do not request a shared code.
                layout=[[(a,b) for a,b in pairs if a^b!=(1<<s)-1] for pairs in layout]
                if not all(layout):
                    continue
            passed+=1
            proof=[(int(a),int(b)) for a,b in zip(*batch[i],strict=True)]
            # Axis permutations are interchangeable, not separate trials.
            signature=tuple(sorted(proof))
            if signature in seen:
                continue
            seen.add(signature)
            counts=[len(v) for v in layout]
            if len(rows)<keep:
                rows.append(dict(weights=proof,slope_pairs=dict(zip(classes,layout,strict=True)),
                                 minimum_choices=min(counts),total_choices=sum(counts)))
        if len(rows)>=keep and not exact:
            break
    return dict(prime=p,parent=inverse_leaf_fingerprint(e),parent_width=d,root_words=words,root_slopes=slope,
                bank_width=s,radix_digits=digits,ratios=sorted(ratios),upper_trial_budget=n,seed=seed,
                scanned=min(start+2048,n),four_codes_per_slope=screened,compatible_palettes=passed,
                complement=complement,exhaustive=exact,records=rows)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('output',type=Path);a.add_argument('--prime',type=int,choices=tuple(UNIVERSAL_DIGITS),default=29)
    a.add_argument('--trials',type=int,default=131072);a.add_argument('--seed',type=int,default=2823)
    a.add_argument('--keep',type=int,default=64)
    a.add_argument('--complement',action='store_true')
    a.add_argument('--geometric',action='store_true',help='use the 1,3,9,27 control schedule')
    a.add_argument('--bank-width',type=int,choices=range(3,9))
    a.add_argument('--exact',action='store_true',help='enumerate the bounded p=7, width=4 palette menu')
    v=a.parse_args()
    if v.output.exists() or not 1<=v.trials<=1<<20 or not 1<=v.keep<=200:
        a.error('fresh receipt and bounded palette search required')
    ans=run(v.prime,v.trials,v.seed,v.keep,v.complement,v.geometric,v.bank_width,v.exact);atomic_json(v.output,ans)
    print({k:v for k,v in ans.items() if k!='records'},'kept',len(ans['records']),flush=True)
