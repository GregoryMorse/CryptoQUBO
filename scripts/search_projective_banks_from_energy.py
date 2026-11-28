"""Chart-first search: obtain a bank relation from integer ground states."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart,_lift_root_labels
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.screen_three_state_projective_palettes import UNIVERSAL_DIGITS,good_ratios
from scripts.polish_streaming_fixed_leaf import atomic_json


def bank_kernel(rows,labels,bit,zeros,prime,digits):
    """Joint field linear system for projective increments and affine lift."""
    x,y=labels;sz=bit.shape[1];n=rows.shape[1]
    diffs=[];lift=[]
    scale=sum(digits)%prime
    for a,b,row,valid in zip(x,y,rows,zeros,strict=True):
        z=bit[valid];delta=z[1:]-z[0]
        pair=np.c_[-b*delta,a*delta]
        diffs.extend(np.c_[pair,np.zeros((len(delta),2*n),dtype=np.int64)])
        lift.append(np.r_[scale*b*z[0],-scale*a*z[0],b*row,a*row])
    K=nullspace_mod_prime(np.asarray((*diffs,*lift),dtype=np.int64),prime)
    return K


def readout_from_bank(rows,labels,bit,zeros,prime,digits,rng):
    k=bit.shape[1]
    K=bank_kernel(rows,labels,bit,zeros,prime,digits)
    if not len(K) or not np.all((K[:,:k]!=0).any(axis=0)|(K[:,k:2*k]!=0).any(axis=0)):
        return 0,None
    for z in zeros:
        # If there are fewer than three distinct affine value functions,
        # no point of the coefficient space can provide three digits.
        A=bit[z]@K[:,:k].T%prime
        if len(np.unique(A,axis=0))<3:
            return 1,None
    tests=np.r_[np.eye(len(K),dtype=np.int64),rng.integers(0,prime,(48,len(K)),dtype=np.int64)]
    for val in tests@K%prime:
        if not ((val[:k]!=0)|(val[k:2*k]!=0)).all():
            continue
        a=bit@val[:k]%prime
        if all(len(set(a[z]))>=3 for z in zeros):
            return 2,val.tolist()
    return 2,None


def mixed_readout(rows,labels,bit,zeros,prime,rng):
    k=bit.shape[1]
    K=bank_kernel(rows,labels,bit,zeros,prime,(1,))
    if not len(K) or not np.all((K[:,:k]!=0).any(axis=0)|(K[:,k:2*k]!=0).any(axis=0)):
        return None
    # For mixed banks require at least two usable values in every context,
    # while leaving the third (or later) values to be supplied cooperatively.
    tables=[bit[z]@K[:,:k].T%prime for z in zeros[:len(zeros)//2]]
    if any(len(np.unique(A,axis=0))<2 for A in tables):
        return None
    best=None;result=None
    vectors=np.r_[np.eye(len(K),dtype=np.int64),rng.integers(0,prime,(24,len(K)),dtype=np.int64)]
    for val in vectors@K%prime:
        if not ((val[:k]!=0)|(val[k:2*k]!=0)).all():
            continue
        l=bit@val[:k]%prime
        sets=[sorted({int((w-l[z[0]])%prime) for w in l[z]}) for z in zeros]
        size=tuple(map(len,sets))
        if min(size)<2:
            continue
        rank=(sum(n>2 for n in size),min(size),sum(size),max(size))
        if best is None or rank>best:
            best=rank; result=dict(readout=val.tolist(),left_differences=sets,cardinalities=size)
    return result


def run(p,width,trials,seconds,seed,minimum=3,*,mixed=False):
    entry=compile_shared_inverse_leaf(p)
    parent={k:entry[k] for k in PARENT_FIELDS}
    p,d,roots,rows,l,r,x,y=_parent_chart(parent,None)
    _lift_root_labels(p,rows,l,r,x,y)
    digits=UNIVERSAL_DIGITS[p]
    if len(good_ratios(p,digits))!=p-2:
        raise ValueError('digit coverage certificate failed')
    s=width;n=1<<s
    bits=(np.arange(n)[:,None]>>np.arange(s))&1
    I,J=np.asarray(list(combinations(range(s),2))).T
    spins=2*bits-1
    pair=(spins[:,I]*spins[:,J]).T
    raw=2*rows[:len(roots)//2,1:]-1
    if not np.array_equal(rows[:len(roots)//2,1:],1-rows[len(roots)//2:,1:][::-1]):
        raise ValueError('census requires the complement-balanced sorted root chart')
    rng=np.random.default_rng(seed);end=time.monotonic()+seconds
    tested=0;degenerate=0;kernel=0;three=0;seen=set();ans=None;max_min=0
    portfolio={};binary_count=0
    for start in range(0,trials,1024):
        if time.monotonic()>=end:
            break
        b=min(1024,trials-start)
        # Small common coupler offsets promote degeneracy, then sparse
        # perturbations break the unhelpful all-output permutation symmetry.
        C=rng.integers(-1,2,(b,len(I)),dtype=np.int64)
        C[:b//3]+=1
        C[b//3:2*b//3]+=1; C[b//3:2*b//3]*=rng.integers(0,2,(b//3,len(I)))
        W=rng.integers(-1,2,(b,d,s),dtype=np.int64)
        W*=rng.integers(0,3,W.shape)>0
        W[::2]*=rng.integers(0,3,W[::2].shape)==0
        E=(raw@W)@spins.T+(C@pair)[:,None,:]
        mask=(E==E.min(axis=2,keepdims=True))
        score=mask.sum(axis=2).min(axis=1)
        max_min=max(max_min,int(score.max()));tested+=b
        for j in np.flatnonzero(score>=minimum):
            if time.monotonic()>=end:
                break
            words=[np.flatnonzero(a) for a in mask[j]]
            key=tuple(tuple(map(int,u)) for u in words)
            if key in seen:
                continue
            seen.add(key);degenerate+=1
            zs=(*words,*(n-1-z for z in words[::-1]))
            if mixed:
                result=mixed_readout(rows,(x,y),bits,zs,p,rng)
                if result is None:
                    continue
                sizes=result['cardinalities'][:len(words)]
                binary_count+=int(max(sizes)==2)
                token=(sizes,tuple(tuple(a) for a in result['left_differences'][:len(words)]))
                rank=(np.abs(W[j]).sum()+np.abs(C[j]).sum(),sum(map(len,zs)))
                if token not in portfolio or rank<portfolio[token][0]:
                    portfolio[token]=rank,dict(result,root_spins_to_bank=W[j].tolist(),
                                                bank_couplings=C[j].tolist(),
                                                ground_words=[sorted(map(int,z)) for z in zs],
                                                energies_half_minima=E[j].min(axis=1).tolist())
                continue
            status,value=readout_from_bank(rows,(x,y),bits,zs,p,digits,rng)
            kernel+=status>=1;three+=status>=2
            if value is not None:
                ans=dict(root_spins_to_bank=W[j].tolist(),bank_couplings=C[j].tolist(),
                         ground_words=[sorted(map(int,z)) for z in zs],readout=value,
                         energies_half_minima=E[j].min(axis=1).tolist())
                break
        if ans:
            break
    result=dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d,bank_width=s,radix_digits=digits,
                variable_count=d+len(digits)*s,seed=seed,tested=tested,maximum_of_minimum_multiplicity=max_min,
                qualified_distinct_ground_charts=degenerate,exposed_kernel=kernel,
                kernel_allows_three_digit_values=three,candidate=ans)
    if mixed:
        family=sorted(portfolio.values(),key=lambda entry:(-sum(x>2 for x in entry[1]['cardinalities']),
                       -min(entry[1]['cardinalities']),entry[0]))
        result.update(banks_found=len(portfolio),strictly_binary_charts=binary_count,
                      ternary_capacity_bank_count=sum(max(r['cardinalities'])>2 for _,r in family),
                      bank_portfolio=[r for _,r in family[:256]])
    return result


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('output',type=Path)
    a.add_argument('--prime',type=int,choices=tuple(UNIVERSAL_DIGITS),default=13)
    a.add_argument('--width',type=int,choices=range(3,9),default=6)
    a.add_argument('--trials',type=int,default=262144)
    a.add_argument('--seconds',type=int,choices=range(1,91),default=35)
    a.add_argument('--seed',type=int,default=2824)
    a.add_argument('--mixed',action='store_true',help='harvest banks for mixed rootwise capacity')
    v=a.parse_args()
    if v.output.exists() or not 1<=v.trials<=1<<21:
        a.error('fresh output and bounded trials required')
    r=run(v.prime,v.width,v.trials,v.seconds,v.seed,2 if v.mixed else 3,mixed=v.mixed);atomic_json(v.output,r)
    print({k:v for k,v in r.items() if k not in ('candidate','bank_portfolio')},
          'candidate',r['candidate'] is not None,flush=True)
