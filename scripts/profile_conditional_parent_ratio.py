"""Exact local witnesses and scalar-repair coefficient envelope.

Inspect every radius-one/two neighbor of the complete proved core zeros.
These witnesses LOWER-bound a sufficient parent multiplier;they are not a
global positivity proof. Enumerating the one-dimensional coefficient norm
then gives an exact necessary coefficient floor for this FIXED pair(P,Q).
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import polynomial
from scripts.polish_streaming_fixed_leaf import atomic_json


def evaluate(q,word,n):
    return q[-1]+sum(q[i]*(word>>i&1)for i in range(n))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in zip(combinations(range(n),2),q[n:-1]))


def split(q,n):
    linear=np.asarray(q[:n],dtype=np.int64);matrix=np.zeros((n,n),dtype=np.int64)
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):matrix[i,j]=matrix[j,i]=v
    return linear,matrix


def inspect(P,Q,n,zeros,known_multiplier):
    if not 1<=n<=44 or len(zeros)>4096 or known_multiplier>20000:raise ValueError('bounded radius audit required')
    if len(P)!=len(Q)or len(P)!=n*(n+1)//2+1:raise ValueError('aligned integer quadratics required')
    if any(evaluate(P,w,n)or evaluate(Q,w,n)for w in zeros):raise ValueError('submitted complete good zeros differ')
    bits=np.asarray([[w>>j&1 for j in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    pl,pj=split(P,n);ql,qj=split(Q,n)
    dp=sign*(pl+bits@pj);dq=sign*(ql+bits@qj)
    lower=1;witness=None;checked=0;outside=0
    def record(p,q,axes):
        nonlocal lower,witness,checked,outside
        checked+=len(p)
        if np.any(p<0)or np.any(q[p==0]<0):raise ValueError('nonnegative parent or conditional graph contradicted')
        positive=p>0;outside+=int(np.sum(positive))
        ratios=np.full(len(p),-1,dtype=np.int64);ratios[positive]=(p[positive]-q[positive])//p[positive]
        r=int(np.argmax(ratios));value=int(ratios[r])
        if value>lower:
            lower=value;word=int(zeros[r])
            for axis in axes:word^=1<<axis
            witness=dict(word=word,source_zero=int(zeros[r]),flipped_axes=list(axes),parent_energy=int(p[r]),conditional_energy=int(q[r]))
    for i in range(n):record(dp[:,i],dq[:,i],(i,))
    for i,j in combinations(range(n),2):record(dp[:,i]+dp[:,j]+pj[i,j]*sign[:,i]*sign[:,j],dq[:,i]+dq[:,j]+qj[i,j]*sign[:,i]*sign[:,j],(i,j))
    if lower>known_multiplier:raise ValueError('witness contradicts already proved global repair')
    if witness:
        w=witness['word'];p=evaluate(P,w,n);q=evaluate(Q,w,n)
        if(p,q)!=(witness['parent_energy'],witness['conditional_energy'])or p<=0 or lower*p+q<1 or(lower-1)*p+q>=1:raise ValueError('exact multiplier witness failed scalar replay')
    # For lambda>max|Q| every nonconstant |lambda*Pj+Qj| is nondecreasing
    # (nonzero integral Pj has magnitude>=1). Beyond this finite range the
    # coefficient norm therefore cannot attain a smaller value.
    upper=max(known_multiplier,max(map(abs,Q))+1)
    candidates=[]
    for multiplier in range(lower,upper+1):
        total=[multiplier*a+b for a,b in zip(P,Q)]
        candidates.append((max(map(abs,total)),sum(v!=0 for v in total),sum(map(abs,total)),multiplier))
    best=min(candidates)
    return dict(neighbor_assignments_checked_with_duplicates=checked,off_parent_neighbor_checks=outside,
                multiplier_necessary_lower_bound=lower,exact_lower_bound_witness=witness,
                known_sufficient_multiplier=known_multiplier,
                scalar_repair_maxQ_necessary_lower_bound=best[0],best_norm_multiplier_ignoring_global_positivity=best[3],
                best_norm_NNZ=best[1],best_norm_L1=best[2],finite_scalar_search_upper=upper,
                global_positivity_at_smaller_multiplier_NOT_proved=True)


def run(proof,output):
    started=time.monotonic();data=json.loads(proof.read_text());leaf=data['shared_leaf'];physical=data['disjoint_leaf']
    n=leaf['variables']-3;Q=tuple(data['conditional_coefficients']);lam=data['parent_multiplier']
    if len(Q)!=n*(n+1)//2+1:raise ValueError('reviewed conditional native core required')
    total=polynomial(tuple(leaf['coefficients']),leaf['variables']);local=polynomial(Q,n)
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2)),0]
    if any(mask>>n for mask in total):raise ValueError('nonfree high orbit energy')
    if any((total.get(mask,0)-local.get(mask,0))%lam for mask in masks):raise ValueError('parent component is not integral')
    P=tuple((total.get(mask,0)-local.get(mask,0))//lam for mask in masks)
    left=[i for i,v in enumerate(leaf['left_weights'])if v];right=[i for i,v in enumerate(leaf['right_weights'])if v]
    lp={i:j+1 for j,i in enumerate(left)};rp={i:len(left)+2+j for j,i in enumerate(right)}
    home=[lp.get(i,rp.get(i))for i in range(n)]
    zeros=sorted({sum((word>>home[i]&1)<<i for i in range(n))for word in physical['verification']['all_zero_words']})
    report=dict(format='cryptoqubo.conditional-parent-ratio-witnesses.v1',status='exact_neighbor_lower_bounds_and_scalar_coefficient_envelope',
                proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),modulus=leaf['modulus'],core_variables=n,
                complete_good_core_zeroes=len(zeros),parent_coefficients=P,conditional_coefficients=Q,
                **inspect(P,Q,n,zeros,lam),seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','multiplier_necessary_lower_bound','known_sufficient_multiplier','scalar_repair_maxQ_necessary_lower_bound','best_norm_multiplier_ignoring_global_positivity','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.proof,a.output)
