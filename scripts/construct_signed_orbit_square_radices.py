"""Construct square-output covers from signed multiplicative group orbits.

When2k divides p-1,take half of a coset of the subgroup of order2k as
k digit weights. Multiplication acts as signed digit permutations. Test
every offset not already ruled out by the analytic reflection bound.
This generates radix covers,NOT a QUBO or a linear multiplication compiler.
"""
from pathlib import Path
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quadratic_residue_cover_bounds import union_lower_bound,output_width_lower_bound,tight_minus_three_obstruction
from scripts.enumerate_affine_square_covers import rotate
from scripts.polish_streaming_fixed_leaf import atomic_json


def primitive(p):
    factors=[d for d in range(2,p)if(p-1)%d==0 and all(d%e for e in range(2,int(d**.5)+1))]
    return next(g for g in range(2,p)if all(pow(g,(p-1)//d,p)!=1 for d in factors))


def construct(p,k):
    start=time.monotonic();out=[]
    if(p-1)%(2*k):return dict(modulus=p,width=k,applicable=False,reason='2k does not divide p-1')
    g=primitive(p);step=pow(g,(p-1)//(2*k),p);orbits=set()
    for a in range(1,p):orbits.add(tuple(sorted({min(a*pow(step,j,p)%p,(-a*pow(step,j,p))%p)for j in range(2*k)})))
    need=0
    for x in range(p):need|=1<<(x*x%p)
    allowed_centers=[t for t in range(p)if union_lower_bound(p,t)<=1<<k]
    offsets_tested=0
    for weights in sorted(orbits):
        if len(weights)!=k:raise ValueError('signed subgroup half-orbit has wrong width')
        S=1
        for w in weights:S|=rotate(S,w,p)
        for center in allowed_centers:
            a=(center-sum(weights))*pow(2,-1,p)%p
            offsets_tested+=1
            if rotate(S,a,p)&need==need:out.append(dict(weights=list(weights),offset=a,center=center))
    return dict(modulus=p,width=k,applicable=True,signed_group_order=2*k,signed_cosets=len(orbits),offsets_tested=offsets_tested,covers=out,
        all_affine_output_covers_NOT_enumerated=True,proved_general_output_width_bound=output_width_lower_bound(p),
        general_minus_three_moment_obstruction=tight_minus_three_obstruction(p),seconds=time.monotonic()-start)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    results=[construct(m,k)for m,k in((13,3),(41,5),(61,5),(73,6),(97,6),(109,6),(113,7),(137,7),(257,8),(4093,11))]
    atomic_json(a.output,dict(status='signed_multiplicative_orbit_output_radices_constructed',records=results,
        no_QUBO_or_uniform_linear_family_claim=True));print([(r['modulus'],r['applicable'],len(r.get('covers',[])))for r in results],flush=True)
