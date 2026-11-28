"""Complete tight-regime output-radix generation by reflection and moments.

Normalize reflection centers to0,1,and a fixed nonsquare using square
scaling. Mandatory QR/reflected-QR values give a minimal symmetric image
MULTISET;fixed reflection points have even multiplicity. Enumerate only
the remaining orbit multiplicities,then recover weights algebraically.
Huge defect spaces are explicitly skipped,never reported infeasible.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from math import comb
from collections import Counter
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.moment_radix import recover_weights,image_counts
from scripts.polish_streaming_fixed_leaf import atomic_json


def construct(p,k,maximum_measures=200000,seconds=150):
    began=time.monotonic();deadline=began+seconds;A={x*x%p for x in range(p)};nonres=next(v for v in range(1,p)if v not in A)
    records=[];found={};complete=True;status_counts=Counter();raw=1<<k
    for center in(0,1,nonres):
        S=A|{(center-v)%p for v in A};half=center*pow(2,-1,p)%p;base=[int(v in S)for v in range(p)]
        if base[half]:base[half]+=1
        deficit=raw-sum(base)
        record=dict(center=center,mandatory_raw_mass=sum(base),deficit=deficit,measures_checked=0)
        records.append(record)
        if deficit<0:record['status']='reflection_cover_bound';continue
        if deficit%2:raise ValueError('reflection multiset mass has wrong parity')
        extra=deficit//2;orbits=sorted({tuple(sorted((v,(center-v)%p)))for v in range(p)})
        number=comb(len(orbits)+extra-1,extra);record['candidate_measures']=number
        if number>maximum_measures:record['status']='defect_space_not_enumerated';complete=False;continue
        den=pow(raw,-1,p);baseline=[sum(c*pow((v-half)%p,j,p)for v,c in enumerate(base))*den%p for j in range(2*k+1)]
        contributions=[]
        for u,v in orbits:contributions.append([(pow((u-half)%p,j,p)+pow((v-half)%p,j,p))*den%p for j in range(2*k+1)])
        for selection in combinations_with_replacement(range(len(orbits)),extra):
            if record['measures_checked']%128==0 and time.monotonic()>=deadline:
                complete=False;record['status']='bounded_measure_search_unresolved';break
            M=[(v+sum(contributions[i][j]for i in selection))%p for j,v in enumerate(baseline)]
            if M[0]!=1:raise ValueError('candidate multiset normalization failed')
            candidate,status=recover_weights(M,p,k,center);record['measures_checked']+=1;status_counts[status]+=1
            if status=='unsupported_zero_cumulant':complete=False
            if candidate is None:continue
            expected=base.copy()
            for i in selection:
                u,v=orbits[i];expected[u]+=1;expected[v]+=1
            actual=image_counts(candidate['weights'],candidate['offset'],p)
            if actual!=expected:status_counts['full_distribution_mismatch']+=1;continue
            if any(not actual[v]for v in A):raise ValueError('moment candidate lost quadratic residue cover')
            key=(tuple(candidate['weights']),candidate['offset']);found[key]=dict(candidate,center=center,extra_orbit_indices=list(selection),full_image_counts=actual)
        if 'status'not in record:record['status']='all_candidate_measures_enumerated'
    return dict(modulus=p,width=k,complete_up_to_square_scaling_literal_gauges_and_permutations=complete,reflection_center_records=records,
        recovered_covers=list(found.values()),status_counts=dict(status_counts),seconds=time.monotonic()-began,
        no_QUBO_or_uniform_linear_family_claim=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    rows=[]
    for modulus,width in((13,3),(29,4),(41,5),(43,5),(61,5),(79,6),(83,6),(113,6),(4093,11)):
        r=construct(modulus,width);rows.append(r);atomic_json(a.output,dict(status='moment_radix_constructor_in_progress',records=rows))
    atomic_json(a.output,dict(status='moment_radix_constructor_finished',records=rows));print([(r['modulus'],len(r['recovered_covers']),r['complete_up_to_square_scaling_literal_gauges_and_permutations'])for r in rows],flush=True)
