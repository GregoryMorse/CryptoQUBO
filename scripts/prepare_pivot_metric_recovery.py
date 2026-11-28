"""Prepare a newly screened complete representative chart for metric recovery.

The existing integer QUBO is a decoder-identical REFERENCE, not a zero row,
MIP start or blend on the new chart. Build its full saturated integer kernel
independently and save each source-bound stage for later replay.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features,separate,side_residues,thresholds
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,reduce_basis
from sat_qubo.modular_cache import load_modular_cache


def run(source,catalog,prefix):
    started=time.monotonic();data=json.loads(source.read_text())
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    paths={k:prefix.with_name(prefix.name+'.'+k+'.json')for k in('profile','relaxation','kernel','preparation')}
    if any(p.exists()for p in paths.values()):raise ValueError('fresh recovery prefix required')
    if(data['format']!='cryptoqubo.modular-transversal-pivots.v1'
       or data['source_catalog_sha256']!=sha(catalog)or not data.get('best_numeric_chart')
       or data.get('left_offset',0)or data.get('right_offset',0)or data['auxiliary_bits']):
        raise ValueError('source-bound complete native zero-offset LP chart required')
    p=data['modulus'];L=data['left_basis'];R=data['right_basis'];n=len(L)+len(R)
    e=load_modular_cache(catalog)[p,1,False]
    if n>20 or list(e[2])!=L or list(e[3])!=R or e[4]or e[7]:raise ValueError('decoder changed')
    selected=sorted(data['best_numeric_chart']);point=np.asarray(data['best_numeric_coefficients'],dtype=float)
    left=side_residues(L,p);right=side_residues(R,p);_,Z=features(selected,n);Z=Z.astype(np.int64)
    if(set(map(int,left))!=set(range(p))or set(map(int,right))!=set(range(p))
       or len(selected)!=p-1 or len({int(left[w&((1<<len(L))-1)])for w in selected})!=p-1
       or np.any(thresholds(selected,left,right,len(L),p,1))or np.max(np.abs(Z@point))>1e-6):
        raise ValueError('incomplete or invalid restored chart')
    bad,numeric=separate(point,left,right,p,1)
    if bad is None or bad or numeric['status']!='verified':raise ValueError('numeric LP failed fresh global screening')
    bad,reference=separate(e[6],left,right,p,1,exact=True)
    if bad is None or bad or reference['status']!='verified':raise ValueError('reference QUBO failed fresh exact audit')
    profile=dict(format='cryptoqubo.representative-chart-profile.v1',
        status='complete_numeric_chart_with_separate_integer_reference',modulus=p,k=1,
        left_basis=L,right_basis=R,variables=n,auxiliary_bits=0,left_offset=0,right_offset=0,
        selected_words=selected,source_catalog_sha256=sha(catalog),source_chart_sha256=sha(source),
        numeric_cube_audit=numeric,integer_reference_audit=reference,
        old_integer_on_required_chart=not bool(np.any(Z@np.asarray(e[6]))),
        old_integer_is_reference_NOT_a_kernel_generator_or_blend=True)
    atomic_json(paths['profile'],profile)
    relaxation=dict(modulus=p,target=1,left_basis=L,right_basis=R,auxiliary_bits=0,
        selected_words=selected,known_constraint_words=data['valid_constraint_words'],
        attempts=[dict(integer=False,status='lp_feasible',continuous_coefficients=point.tolist())],
        numeric_screen_is_NOT_an_integer_catalog_certificate=True)
    atomic_json(paths['relaxation'],relaxation)
    B,proof=full_smooth_kernel(Z);B,reduction=reduce_basis(B)
    kernel=dict(full_reduced_integer_basis=B.tolist(),full_integer_kernel_proof=proof,
        exact_LLL=reduction,profile_sha256=sha(paths['profile']),
        source_integer_reference_NOT_added_to_the_kernel=True)
    atomic_json(paths['kernel'],kernel)
    result=dict(status='fresh_complete_chart_full_integer_kernel_prepared',modulus=p,
        zero_rank=int(n*(n+1)//2+1-len(B)),kernel_dimension=len(B),
        old_integer_on_required_chart=profile['old_integer_on_required_chart'],
        required_reference_only_recovery=True,source_sha256=sha(source),
        artifacts={k:str(v)for k,v in paths.items()if k!='preparation'},seconds=time.monotonic()-started)
    atomic_json(paths['preparation'],result);print(result,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','catalog','prefix'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.catalog,a.prefix)
