"""Independent integer monomial check of a collective zero-chart direction.

This proves values on the old zero chart only. It intentionally does NOT
certify a new QUBO, missing-fiber coverage, or positivity outside that chart.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.diagnose_quadratic_zero_face import cut_rows,replay
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify(data,proof):
    face=proof['zero_face'];selected=face['selected_zero_words'];n=face['width'];replay(selected,face)
    pairs,_bits,_C=cut_rows(selected,n);v=tuple(data['best_positive_chart_vector'])
    if (len(v)!=len(pairs) or any(type(x) is not int or x<0 for x in v) or not any(v)
            or sum(bool(x) for x in v)!=data['best_support']):raise ValueError('exact nonzero positive chart vector/support required')
    if any(sum(a*b for a,b in zip(row,v)) for row in face['integer_row_relations']):
        raise ValueError('positive vector violates an exact row dependency')
    direction=data['native_quadratic_direction'];q=tuple(direction['coefficients']);scale=direction['chart_energy_multiplier']
    if (len(q)!=n*(n+1)//2+1 or any(type(x) is not int for x in q) or type(scale) is not int or scale<1):
        raise ValueError('exact native quadratic coefficients and positive integer scale required')
    support=[i for i,x in enumerate(v) if x]
    if direction['nonzero_pair_indices']!=support or data['released_antipodal_pair_words']!=[pairs[i] for i in support]:
        raise ValueError('release words differ from the actual positive support')
    columns=tuple(combinations(range(n),2));mask=(1<<n)-1
    for w,value in zip(pairs,v):
        for word in (w,mask^w):
            bits=tuple(word>>j&1 for j in range(n))
            energy=q[-1]+sum(c*x for c,x in zip(q[:n],bits))
            energy+=sum(c*bits[i]*bits[j] for c,(i,j) in zip(q[n:-1],columns))
            if energy!=scale*value:raise ValueError('independent native monomials disagree with the claimed old-chart energy')
    arithmetic={}
    if 'core_decoder' in proof:
        decoder=proof['core_decoder'];H=decoder['modulus']//8
        labels=sorted({(decoder['right_offset']+sum(c*(word>>j&1) for j,c in enumerate(decoder['right_weights'])))%H
            for i in support for word in (pairs[i],mask^pairs[i])})
        period=2
        while period<=H:
            classes=sorted({y%period for y in labels})
            if {y for y in range(1,H,2) if y%period in classes}==set(labels):break
            period*=2
        arithmetic=dict(released_unit_prefix_labels=labels,smallest_dyadic_period=period,
            residue_classes=classes,arithmetic_coset_description_is_FINITE_not_uniform_compiler=True)
    return dict(format='cryptoqubo.independent-positive-zero-face-direction.v1',status='verified_chart_direction_only',
        width=n,source_zero_words=len(selected),released_antipodal_pairs=len(support),
        old_zero_words_with_positive_energy=2*len(support),exact_integer_dependencies_and_monomials_replayed=True,
        full_cube_soundness_NOT_established=True,alternate_semantic_witnesses_NOT_established=True,
        new_QUBO_or_uniform_compiler_NOT_claimed=True,arithmetic_release_signature=arithmetic)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    data=json.loads(a.source.read_text());proof=json.loads(a.face_proof.read_text())
    if Path(data['source']).resolve()!=a.face_proof.resolve():raise ValueError('direction belongs to a different face proof')
    result=verify(data,proof);result.update(source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),
        face_proof_sha256=hashlib.sha256(a.face_proof.read_bytes()).hexdigest())
    atomic_json(a.output,result);print(result,flush=True)
