"""Small exact coordinate polish with a self-contained transported proof.

Enumerate only the complete zero-word gauges, not a large native cube.
Coupler magnitudes cannot change under coordinate complements. Reaching
that bound proves maxQ optimal for THIS fixed energy's complement class,
not across all QUBOs, radices or positive-cell decompositions.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.certified_cell_gauge import gauged_lift
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf_certificate,metrics,inverse_leaf_fingerprint
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh immutable typed gauge receipt required')
    before=sha(SHARED_CATALOG)
    if before!='6a15c1300fc688abdf9a76819a898c92c1689ead58b746d36bc06652f87ae395':
        raise ValueError('reviewed36/Q7 source catalog changed')
    payload=json.loads(SHARED_CATALOG.read_bytes());source=copy.deepcopy(next(p for p in payload['entries'] if p['modulus']==16384))
    source['verification']=verify_shared_leaf_certificate(source)
    n=source['variables'];words=np.asarray(source['verification']['all_zero_words'],dtype=np.uint64)
    if n!=36 or len(words)!=8192 or sum(map(abs,source['coefficients']))>=2**40:
        raise ValueError('bounded reviewed36-port zero chart required')
    _,linear,pairs=_zero_auxiliary_terms(source['coefficients'],n)
    bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    matrix=np.zeros((n,n),dtype=np.int64)
    for (i,j),value in pairs.items():matrix[i,j]=matrix[j,i]=value
    new_linear=(1-2*bits)*(bits@matrix+np.asarray(linear,dtype=np.int64))
    floor=max(map(abs,pairs.values()),default=0)
    scores=[(max(floor,int(np.max(np.abs(row)))),int(np.count_nonzero(row)),int(np.sum(np.abs(row))),int(word))
            for word,row in zip(words,new_linear)]
    score=min(scores);point=gauged_lift(source,score[-1])
    point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    if (point['metrics']['maxQ'],point['metrics']['nnz'],point['metrics']['L1'])!=(6,165,386) or floor!=6:
        raise ValueError('reviewed fixed-energy coefficient improvement changed')
    if point['verification']['invalid_semantic_gap']!=1 or point['verification']['unit_pairs']!=8192:
        raise ValueError('coordinate polish lost complete arithmetic or exact gap')
    atomic_json(output,dict(status='exact_zero_gauge_typed_lift_verified',candidate=point,
        source_fingerprint=inverse_leaf_fingerprint(source),source_catalog_sha256=before,
        gauge_word=score[-1],zero_word_gauges_examined=len(words),selected_score=list(score),
        invariant_maximum_pair_coefficient=floor,
        maxQ_optimal_within_THIS_fixed_coordinate_complement_class=point['metrics']['maxQ']==floor,
        nnz_L1_optimality_only_within_examined_zero_energy_gauges=True,
        global_encoding_optimality_proved=False,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False))
    print('ZERO_GAUGE_TYPED',point['metrics'],'gauge',score[-1],'fixed_pair_bound',floor,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
