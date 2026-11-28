"""Audit reusable shared cores from ALL affine source catalogs in data/.

Source filenames and stored score claims are not trusted. Opaque auxiliaries
are explicitly skipped; witness/coefficient widths are checked. Alias proposals
are accepted only after an independent complete CHILD cube audit. Large points
already dominated by a smaller/lower-coefficient incumbent are not expanded.
This recovers old constructive work; it is not new modulus discovery.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import quotient_affine_candidate,verify_shared_leaf,metrics
from compiler.partial_alias_gauges import best_capped_gauge
from scripts.polish_streaming_fixed_leaf import atomic_json


def normalized_record(raw):
    if raw.get('target')!=1 or raw.get('auxiliary_bits',0):
        raise ValueError('not a zero-auxiliary unit source')
    L,R=raw['left_basis'],raw['right_basis'];n=len(L)+len(R)
    if len(raw['coefficients'])!=n*(n+1)//2+1:
        raise ValueError('source coefficient count differs from declared ports')
    verification=raw.get('verification',{})
    verification=verification if isinstance(verification,dict)else{}
    words=raw.get('expected_raw_zero_words',verification.get('all_zero_words'))
    if words is None:
        words=[]
        for _,bits,aux in raw.get('zero_witnesses',[]):
            if aux or len(bits)!=n or any(bit not in(0,1)for bit in bits):
                raise ValueError('source witness width/auxiliary mismatch')
            words.append(sum(int(v)<<i for i,v in enumerate(bits)))
    if not words:raise ValueError('no complete semantic source witness proposals')
    return dict(raw,modulus=int(raw['modulus']),target=1,variables=n,auxiliary_bits=0,
                expected_raw_zero_words=sorted(set(map(int,words))))


def run(output,baseline):
    if output.exists():raise ValueError('fresh source census required')
    began=time.monotonic();records=[];candidates=[]
    incumbents={e['modulus']:e for e in json.loads(baseline.read_bytes())['entries']}
    for path in sorted((ROOT/'sat_qubo/data').glob('qubo_mod_n_eq_k_affine*.json')):
        data=json.loads(path.read_bytes());digest=hashlib.sha256(path.read_bytes()).hexdigest()
        for index,raw in enumerate(data.get('entries',[])):
            record=dict(source_file=path.name,source_sha256=digest,index=index,modulus=raw.get('modulus'))
            records.append(record)
            if raw.get('target')!=1 or raw.get('auxiliary_bits',0):
                record.update(status='skipped_nonunit_or_opaque_auxiliary_source',auxiliary_bits=raw.get('auxiliary_bits',0));continue
            try:r=normalized_record(raw);leaf=quotient_affine_candidate(r)
            except ValueError as e:
                record.update(status='source_schema_rejected_NOT_a_mathematical_negative',message=str(e));continue
            record.update(source_variables=r['variables'],native_variables=leaf['variables'],proposed_metrics=metrics(leaf))
            old=incumbents.get(leaf['modulus']);paircap=metrics(leaf)['maxJ']*4
            if leaf['auxiliary_bits']:
                record['status']='skipped_hidden_auxiliary_quotient';continue
            if leaf['variables']>21:
                record['status']='large_proposal_not_expanded';continue
            if old and(old['variables']<leaf['variables']and metrics(old)['maxQ']<=paircap):
                record['status']='strictly_dominated_size_and_coupler_floor_not_expanded';continue
            audit=verify_shared_leaf(leaf)
            best=best_capped_gauge(leaf,cap=64)['candidate']
            if best is None:raise ValueError('verified small source lacks a finite retained gauge')
            best['verification']=verify_shared_leaf(best);best['metrics']=metrics(best)
            best['affine_source_record']=r
            best['affine_source_provenance']=dict(source_file=path.name,source_sha256=digest,index=index)
            record.update(status='shared_quotient_complete_cube_verified',verified_metrics=metrics(best))
            candidates.append(best)
    result=dict(format='cryptoqubo.all-affine-shared-source-census.v1',
        status='all_affine_source_catalog_rows_classified',records=records,candidates=candidates,
        baseline_shared_sha256=hashlib.sha256(baseline.read_bytes()).hexdigest(),
        new_modulus_discovery_claimed=False,production_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result)
    print([(c['modulus'],c['variables'],c['metrics']['maxQ'])for c in candidates],result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--baseline',type=Path,required=True);a=p.parse_args();run(a.output,a.baseline)
