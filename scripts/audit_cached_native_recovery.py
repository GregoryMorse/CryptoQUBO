"""Independent literal replay of new integer neighborhood points and failures."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.audit_rational_native_neighborhood import audit as literal_neighborhood
from scripts.audit_full_native_coefficients import design
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(recoveries,cached,kernel,output):
    began=time.monotonic()
    if output.exists():raise ValueError('fresh independent recovery audit required')
    c=json.loads(cached.read_text());k=json.loads(kernel.read_text());C=np.asarray(c['native_basis'],dtype=np.int64)
    if C.shape!=(475,821)or k['core_variables']!=40:raise ValueError('reviewed native475/core40 audit only')
    zeros=k['complete_good_zero_words'];zero_set=set(zeros);reports=[]
    result=dict(status='cached_native_integer_recovery_audit_running',records=reports,global_positivity_NOT_proved=True,catalog_mutated=False)
    for path in recoveries:
        raw=path.read_bytes();r=json.loads(raw)
        if r['source_sha256']['cached']!=hashlib.sha256(cached.read_bytes()).hexdigest()or r['source_sha256']['kernel']!=hashlib.sha256(kernel.read_bytes()).hexdigest():
            raise ValueError('recovery source binding changed')
        initial=r['inherited_invalid_words']
        for index,row in enumerate(r['records']):
            if not row.get('radius_three_witness'):continue
            q=row['coefficients'];z=np.asarray(row['basis_coordinates'],dtype=np.int64)
            if z.shape!=(475,)or np.max(np.abs(z),initial=0)>10**7 or(z@C).tolist()!=q or max(map(abs,q))>r['cap']:
                raise ValueError('saved integer point differs from its exact full-lattice coordinates')
            checked=literal_neighborhood(q,1,40,zeros,initial)
            w=row['radius_three_witness'];energy=int(design([w['word']],40)[0]@np.asarray(q,dtype=np.int64))
            if w['word']in zero_set or energy>0 or energy!=w['energy']or not any((w['word']^g).bit_count()==3 for g in zeros):
                raise ValueError('R3 rejection failed literal integer replay')
            reports.append(dict(recovery=path.as_posix(),source_sha256=hashlib.sha256(raw).hexdigest(),record_index=index,
                                maxQ=max(map(abs,q)),all_saved_basis_coordinates_exact=True,
                                complete_neighborhood_audit=checked,radius_three_counterexample=w,
                                NOT_a_valid_leaf=True))
            result['seconds']=time.monotonic()-began;atomic_json(output,result)
    result.update(status='integer_neighborhood_points_and_R3_failures_independently_verified',
                  points=len(reports),seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],len(reports),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--recoveries',type=Path,nargs='+',required=True)
    for name in('cached','kernel','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.recoveries,a.cached,a.kernel,a.output)
