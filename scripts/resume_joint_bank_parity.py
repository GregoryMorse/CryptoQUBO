"""Use the parity bottleneck measurement to focus a second finite bank."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.joint_decoder_witness_bank import parity_support,search_bank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank


def run(source,output,seconds):
    if output.exists():raise ValueError('fresh focused parity result required')
    validate_current_catalog();base=json.loads(source.read_bytes())
    if base['status']!='open_finite_bank_NO_CLAIM' or base['source_catalog_sha256']!=EXPECTED:
        raise ValueError('complete current-epoch open bank required')
    m,n=base['modulus'],base['variables'];scores=Counter(i for cut in base['cuts'] for i in cut['excluded_decoders'])
    variants=[i for i in range(len(base['decoders'])) if i not in base['closed_decoders']]
    ordered=sorted(variants,key=lambda i:(scores[i],i))
    pick=sorted(set(ordered[:8]+ordered[-8:]))
    decoders=[base['decoders'][i] for i in pick];parities=set();dual=[]
    for cut in base['cuts']:
        N,P=tuple(cut['negative']),tuple(cut['positive'])
        compact=None
        if len(N)==len(P)==4:
            try:compact=parity_support(n,N)
            except ValueError:pass
        if compact==(N,P):parities.add(N)
        elif 'integer_moments' in cut:dual.append(cut['integer_moments'])
        else:raise ValueError('unreplayable prior transport cut')
    report=dict(source_catalog_sha256=EXPECTED,modulus=m,variables=n,decoders=decoders,
                basis_recipes=[base['basis_recipes'][i] for i in pick],selected_old_rows=pick,status='running')
    atomic_json(output,report);print('BATCHED_PARITY_BANK',m,len(decoders),len(parities),len(dual),flush=True)
    r=search_bank(decoders,seconds=seconds,per_chart=.85,max_charts=25000,parity_seeds=sorted(parities),prior_duals=dual,
                 parity_pass_limit=72,native_seed_limit=1000,max_total_cuts=120000)
    report.update(r)
    if r['status']=='integer_verified_separator':
        candidate=dict(decoders[r['geometry']],coefficients=list(r['coefficients']),
                       construction_type='batched_parity_joint_basis_witness_bank')
        candidate['verification'],candidate['independent_scalar_audit']=audit(candidate)
        if shared_leaf_rank(candidate)<shared_leaf_rank(compile_shared_inverse_leaf(m)):
            out=output.parent/f'verified_parity_bank_m{m}.json';atomic_json(out,candidate)
            report['verified_candidate']=dict(path=out.name,metrics=metrics(candidate))
    validate_current_catalog();atomic_json(output,report)
    print('BATCHED_PARITY_RESULT',m,r['status'],len(r['chart_trials']),len(r['cuts']),r['stats'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=80)
    a=p.parse_args();run(a.source,a.output,a.seconds)
