"""Jointly choose a shifted basis and its selected zero words at 59/61."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.joint_decoder_witness_bank import one_port_routes,search_bank,shifted_decoder
from compiler.quotient_pin_sections import feasibility_key
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json

FIELDS=('modulus','variables','target','left_weights','right_weights','left_offset','right_offset','auxiliary_bits')


def diverse_routes(routes,old,m):
    def dist(r):return sum(min((a-b)%m,(b-a)%m) for a,b in zip(r['weight'],old))
    rankings=[sorted(routes,key=key) for key in (
        lambda r:(dist(r),r['branch_offset']),
        lambda r:(-r['min_words_per_unit'],-r['valid_words'],dist(r),r['branch_offset']),
        lambda r:(-r['singleton_units'],r['valid_words'],dist(r),r['branch_offset']),
        lambda r:(-dist(r),r['valid_words'],r['branch_offset']),
    )]
    seen=set()
    for choices in zip(*rankings):
        for r in choices:
            if r['weight'] not in seen:seen.add(r['weight']);yield r


def build_bank(prior,m,cap):
    records=[r for r in prior['records'] if r['modulus']==m and r['variables']==15]
    if not records:raise ValueError('missing reviewed 15-variable arithmetic parents')
    decoders=[];recipes=[];seen=set();stats=Counter()

    def admit(d,recipe):
        key=feasibility_key(d)
        if key in seen or d.get('auxiliary_bits'):return False
        seen.add(key);decoders.append(d);recipes.append(recipe);return True

    for j,r in enumerate(records):admit({k:r[k] for k in FIELDS},dict(parent_record=j,inherited=True))
    # Split candidates evenly over distinct inherited cube profiles. Each
    # scan is exhaustive in the moving two-dimensional shift; the bank is
    # an explicitly bounded sample, not an exhaustive separator search.
    profiles=[0,len(records)//3,2*len(records)//3,len(records)-1]
    for j in sorted(set(profiles)):
        d={k:records[j][k] for k in FIELDS};n=d['variables']
        for axis in (n-1,n-2):
            if len(decoders)>=cap:break
            for section in (0,1):
                routes,missing=one_port_routes(d,axis,section);stats['scanned_sections']+=1
                stats['covering_arithmetic_bases']+=len(routes)
                weight=(d['left_weights'][axis],d['right_weights'][axis]);added=0
                for r in diverse_routes(routes,weight,m):
                    child=shifted_decoder(d,axis,r)
                    if not admit(child,dict(parent_record=j,axis=axis,changed_branch=section,
                                            fixed_branch_missing_units=missing,shift=r)):continue
                    added+=1
                    if added>=3 or len(decoders)>=cap:break
                if len(decoders)>=cap:break
    stats['distinct_inherited']=sum(bool(r.get('inherited')) for r in recipes)
    stats['distinct_shifted']=len(recipes)-stats['distinct_inherited']
    return decoders,recipes,stats,records


def run(source,output,m,seconds,cap):
    if output.exists() or not 15<=cap<=80 or m not in (59,61):raise ValueError('fresh bounded 59/61 bank required')
    validate_current_catalog()
    with gzip.open(source,'rt',encoding='utf-8') as f:prior=json.load(f)
    if prior['source_catalog_sha256']!=EXPECTED or prior['status']!='completed_bounded_run':
        raise ValueError('terminal same-epoch recode report required')
    decoders,recipes,stats,records=build_bank(prior,m,cap)
    parity=sorted({tuple(w) for r in records for w in r['seed_parity_clauses']})
    dual=[q for r in records for q in r['exact_conflicts']]
    report=dict(source_catalog_sha256=EXPECTED,source_checkpoint_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                modulus=m,variables=15,arithmetic_basis_counts=dict(stats),decoders=decoders,basis_recipes=recipes,
                parity_identities_offered=len(parity),duals_offered=len(dual),status='running')
    atomic_json(output,report);print('ONE_PORT_BANK',m,len(decoders),dict(stats),len(parity),len(dual),flush=True)
    result=search_bank(decoders,seconds=seconds,per_chart=.9,max_charts=1500,parity_seeds=parity,prior_duals=dual)
    report.update(result)
    if result['status']=='integer_verified_separator':
        candidate=dict(decoders[result['geometry']],coefficients=list(result['coefficients']),
                       construction_type='joint_one_port_basis_and_witness_bank',
                       joint_one_port_basis=recipes[result['geometry']])
        candidate['verification'],candidate['independent_scalar_audit']=audit(candidate)
        if shared_leaf_rank(candidate)<shared_leaf_rank(compile_shared_inverse_leaf(m)):
            out=output.parent/f'verified_joint_bank_m{m}.json';atomic_json(out,candidate)
            report['verified_candidate']=dict(path=out.name,metrics=metrics(candidate))
    validate_current_catalog();atomic_json(output,report)
    print('ONE_PORT_BANK_RESULT',m,result['status'],len(result['chart_trials']),len(result['cuts']),result['stats'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path);p.add_argument('--modulus',required=True,type=int)
    p.add_argument('--seconds',default=70,type=float);p.add_argument('--cap',default=56,type=int)
    a=p.parse_args();run(a.source,a.output,a.modulus,a.seconds,a.cap)
