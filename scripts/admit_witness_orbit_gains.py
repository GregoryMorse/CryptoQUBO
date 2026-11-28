"""Stage/publish independently verified alternate-witness inverse leaves.

The arithmetic coordinate ancestry is replayed, but its old zero section is
NOT imposed on a newly solved separator. The CURRENT designated section,
entire native cube, unit coverage and low-Q fallback are audited explicitly.
"""
from pathlib import Path
import argparse
import copy
import json
import math
import shutil
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.coordinate_refresh_source import EXPECTED,CURRENT_FP,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit,frontier,PROTECTED,replay_projection
from scripts.preserve_real_coordinate_lowQ_option import disjoint_point
from scripts.audit_partial_alias_candidate import scalar_energy
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,quotient_candidate,
    inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf)


def require_current_zero_section(point):
    care=point['separator_required_zero_words_before_final_complement'];m=point['modulus'];n=point['variables']
    if not care or len(care)!=len(set(care))or any(type(w)is not int or not 0<=w<1<<n for w in care):
        raise ValueError('literal current zero section required')
    pairs=set()
    for word in care:
        if scalar_energy(point['coefficients'],n,word):raise ValueError('current designated witness has nonzero energy')
        a,b=[(point[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(point[s+'_weights'])))%m for s in('left','right')]
        if a*b%m!=1:raise ValueError('current zero witness has incorrect arithmetic')
        pairs.add((a,b))
    if pairs!={(a,pow(a,-1,m))for a in range(m)if math.gcd(a,m)==1}:
        raise ValueError('current zero section lost at least one unit pair')
    return dict(current_zero_words=len(care),unit_pairs=len(pairs),ancestral_zero_section_required=False)


def successful(directory,minimum_tests):
    result=json.loads((directory/'campaign_summary.json').read_bytes())
    suites=list(ET.parse(directory/'full_regression.xml').getroot().iter('testsuite'))
    if(result['status']!='complete'or result['unstarted_jobs']or any(j['returncode']for j in result['jobs'])
            or result['limits']['memory.max']!=str(5*2**30)or result['limits']['memory.swap.max']!='0'
            or len(result['affinity'])>2 or sum(int(s.get('tests',0))for s in suites)<minimum_tests
            or any(int(s.get(k,0))for s in suites for k in('failures','errors','skipped'))):
        raise ValueError('terminal successful bounded source campaign required')


def stage(source,output,reviewed):
    validate_current_catalog()
    if output.exists()or not reviewed or not set(reviewed)<={59,61}:raise ValueError('fresh explicitly reviewed small prime set required')
    successful(source.parent,1288)
    successful(ROOT/'research_results/compact_campaign_20261001/round2460',1285)
    started=time.monotonic();saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['status']!='verified_orbit_frontier_NEEDS_independent_admission':
        raise ValueError('terminal source-bound alternate-witness integer candidates required')
    proposals_path=ROOT/'research_results/compact_campaign_20261001/round2428/real_Boolean.json'
    proposals=json.loads(proposals_path.read_bytes())
    if proposals['legacy_source_sha256']!=sha(DEFAULT_MODULAR_CACHE):raise ValueError('legacy coordinate ancestors changed')
    payload=json.loads(SHARED_CATALOG.read_bytes());prior=copy.deepcopy(payload);cache=load_modular_cache()
    selected={p['modulus']:p for p in payload['entries']};variants=copy.deepcopy(payload.get('coefficient_frontier_variants',[]))
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in PROTECTED}
    report=dict(status='witness_orbit_independent_admission_running',source_catalog_sha256=EXPECTED,
        source_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source),records=[])
    for m,(variables,maxQ)in reviewed.items():
        row=saved['best_private_by_modulus'][str(m)];path=ROOT/row['path'];point=json.loads(path.read_bytes())
        if(inverse_leaf_fingerprint(point)!=row['fingerprint']or(point['variables'],metrics(point)['maxQ'])!=(variables,maxQ)
                or point['modulus']!=m or point['auxiliary_bits']):raise ValueError('explicit reviewed material changed')
        baseline=quotient_candidate(m,cache[m,1,False]);baseline['verification'],baseline['independent_scalar_audit']=audit(baseline)
        ancestry=replay_projection(point,baseline,proposals)
        section=require_current_zero_section(point)
        point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
        legacy=disjoint_point(m,cache[m,1,False]);legacy['verification'],legacy['independent_scalar_audit']=audit(legacy);legacy['metrics']=metrics(legacy)
        old=selected.get(m,legacy)
        if not shared_leaf_rank(point)<shared_leaf_rank(old):raise ValueError('no strict variable/coefficient/NNZ/L1 gain')
        for kind in('energy','decoder'):
            bad=copy.deepcopy(point)
            if kind=='energy':bad['coefficients'][-1]+=1
            else:bad['right_offset']=(bad['right_offset']+1)%m
            try:verify_shared_leaf(bad)
            except ValueError:pass
            else:raise ValueError('material mutation control was not rejected')
        point.update(source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
            independent_admission_receipt=output.relative_to(ROOT).as_posix(),
            ancestral_zero_chart_NOT_required=True,current_zero_section_independently_replayed=True,
            source_polynomial_restriction_claimed=False,global_coefficient_minimality_proved=False,
            global_minimality_proved=False,uniform_linear_recurrence_proved=False)
        options=frontier([point,old,legacy,*[p for p in variants if p['modulus']==m]])
        selected[m]=point;variants=[p for p in variants if p['modulus']!=m]
        for option in options:
            if inverse_leaf_fingerprint(option)==inverse_leaf_fingerprint(point):continue
            option=copy.deepcopy(option);option.update(coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True);variants.append(option)
        report['records'].append(dict(modulus=m,old_fingerprint=inverse_leaf_fingerprint(old),candidate_fingerprint=inverse_leaf_fingerprint(point),
            old_variables=old['variables'],new_variables=variables,old_metrics=metrics(old),new_metrics=metrics(point),
            complete_native_assignments=1<<variables,complete_scalar_assignments=point['independent_scalar_audit']['assignments'],
            mutation_controls_passed=2,arithmetic_coordinate_ancestry=ancestry,current_zero_section=section,
            retained_cap_frontier=[dict(fingerprint=inverse_leaf_fingerprint(p),variables=p['variables'],maxQ=metrics(p)['maxQ'])for p in options]))
    payload['entries']=[selected[m]for m in sorted(selected)];payload['coefficient_frontier_variants']=variants
    payload.setdefault('subsequent_verified_promotions',[]).append(dict(
        construction='integer_verified_alternate_complement_witness_section_and_post_feasibility_polish',
        receipt=output.relative_to(ROOT).as_posix(),moduli=sorted(reviewed),uniform_linear_recurrence_proved=False))
    unchanged=lambda data:[p for p in data['entries']if p['modulus']not in reviewed]
    other_variants=lambda data:[p for p in data.get('coefficient_frontier_variants',[])if p['modulus']not in reviewed]
    if(unchanged(payload)!=unchanged(prior)or other_variants(payload)!=other_variants(prior)
            or payload.get('binary_controller_variants')!=prior.get('binary_controller_variants')
            or inverse_leaf_fingerprint(selected[32768])!=CURRENT_FP):raise ValueError('unrelated material changed')
    staged=output.parent/'staged'/SHARED_CATALOG.name;staged.parent.mkdir(parents=True,exist_ok=False)
    atomic_json(staged,payload);atomic_text(staged.with_suffix('.txt'),shared_summary(payload))
    for row in report['records']:
        m=row['modulus'];point=compile_shared_inverse_leaf(m,path=staged)
        if inverse_leaf_fingerprint(point)!=row['candidate_fingerprint']:raise ValueError('default API did not select new gain')
        for cap_point in row['retained_cap_frontier']:
            capped=compile_shared_inverse_leaf(m,path=staged,coefficient_cap=cap_point['maxQ'])
            if inverse_leaf_fingerprint(capped)!=cap_point['fingerprint']:raise ValueError('retained low-Q API option was lost')
        for target in range(1,m):
            scaled=compile_shared_inverse_leaf(m,target,path=staged);pairs=set()
            for word in scaled['verification']['all_zero_words']:
                a,b=[(scaled[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(scaled[s+'_weights'])))%m for s in('left','right')]
                if a*b%m!=target:raise ValueError('unit-target transport has an invalid zero')
                pairs.add((a,b))
            if pairs!={(a,target*pow(a,-1,m)%m)for a in range(1,m)}:raise ValueError('unit-target coverage incomplete')
        row['unit_targets_checked']=m-1
    for suffix in('.json','.txt'):shutil.copy2(SHARED_CATALOG.with_suffix(suffix),output.parent/('catalog_before'+suffix))
    if protected!={name:sha(SHARED_CATALOG.with_name(name))for name in PROTECTED}:raise ValueError('protected catalog changed')
    report.update(status='independently_verified_witness_orbit_gains_staged',staged_catalog=staged.relative_to(ROOT).as_posix(),
        staged_JSON_sha256=sha(staged),staged_TXT_sha256=sha(staged.with_suffix('.txt')),unchanged_frontier_fingerprint=CURRENT_FP,
        eight_other_catalog_hashes_unchanged=protected,seconds=time.monotonic()-started)
    atomic_json(output,report);print('WITNESS_ORBIT_GAINS_ADMITTED',[(r['modulus'],r['new_variables'],r['new_metrics']['maxQ'])for r in report['records']],flush=True)


def publish(receipt):
    r=json.loads(receipt.read_bytes());staged=ROOT/r['staged_catalog']
    if(r['status']!='independently_verified_witness_orbit_gains_staged'or sha(SHARED_CATALOG)!=r['source_catalog_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt'))!=r['source_TXT_sha256']
            or sha(staged)!=r['staged_JSON_sha256']or sha(staged.with_suffix('.txt'))!=r['staged_TXT_sha256']):
        raise ValueError('reviewed source epoch or independently staged material changed')
    protected=r['eight_other_catalog_hashes_unchanged']
    if protected!={name:sha(SHARED_CATALOG.with_name(name))for name in protected}:raise ValueError('protected material changed')
    payload=json.loads(staged.read_bytes())
    for row in r['records']:
        point=next(p for p in payload['entries']if p['modulus']==row['modulus'])
        if inverse_leaf_fingerprint(point)!=row['candidate_fingerprint']:raise ValueError('candidate identity changed')
        require_current_zero_section(point);audit(point)
    for suffix in('.json','.txt'):
        target=SHARED_CATALOG.with_suffix(suffix);temporary=target.with_suffix(suffix+'.witness-orbit.tmp')
        shutil.copyfile(staged.with_suffix(suffix),temporary);temporary.replace(target)
    if protected!={name:sha(SHARED_CATALOG.with_name(name))for name in protected}:raise ValueError('protected material changed during publication')
    atomic_json(receipt.parent/'publication.json',dict(status='independently_verified_witness_orbit_gains_published',
        JSON_sha256=sha(SHARED_CATALOG),TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),old_JSON_sha256=r['source_catalog_sha256'],
        records=r['records'],unchanged_frontier_fingerprint=CURRENT_FP,eight_other_catalog_hashes_unchanged=protected,
        admission_receipt_sha256=sha(receipt)))
    print('PUBLISHED_WITNESS_ORBIT_GAINS',sha(SHARED_CATALOG),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path);p.add_argument('--output',type=Path)
    p.add_argument('--reviewed',nargs='+');p.add_argument('--publish-receipt',type=Path);a=p.parse_args()
    if a.publish_receipt:
        if a.source or a.output or a.reviewed:p.error('publication requires only an admitted receipt')
        publish(a.publish_receipt.resolve())
    else:
        if not a.source or not a.output or not a.reviewed:p.error('staging requires source, output and reviewed triples')
        triples=[tuple(map(int,t.split(':')))for t in a.reviewed]
        if any(len(t)!=3 or min(t)<1 for t in triples)or len({t[0]for t in triples})!=len(triples):p.error('unique positive modulus:variables:maxQ triples required')
        stage(a.source.resolve(),a.output.resolve(),{m:(v,q)for m,v,q in triples})
