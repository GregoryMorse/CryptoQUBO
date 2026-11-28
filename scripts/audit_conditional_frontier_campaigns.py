"""Independent arithmetic/proof replay for conditional frontier rounds505--519."""
from itertools import combinations
from math import comb
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.search_phase_threshold_benders import phase_cnf,replay_threshold_obstruction,replay_quadratic_obstruction
from scripts.polish_streaming_fixed_leaf import atomic_json

D=ROOT/'research_results/compact_campaign_20261001'


def producer(number,suffix=''):
    p=json.loads((D/f'round{number}{suffix}/campaign_summary.json').read_text())
    if p['status']!='complete' or p['unstarted_jobs'] or any(j['returncode'] for j in p['jobs']):
        raise ValueError('terminal successful producer required')
    return p


def normalized(value):return json.loads(json.dumps(value))


def replay_compiled(cell,stored):
    actual=compile_record(cell)
    for key in ('existing_variables','left_basis','right_basis','coefficients','auxiliary_bits'):
        if normalized(actual['disjoint_leaf'][key])!=stored['disjoint_leaf'][key]:
            raise ValueError('independent conditional counted formula differs')
    if actual['disjoint_leaf']['verification']['all_zero_words']!=stored['disjoint_leaf']['verification']['all_zero_words']:
        raise ValueError('all redundant zero-code composition differs')
    return dict(variables=actual['disjoint_leaf']['existing_variables'],maxQ=actual['disjoint_leaf']['max_abs_coefficient'],
        all_unit_pairs=actual['all_high_orbit_unit_pairs'],all_local_zero_codes=actual['all_local_zero_codes_composed'],
        exact_off_parent_gap=actual['off_parent_domain_integer_gap_at_least'])


def run(output):
    snapshot=json.loads((D/'round505_current_parent.json').read_text());source=snapshot['source']
    base=audited_active_core(source);g=promoted_geometry(base)
    X=np.asarray([[w>>i&1 for i in range(len(g['columns']))] for w in g['words']],dtype=np.int8)
    carry=np.asarray([g['carry']>>j&1 for j in range(len(X))],dtype=np.int8)
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)));_,labels,_=phase_cnf(X,carry)
    profile=json.loads((D/'round514/monotonicity8192.json').read_text());producer(514)
    if profile['source']!=source:raise ValueError('scalar certificate source changed')
    certs=[]
    for c in profile['cases']:
        phase=c['promoted_input_phase'];indices=c['old_zero_row_support'];xorword=0;xortarget=0;rows=[]
        if phase not in (0,1) or len(set(indices))!=len(indices):raise ValueError('literal distinct phase contradiction required')
        for i in indices:
            if type(i) is not int or not 0<=i<len(base['selected']):raise ValueError('source row outside exact cube')
            word=base['selected'][i];t=int(g['carry']>>(2*i)&1)
            d=t^int(g['carry']>>(2*i+1)&1)
            if not d^phase:raise ValueError('row not in the required flipping sector')
            xorword^=1|(word<<1);xortarget^=t
            rows.append(dict(old_zero_row=i,old_physical_word=word,carry_at_u0=t,carry_derivative=d))
        if xorword or xortarget!=1:raise ValueError('XOR contradiction does not annihilate all affine phases')
        certs.append(dict(promoted_input_phase=phase,rows=rows,XOR_affine_equations=0,XOR_carry_bits=1))
    if {c['promoted_input_phase'] for c in certs}!={0,1}:raise ValueError('both promoted phases required')
    scans=[]
    expected_pairs=set(combinations((i for i in range(base['width']) if not base['right_weights'][i]),2))
    for rd,low,high in ((507,0,2),(509,3,3)):
        producer(rd);covered=[];checks=0
        expected_phases=sum(comb(len(g['columns']),k) for k in range(low,high+1))
        for shard in range(4):
            d=json.loads((D/f'round{rd}/shard{shard}.json').read_text())
            if d['source']!=source or d['status']!='complete_finite_scalar_phase_grammar':raise ValueError('incomplete phase census')
            pairs=[tuple(p) for p in d['completed_context_pairs']];covered.extend(pairs)
            if d['classifier_checks']!=len(pairs)*expected_phases or d['classifier_unknown'] or d['full_quadratic_LPs']:
                raise ValueError('census does not have the claimed completed all-rejected scope')
            checks+=d['classifier_checks']
        if set(covered)!=expected_pairs or len(set(covered))!=len(covered):raise ValueError('missing/repeated context pair')
        scans.append(dict(round=rd,completed_numeric_classifier_checks=checks,context_pairs=len(covered),
            min_phase_support=low,max_phase_support=high,exact_global_exclusion_NOT_claimed=True))
    cut_replays=[]
    for rd in (511,513):
        producer(rd);d=json.loads((D/f'round{rd}/benders8192.json').read_text())
        if d['source']!=source:raise ValueError('phase master source changed')
        for proof in d['cuts']:
            if proof['kind']=='threshold':replay_threshold_obstruction(A,proof)
            elif proof['kind']=='quadratic':replay_quadratic_obstruction(X,proof)
            else:raise ValueError('unknown exact-cut type')
            clause=[-labels[i] if t else labels[i] for i,t in zip(proof['rows'],proof['labels'])]
            if clause!=proof['learned_clause']:raise ValueError('learned clause is not its proved partial no-good')
        cut_replays.append(dict(round=rd,status=d['status'],exact_cuts_replayed=len(d['cuts']),
            imported_exact_cuts=d.get('imported_exact_cuts',0),infeasibility_NOT_claimed=True))
    pair_positives=[];pair_scopes=[]
    for rd in (516,518):
        producer(rd)
        for path in sorted((D/f'round{rd}').glob('parent*.json')):
            d=json.loads(path.read_text())
            if d['numeric_points']:raise ValueError('unrecovered numeric feasible point needs follow-up')
            if d.get('compiled'):pair_positives.append(dict(round=rd,**replay_compiled(d['cell'],d['compiled'])))
            pair_scopes.append(dict(round=rd,parent=d['parent_modulus'],status=d['status'],
                tested_charts=d['tested_phase_charts'],field_rejections_numeric=d['field_numeric_rejections'],
                quadratic_LPs=d['full_quadratic_LPs'],not_general_two_state_infeasibility=True))
    producer(519);chain=json.loads((D/'round519/chain.json').read_text());previous=chain['root_source']
    for step in chain['steps']:
        for attempt in step.get('attempts',[]):
            if attempt['source']!=previous:raise ValueError('a catalog parent was substituted into retained lineage')
        successes=[a for a in step.get('attempts',[]) if a.get('compiled')]
        if successes:
            chosen=successes[-1];replay_compiled(chosen['cell'],chosen['compiled']);previous=chosen['compiled']['shared_leaf']
    report=dict(format='cryptoqubo.conditional-frontier-independent-replay.v1',
        source_catalog_sha256=snapshot['source_catalog_SHA256'],source_active_integer_cube=base['independent_active_cube_audit'],
        exact_scalar_monotonicity_contradictions=certs,
        fixed_inherited_chart_single_new_half_digit_excluded=True,
        other_radix_or_global_39variable_bound_NOT_claimed=True,scalar_numeric_censuses=scans,
        exact_cut_replays=cut_replays,pair_control_constructions=pair_positives,pair_search_scopes=pair_scopes,
        retained_chain_status=chain['status'],retained_chain_catalog_substitution=False,
        new_catalog_entries=0,new8192leaf=False,uniform_linear_compiler_proved=False,public_catalog_mutated=False)
    atomic_json(output,report)
    print(dict(exact_scalar_four_row_certificates=len(certs),numeric_classifier_checks=sum(s['completed_numeric_classifier_checks'] for s in scans),
        unique_exact_phase_cuts=max(r['exact_cuts_replayed'] for r in cut_replays),pair_positive_controls=len(pair_positives),new_catalog_entries=0),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
