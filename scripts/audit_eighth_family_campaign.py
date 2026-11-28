"""Independent replay of Z/8 chart, ANY-fiber, and descent experiments.

Checks successful terminal producers separately from mathematical evidence.
Never promotes a numerical plateau or a fixed-chart negative to radix UNSAT.
All counts below retain affine ports and restore the three high orbit bits.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.audit_quarter_family_campaign import check_producer
from scripts.eighth_anchor_charts import anchored_case
from scripts.eighth_redundant_carry_charts import redundant_carry_case
from scripts.eighth_state_geometry import eighth_code_fibers
from scripts.search_counted_half_state_merges import contracted_case,complete_arithmetic_fibers,replay_farkas,restore_shared
from scripts.search_quarter_fiber_cube_benders import verify_record
from scripts.search_fiber_coverage_descent import audit_integer_core
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def normalized(value):return json.loads(json.dumps(value,sort_keys=True))


def replay_structured_record(base,row,kind):
    if kind=='anchor':case=anchored_case(base,tuple(row['anchors']))
    elif kind=='carry':case=redundant_carry_case(base,row['context_axis'],tuple(row['odd_weights']))
    else:raise ValueError('unknown finite structured teacher grammar')
    if tuple(row['selected_words'])!=tuple(case['selected']):raise ValueError('reported required chart changed')
    if normalized(row['chart_folding'])!=normalized(case['state_chart_folding']):
        raise ValueError('reported chart restriction differs from exact reconstruction')
    trial=row['trial'];target=8+sum(bool(w) for w in case['left_weights'])+sum(bool(w) for w in case['right_weights'])
    if target!=trial['target_disjoint_variables']:raise ValueError('counted ports were omitted or changed')
    if tuple(trial['required_zero_words'])!=tuple(case['selected']):raise ValueError('coefficient teacher changed')
    proof=trial.get('exact_proof');negative=trial['status']=='exact_fixed_teacher_infeasible'
    if negative and proof is None:raise ValueError('negative without exact integer certificate')
    if proof:replay_farkas(case,proof)
    positive=trial.get('verified_shared_leaf')
    if positive:
        # A shared leaf has three appended, energy-free orbit coordinates.
        # Read its core by the exact coefficient restriction, not slicing
        # quadratic blocks (their order changes with width).
        from sat_qubo.shared_inverse_leaf import restrict_coefficients
        high=positive['variables']-case['width']
        if high!=3:raise ValueError('expected three explicitly restored orbit coordinates')
        aliases=tuple((i,0,1) for i in range(case['width']))+((None,0,0),)*3
        core=restrict_coefficients(tuple(positive['coefficients']),aliases,case['width'])
        reconstructed=restore_shared(case,core)
        for key in ('variables','left_weights','right_weights','left_offset','right_offset','coefficients'):
            if normalized(reconstructed[key])!=normalized(positive[key]):
                raise ValueError('reported shared positive is not this counted chart')
        verify_shared_leaf(positive)
    return dict(exact_fixed_teacher_negative=negative,exact_proof_replayed=bool(proof),
                integer_shared_positive_verified=bool(positive),target_disjoint_variables=target,
                other_representatives_or_radices_excluded=False)


def audit_structured(path,kind):
    data=json.loads(path.read_text());base=contracted_case(source=data['source'])
    expected=set()
    if kind=='anchor':
        from itertools import combinations
        from scripts.eighth_state_geometry import EIGHTH_AXES
        proposals=[p for size in (1,2) for p in combinations(EIGHTH_AXES,size)][data['shard']::2]
        expected={tuple(v) for v in proposals}
    else:
        from itertools import product
        proposals=[(w,c) for w in product((1,3),repeat=2) for c in range(20)][data['shard']::2]
        expected={(tuple(w),c) for w,c in proposals}
    seen=set();audits=[]
    for row in data['records']:
        key=tuple(row['anchors']) if kind=='anchor' else (tuple(row['odd_weights']),row['context_axis'])
        if key not in expected or key in seen:raise ValueError('duplicate or out-of-grammar chart')
        seen.add(key);audits.append(replay_structured_record(base,row,kind))
    return dict(charts=len(audits),expected_charts=len(expected),finite_proposal_list_complete=seen==expected,
                exact_fixed_teacher_negatives=sum(a['exact_fixed_teacher_negative'] for a in audits),
                exact_proofs_replayed=sum(a['exact_proof_replayed'] for a in audits),
                integer_shared_positives=sum(a['integer_shared_positive_verified'] for a in audits),
                all_radix_UNSAT_claimed=False)


def audit_descent(path):
    data=json.loads(path.read_text());base=contracted_case(source=data['source'])
    case,_=eighth_code_fibers(base,tuple(data['digits']),affine_phase=data['phase'])
    groups=complete_arithmetic_fibers(case);positive=data.get('verified_integer_core')
    if data.get('global_UNSAT_claimed'):raise ValueError('descent is not an infeasibility decision procedure')
    if data['width']!=case['width'] or data['arithmetic_fibers']!=len(groups):
        raise ValueError('descent decoder or fiber accounting changed')
    if data.get('global_rows_complete') and data['global_rows']!=1 << case['width']:
        raise ValueError('complete global LP row count is inconsistent')
    if positive:
        replay=audit_integer_core(case,groups,tuple(positive['coefficients']))
        if replay is None or tuple(replay['selected_words'])!=tuple(positive['selected_words']):
            raise ValueError('integer core positive did not independently replay')
    shared=data.get('verified_shared_leaf')
    if shared:
        if not positive:raise ValueError('shared positive without audited integer core')
        reconstructed=restore_shared(case,tuple(positive['coefficients']))
        for key in ('variables','left_weights','right_weights','left_offset','right_offset','coefficients'):
            if normalized(reconstructed[key])!=normalized(shared[key]):
                raise ValueError('shared leaf differs from restored audited integer core')
        verify_shared_leaf(shared)
    if data['status']=='verified_integer_core' and not positive:
        raise ValueError('positive status without certificate')
    return dict(iterations=len(data['iterations']),best_numeric_coverage_energy=data['best_coverage_energy'],
                integer_core_positive_verified=bool(positive),integer_shared_positives=int(bool(shared)),
                anchor_policy=data.get('anchor_policy','none'),
                numerical_plateau_NOT_infeasibility=True,complete_global_constraint_rows=data['global_rows'])


def run(root,output):
    records=[]
    for path in sorted((root/'round447').glob('*.json')):
        data=json.loads(path.read_text())
        if data.get('format')!='cryptoqubo.eighth-fiber-exact-cube-benders.v1':continue
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=check_producer(root,447,path),
                            audit=verify_record(data)))
    for number,kind,pattern in ((448,'anchor','anchors*.json'),(450,'carry','carry*.json')):
        for path in sorted((root/f'round{number}').glob(pattern)):
            records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=check_producer(root,number,path),
                                audit=audit_structured(path,kind)))
    for number in (452,454):
        for path in sorted((root/f'round{number}').glob('descent*.json')):
            records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=check_producer(root,number,path),
                                audit=audit_descent(path)))
    hashes={}
    for name in ('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json'):
        path=ROOT/'sat_qubo/data'/name
        if path.exists():hashes[name]=hashlib.sha256(path.read_bytes()).hexdigest()
    result=dict(format='cryptoqubo.eighth-family-independent-replay.v1',records=records,
                exact_cuts_replayed=sum(r['audit'].get('exact_cuts_replayed',0) for r in records),
                exact_fixed_teacher_negatives=sum(r['audit'].get('exact_fixed_teacher_negatives',0) for r in records),
                integer_shared_positives=sum(r['audit'].get('integer_shared_positives',r['audit'].get('integer_positive_verified',0)) for r in records),
                catalog_sha256=hashes,
                catalog_snapshot_scope='Read-only execution workspace,not authoritative local catalog synchronization or promotion',
                public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    print({k:result[k] for k in ('exact_cuts_replayed','exact_fixed_teacher_negatives','integer_shared_positives')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.root.resolve(),a.output)
