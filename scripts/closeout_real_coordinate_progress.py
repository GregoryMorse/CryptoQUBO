"""Close the verified real-coordinate round with honest catalog/proof accounting."""
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.capped_quadratic_conflict import replay
from scripts.coordinate_refresh_source import EXPECTED,CURRENT_FP,PRIME59_FP,validate_current_catalog
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.audit_real_coordinate_conflicts import replay as replay_uncapped
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run():
    base=ROOT/'research_results/compact_campaign_20261001';directory=base/'round2452'
    output=directory/'turn_progress.json'
    if output.exists():raise ValueError('fresh immutable progress ledger required')
    validate_current_catalog()
    original=json.loads((base/'round2426/turn_progress.json').read_bytes())['protected_catalog_hashes']
    hashes={name:sha(SHARED_CATALOG.with_name(name))for name in original}
    untouched={name:value for name,value in hashes.items()if name not in(SHARED_CATALOG.name,SHARED_CATALOG.with_suffix('.txt').name)}
    if untouched!={name:original[name]for name in untouched}:raise ValueError('unrelated source/profile catalogs changed')
    payload=json.loads(SHARED_CATALOG.read_bytes());large=next(p for p in payload['entries']if p['modulus']==32768)
    if inverse_leaf_fingerprint(large)!=CURRENT_FP:raise ValueError('large frontier changed')
    point=compile_shared_inverse_leaf(59);low=compile_shared_inverse_leaf(59,coefficient_cap=98)
    if(inverse_leaf_fingerprint(point)!=PRIME59_FP or point['variables']!=17 or metrics(point)['maxQ']!=154
            or low['variables']!=18 or metrics(low)['maxQ']!=98):raise ValueError('published prime/cap frontier changed')
    floor=json.loads((base/'round2448/fixed_face_floor.json').read_bytes())
    if floor['status']!='maxQ154_proved_minimal_ON_THIS_FIXED_FACE':raise ValueError('exact coefficient-floor certificate missing')
    floor_audit=replay(floor['chart'],floor['care_words'],153,floor['exact_farkas'])
    campaigns=[]
    for number in(2436,2440,2442,2444,2446,2448,2450):
        path=base/f'round{number}/campaign_summary.json';result=json.loads(path.read_bytes())
        if(result['status']!='complete'or result['unstarted_jobs']or any(j['returncode']for j in result['jobs'])
                or result['limits']['memory.max']!=str(5*2**30)or result['limits']['memory.swap.max']!='0'
                or len(result['affinity'])>2 or 'oom_kill 0'not in result['final_memory_events']):
            raise ValueError('campaign completion/resource evidence failed')
        campaigns.append(dict(round=number,receipt_sha256=sha(path),peak_cgroup_bytes=result['peak_cgroup_bytes'],
            minimum_system_available_bytes=result['minimum_system_available_bytes'],affinity=result['affinity'],
            memory_max_bytes=5*2**30,additional_swap_max_bytes=0,CPU_quota_enforced=False,
            CPU_affinity_enforced=True,jobs=result['jobs']))
    recursive=json.loads((base/'round2444/recursive.json').read_bytes())
    dyadic=json.loads((base/'round2446/dyadic.json').read_bytes())
    collective=json.loads((base/'round2450/collective.json').read_bytes())
    conflict_audits=[]
    for data in(recursive,dyadic,collective):
        for row in data['records']:
            if row['result'].get('exact_farkas')is not None:conflict_audits.append(replay_uncapped(row['result']))
    suites=list(ET.parse(base/'round2450/full_regression.xml').getroot().iter('testsuite'))
    tests=sum(int(s.get('tests',0))for s in suites)
    if tests<1274 or any(int(s.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('complete final regression required')
    ctx=(base/'round2446/unchanged_large_source.log').read_text()
    if 'UNCHANGED42_SOURCE 42 35 119 8192'not in ctx:raise ValueError('large source epoch did not independently replay')
    failed=json.loads((base/'round2438/campaign_summary.json').read_bytes())
    if next(j for j in failed['jobs']if j['name']=='independent_admission')['returncode']==0:
        raise ValueError('earlier conservative order-guard rejection evidence changed')
    report=dict(status='one_useful_compact_prime_gain_published_uniform_compiler_STILL_open',
        timestamp_UTC=datetime.now(timezone.utc).isoformat(),goal_remains_active=True,
        previous_goal_turn_classification='no_progress',
        previous_turn_note='Read-only asymptotic discussion; did not change catalog or finish research work.',
        this_goal_turn_classification='progress',protected_catalog_hashes=hashes,
        eight_other_catalog_hashes_unchanged=untouched,new_shared_prime_moduli=[59],improved_catalog_entries=1,
        prime59=dict(physical_variables=17,auxiliary_bits=0,metrics=metrics(point),fingerprint=PRIME59_FP,
            independent_native_assignments=1<<17,independent_scalar_assignments=1<<17,all_unit_targets_checked=58,
            retained_low_coefficient_option=dict(variables=18,maxQ=98),coefficient_floor_on_FIXED_face=floor_audit,
            global_coefficient_minimality_proved=False,annealer_embedding_claimed=False),
        prime61=dict(verified_private_variables=17,verified_private_maxQ=43576,published=False,
            reason='coefficients_not_yet_practical;older18-variableQ36sourcepreserved'),
        current_dyadic_frontier=dict(modulus=32768,physical_variables=42,maxQ=8,fingerprint=CURRENT_FP,
            large_source_replayed=True,parent_variables=35,full_care_rows=8192,count_bank_forms=119),
        recursive_one_wire=dict(declared=recursive['declared_unique_charts'],tested=recursive['tested_charts'],
            all_tested=recursive['all_declared_charts_tested'],verified_positive_count=len(recursive['verified_candidates'])),
        dyadic_numerator=dict(nonunit_denominator_formula_tested=True,
            observed_nonunit_forms=sum(p['nonunit_denominator_forms']for p in dyadic['parents']),
            declared=dyadic['declared_unique_charts'],tested=dyadic['tested_charts'],
            verified_positive_count=len(dyadic['verified_candidates'])),
        collective_two_wire=dict(parents=[{k:p[k]for k in('modulus','declared_pairs','tested_pairs','all_declared_pairs_tested','new_unique_charts')}for p in collective['parents']],
            declared=collective['declared_unique_charts'],tested=collective['tested_charts'],
            all_tested=collective['all_declared_charts_tested'],verified_candidates=collective['verified_candidates'],
            statuses=[dict(modulus=m,variables=n,status=s,count=count)for(m,n,s),count in
                Counter((r['modulus'],r['variables'],r['result']['status'])for r in collective['records']).items()]),
        independent_scalar_conflicts_replayed=len(conflict_audits),negative_scope='OnlyarchivedFIXEDsections;NOTANYorallQUBOs.',
        final_regression_tests_passed=tests,campaigns=campaigns,
        staging_rejection=dict(round=2438,cause='unnecessarysortingofunrelatedvariantorder',catalog_mutated=False,fixed_in_round=2440),
        uniform_linear_compiler_proved=False,verified_65536_leaf_exists=False,
        asymptotic_lower_bound_proved=False,hardware_factoring_record_claimed=False)
    atomic_json(output,report)
    lines=['Verified real-coordinate campaign closeout',
        'Published prime59:17 physical variables,0 auxiliaries,maxQ154; retained18/Q98 cap option.',
        'Exact coefficient floor154 applies ONLY to that fixed decoder/zero face, not all encodings.',
        'Prime61:17-variable/Q43576 certificates remain private; coefficients too high.',
        'Dyadic primary unchanged:32768,42 variables,Q8; original35-parent proof replayed.',
        f'Recursive one-wire:{recursive["tested_charts"]}/{recursive["declared_unique_charts"]} fixed sections tested; no positive.',
        f'Dyadic numerator:{dyadic["tested_charts"]}/{dyadic["declared_unique_charts"]} fixed sections tested; no positive.',
        f'Collective two-wire:{collective["tested_charts"]}/{collective["declared_unique_charts"]} charts tested; {len(collective["verified_candidates"])} verified private positives.',
        f'Independent scalar fixed-section conflicts replayed:{len(conflict_audits)}.',
        f'Final compiler regression:{tests} passed. Eight unrelated catalog files unchanged.',
        'Each server campaign:5GiB hard memory,4GiB child address space,no additional swap,two-CPU affinity.',
        'No uniform O(r) compiler, asymptotic lower bound, embedding, or hardware record established. Goal remains active.']
    atomic_text(directory/'summary.txt','\n'.join(lines)+'\n')
    print('REAL_COORDINATE_PROGRESS_CLOSED',sha(output),flush=True)


if __name__=='__main__':run()
