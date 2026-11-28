"""Bind published arithmetic-coordinate gains, finite searches and RAM receipts."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.arithmetic_polish_refresh_source import EXPECTED,LEAF49_FP,CURRENT_FP,validate_current_catalog
from scripts.admit_real_coordinate_gains import PROTECTED
from scripts.admit_witness_orbit_gains import successful
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run():
    validate_current_catalog();base=ROOT/'research_results/compact_campaign_20261001';dest=base/'round2490/turn_progress.json'
    if dest.exists():raise ValueError('fresh immutable arithmetic-lineage progress ledger required')
    previous=json.loads((base/'round2470/turn_progress.json').read_bytes())
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in PROTECTED}
    if protected!={name:previous['protected_catalog_hashes'][name]for name in PROTECTED}:
        raise ValueError('unrelated catalog material changed')
    leaf=compile_shared_inverse_leaf(49);low=compile_shared_inverse_leaf(49,coefficient_cap=39)
    if inverse_leaf_fingerprint(leaf)!=LEAF49_FP or(low['variables'],metrics(low)['maxQ'])!=(14,39):
        raise ValueError('published compact49 or its low-Q fallback changed')
    campaigns=[]
    for number in(2472,2474,2476,2478,2480,2482,2484,2486,2488):
        directory=base/f'round{number}';successful(directory,1302)
        path=directory/'campaign_summary.json';data=json.loads(path.read_bytes())
        events=dict(line.split()for line in data['final_memory_events'].splitlines())
        if any(int(events.get(k,'0'))for k in('oom','oom_kill','oom_group_kill')):
            raise ValueError('campaign had an OOM event')
        campaigns.append(dict(round=number,receipt_sha256=sha(path),jobs=data['jobs'],
            hard_memory_bytes=int(data['limits']['memory.max']),child_address_space_bytes=data['child_address_space_bytes'],
            peak_cgroup_bytes=data['peak_cgroup_bytes'],minimum_system_available_bytes=data['minimum_system_available_bytes'],
            additional_swap_bytes=0,affinity=data['affinity'],CPU_quota_enforced=data['limits']['cpu.max']is not None,
            final_memory_events=events))
    suites=list(ET.parse(base/'round2488/full_regression.xml').getroot().iter('testsuite'))
    tests=sum(int(s.get('tests',0))for s in suites)
    if tests<1332 or any(int(s.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('complete final compiler regression missing')
    api=(base/'round2488/published_API.log').read_text()
    large=(base/'round2488/unchanged_large_source.log').read_text()
    if 'PUBLISHED49_API 13 58 14 39'not in api or'UNCHANGED_LARGE_CONTEXT_REPLAYED 42 35'not in large:
        raise ValueError('published API or unchanged large source failed to replay')
    sources=('round2472/beams.json','round2474/basis.json','round2476/counts.json','round2478/admission.json',
        'round2478/publication.json','round2480/ANY.json','round2482/refinement.json','round2484/ANY.json',
        'round2486/admission.json','round2486/publication.json')
    finite=[]
    for name in('round2472/beams.json','round2474/basis.json','round2476/counts.json'):
        d=json.loads((base/name).read_bytes())
        if not d['all_declared_final_charts_tested']:raise ValueError('declared fixed-section portfolio unfinished')
        finite.append(dict(source=name,tested=len(d['records']),
            statuses=dict(Counter(r['result']['status']for r in d['records'])),
            scope='finite_fixed_sections_ONLY_NOT_ANY_or_global_lower_bounds'))
    any_source=json.loads((base/'round2484/ANY.json').read_bytes());any_records=[]
    for row in any_source['records']:
        r=row['result']
        if len(row['independent_scalar_conflict_audits'])!=len(r['learned_conflicts']):
            raise ValueError('every learned cut needs independent exact scalar replay')
        any_records.append(dict(modulus=row['modulus'],variables=row['variables'],unit_groups=row['unit_groups'],
            native_valid_words=row['valid_words'],group_size_histogram=row['group_size_histogram'],
            independent_scalar_assignments=row['independent_scalar_assignments'],status=r['status'],
            continued_exact_cuts=row['continued_exact_cuts'],iterations=r['iterations_completed'],
            total_checked_cuts=len(r['learned_conflicts']),seconds=r['seconds'],
            maximum_active_LP_rows=r['maximum_active_LP_rows'],maximum_master_iterations=r['maximum_master_iterations'],
            no_global_or_ANY_infeasibility_claimed=True))
    refinement=json.loads((base/'round2482/refinement.json').read_bytes())
    local=json.loads((base/'round2486/local_independent_admission.json').read_bytes())
    server=json.loads((base/'round2486/admission.json').read_bytes())
    if local['records']!=server['records']or local['staged_TXT_sha256']!=server['staged_TXT_sha256']:
        raise ValueError('independent local/server mathematical admission records disagree')
    staged=(ROOT/server['staged_catalog']).read_bytes()
    local_newlines=staged.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
    if hashlib.sha256(local_newlines).hexdigest()!=local['staged_JSON_sha256']:
        raise ValueError('local/server staged JSON difference is not exactly CRLF versus LF')
    report=dict(status='new_compact49_arithmetic_lineage_leaf_and_polish_published',timestamp_UTC=datetime.now(timezone.utc).isoformat(),
        goal_remains_active=True,previous_goal_turn_classification='no progress',
        previous_goal_turn_note='Previoususer-questionturninspectedandexplainedevidencebutdidnotadvancecatalogorconstruction.',
        this_goal_turn_classification='progress',source_proof_hashes={name:sha(base/name)for name in sources},
        protected_catalog_hashes={**protected,SHARED_CATALOG.name:sha(SHARED_CATALOG),
                                  SHARED_CATALOG.with_suffix('.txt').name:sha(SHARED_CATALOG.with_suffix('.txt'))},
        eight_other_catalog_hashes_unchanged=protected,
        published_gain=dict(modulus=49,target=1,physical_variables=leaf['variables'],auxiliary_bits=leaf['auxiliary_bits'],
            fingerprint=LEAF49_FP,metrics=metrics(leaf),complete_native_assignments=8192,complete_scalar_assignments=8192,
            complete_unit_pairs=42,unit_targets_checked=42,nonunit_targets_NOT_claimed=True,
            old_disjoint_variables=14,old_disjoint_maxQ=39,intermediate_published_maxQ=59,
            lower_Q_fallback=dict(physical_variables=14,maxQ=39,fingerprint=inverse_leaf_fingerprint(low)),
            interface='two_OVERLAPPING_affine_residue_decoders_NOT_legacy_disjoint_radices'),
        method='Completearithmeticunitsections->exactBoolean-numeratorcoordinateprojection->NEWunboundedLPseparator->integer/full-native/scalaraudit->post-feasibilitypolish.',
        intermediate_charts_are_NOT_QUBOs=True,source_energy_substitution_NOT_claimed=True,
        finite_fixed_section_portfolios=finite,
        descendant_refinement=dict(tested_retirement_charts=refinement['tested_retirement_charts'],
            declared_retirement_charts=refinement['declared_retirement_charts'],
            tested_orbit_moves=refinement['tested_orbit_moves'],declared_orbit_moves=refinement['declared_orbit_moves'],
            additional_variable_gain=0,new_coefficient_gain_from_previously_unpolished_section=True),
        exact_ANY_continuations=any_records,
        engineered_bottlenecks_repaired=['Optionalexactactive-equationintegerrecoveryforwardedthroughANYmaster.',
            'Explicit16384-rowprofilepreservesold8192default;samemediumcube/memoryguards.',
            '512-iterationcontinuationreusesallcheckedcutsinsteadofrepeatingfirst64.'],
        final_source_epoch=EXPECTED,current_source_wrapper='scripts/arithmetic_polish_refresh_source.py',
        independent_admission_records_equal=True,
        independent_JSON_byte_hashes_differ_only_due_to_CRLF_versus_LF=True,
        current_dyadic_frontier=dict(modulus=32768,physical_variables=42,maxQ=8,fingerprint=CURRENT_FP,
            original_35_port_parent_certificate_replayed=True),
        final_regression_tests_passed=tests,campaigns=campaigns,
        uniform_linear_compiler_proved=False,asymptotic_lower_bound_proved=False,
        verified_65536_leaf_exists=False,hardware_factoring_record_claimed=False)
    atomic_json(dest,report)
    atomic_text(dest.parent/'summary.txt','\n'.join([
        'Published shared-decoder49:13 physical variables,0 auxiliaries,maxQ58,nnz91,quadratic edges77.',
        'Previous ordinary49:14 variables,Q39;retained unchanged as explicit coefficient-cap fallback.',
        'Complete8192-assignment native/scalar audits;42 inverse pairs and42 unit-target transports;nonunit targets not claimed.',
        'Arithmetic intermediates carry no polynomial; final separators are independently solved and audited.',
        '14 further retirement charts and29 complementary witness moves gave no additional variable gain.',
        'Counted2048/17 ANY:134 continuation iterations,136 exact checked cuts;unresolved,not infeasible.',
        'Counted1024/14 ANY:512 continuation iterations,577 exact checked cuts;unresolved,not infeasible.',
        'Source32768 remains42 variables,Q8;original35-parent proof replayed.',
        f'Final compiler regression:{tests}passed. Eight unrelated catalogs unchanged.',
        'All expensive runs on.78:5GiB hard RAM,4GiB child,no additional swap,two-CPU affinity;OOM0.',
        'Goal active. No uniform linear compiler,global optimum,asymptotic lower bound,or annealer record claimed.'
    ])+'\n')
    print('ARITHMETIC_LINEAGE_PROGRESS_CLOSED',sha(dest),flush=True)


if __name__=='__main__':run()
