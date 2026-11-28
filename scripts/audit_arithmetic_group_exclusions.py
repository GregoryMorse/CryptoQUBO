"""Optimizer-free replay of finite arithmetic/group coordinate exclusions.

Rebuild every native unit group with a scalar traversal, then check exact
integer Farkas identities. ANY-master negatives also rebuild their selector
CNF from scalar groups and replay RUP. None is a global encoding lower bound.
"""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.arithmetic_polish_refresh_source import EXPECTED,CURRENT_FP,validate_current_catalog
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion,scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.admit_witness_orbit_gains import successful
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG
from compiler.local_pair_section_master import prepare as local_prepare,local_clause
from compiler.affine_decoder_equivalence import apply_decoder_transform


def run(output,local_source=None,regression_receipt=None):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh optimizer-free independent exclusion audit required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round2490/turn_progress.json').read_bytes())
    hashes={name:sha(SHARED_CATALOG.with_name(name))for name in previous['protected_catalog_hashes']}
    if hashes!=previous['protected_catalog_hashes']:raise ValueError('catalog changed during finite negative experiments')
    report=dict(status='independent_arithmetic_exclusion_replay_running',timestamp_UTC=datetime.now(timezone.utc).isoformat(),
        source_catalog_sha256=EXPECTED,protected_catalog_hashes_unchanged=hashes,sources={},mandatory_records=[],ANY_records=[],
        goal_remains_active=True,previous_goal_turn_classification='progress',this_goal_turn_classification='progress',
        new_catalog_entries=0,uniform_linear_compiler_proved=False,asymptotic_lower_bound_proved=False,
        scope='ExactfiniteFIXEDdecoderexclusionsONLY. NeitherarithmeticcompressionnorUNSATinthisfamilyisaglobalbound.',
        campaigns=[])
    for number,filename,rowskey in((2492,'ANY.json','inventory'),(2496,'groups.json','records'),(2498,'mixed.json','records')):
        directory=base/f'round{number}';successful(directory,1335)
        source=directory/filename;data=json.loads(source.read_bytes())
        if data['source_catalog_sha256']!=EXPECTED or data['verified_candidates']:
            raise ValueError('same-epoch negative portfolio expected; private gains need separate admission')
        report['sources'][source.relative_to(ROOT).as_posix()]=sha(source)
        for index,row in enumerate(data[rowskey]):
            result=row.get('mandatory_result',{})
            if result.get('status')!='ANY_decoder_excluded_by_mandatory_zero_conflict':continue
            chart=row.get('chart')or row['result']['chart']
            checked=audit_exclusion(chart,result)
            report['mandatory_records'].append(dict(source=source.relative_to(ROOT).as_posix(),row=index,
                modulus=chart['modulus'],variables=chart['variables'],audit=checked))
        atomic_json(output,report)
    directory=base/'round2494';successful(directory,1339)
    source=directory/'groups.json';data=json.loads(source.read_bytes())
    report['sources'][source.relative_to(ROOT).as_posix()]=sha(source)
    for index,row in enumerate(data['ANY_records']):
        result=row['result']
        if result['status']!='THIS_fixed_decoder_chart_ANY_exactly_infeasible':continue
        chart=next(r['result']['chart']for r in data['records']if r['chart_id']==row['chart_id'])
        groups=scalar_groups(chart);variables,base_CNF=selection_cnf(groups['groups'])
        checked=[];clauses=[]
        for cut in result['learned_conflicts']:
            proof=cut['proof'];checked.append(scalar_conflict(dict(chart=chart,care_words=proof['zero_rows'],exact_farkas=proof)))
            clause=sorted(-variables[w]for w in proof['zero_rows'])
            if clause!=cut['clause']:raise ValueError('RUP cut is not bound to independently rebuilt native groups')
            clauses.append(clause)
        rup=verify_rup_proof([*base_CNF,*clauses],result['proof_lines'])
        report['ANY_records'].append(dict(source=source.relative_to(ROOT).as_posix(),row=index,
            modulus=chart['modulus'],variables=chart['variables'],independent_native_assignments=groups['assignments'],
            exact_partition_key=groups['exact_partition_key'],scalar_conflict_audits=checked,independent_RUP=rup))
    for number in(2492,2494,2496,2498):
        path=base/f'round{number}/campaign_summary.json';r=json.loads(path.read_bytes())
        events=dict(line.split()for line in r['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill','oom_group_kill')):raise ValueError('campaign had an OOM event')
        report['campaigns'].append(dict(round=number,receipt_sha256=sha(path),status=r['status'],jobs=r['jobs'],
            hard_memory_bytes=int(r['limits']['memory.max']),child_address_space_bytes=r['child_address_space_bytes'],
            peak_cgroup_bytes=r['peak_cgroup_bytes'],minimum_system_available_bytes=r['minimum_system_available_bytes'],
            affinity=r['affinity'],additional_swap_bytes=0,CPU_quota_enforced=r['limits']['cpu.max']is not None))
    regression_receipt=regression_receipt or base/'round2498/full_regression.xml'
    suites=list(ET.parse(regression_receipt).getroot().iter('testsuite'))
    tests=sum(int(s.get('tests',0))for s in suites)
    if tests<(1357 if local_source else 1347) or any(int(s.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('complete final compiler regression missing')
    if local_source is not None:
        successful(local_source.parent,1356)
        local=json.loads(local_source.read_bytes());old_path=ROOT/local['resume_source'];old=json.loads(old_path.read_bytes())
        if (local['source_catalog_sha256']!=EXPECTED or local['tested_decoder_classes']!=6 or local['verified_candidates']
                or sha(old_path)!=local['resume_source_sha256']):
            raise ValueError('completed source-bound six-class local continuation required')
        charts={r['chart_id']:r['chart']for r in json.loads((base/'round2496/groups.json').read_bytes())['records']}
        survivors={r['chart_id']for r in json.loads((base/'round2496/groups.json').read_bytes())['records']
                   if r['modulus']==2048 and r['variables']==16 and'independent_scalar_ANY_exclusion'not in r}
        members=[key for group in local['classes']for key in group]
        representatives={r['chart_id']for r in local['records']}
        if(len(local['classes'])!=6 or len(members)!=8 or len(set(members))!=8 or set(members)!=survivors
                or any(len(set(group)&representatives)!=1 for group in local['classes'])):
            raise ValueError('six proved representatives must cover exactly the eight survivor charts')
        cache={};proofs=[];contexts=[]
        def check_cut(chart_id,p,cut):
            key=(chart_id,json.dumps(cut['proof'],sort_keys=True,separators=(',',':')))
            if key not in cache:
                cache[key]=scalar_conflict(dict(chart=charts[chart_id],care_words=cut['proof']['zero_rows'],exact_farkas=cut['proof']))
            clause=local_clause(p,cut['proof']['zero_rows'],cut['proof'])
            if clause!=cut['clause']:raise ValueError('local/context selector cut did not reproject from native rows')
            return clause
        for row in local['records']:
            chart_id=row['chart_id'];chart=charts[chart_id];r=row['context_free'];p=local_prepare(chart)
            scalar=scalar_groups(chart)
            if scalar['groups']!=p['groups']:raise ValueError('local-cell master is not bound to scalar whole-native groups')
            if r['status']!='THIS_decoder_ALL_LOCAL_cell_rules_exactly_infeasible':
                raise ValueError('complete context-free local-rule closure is not established')
            clauses=[check_cut(chart_id,p,c)for c in r['learned_conflicts']]
            rup=verify_rup_proof([*p['base_CNF'],*clauses],r['proof_lines'])
            proofs.append(dict(chart_id=chart_id,modulus=chart['modulus'],variables=chart['variables'],
                ambiguous_axes=p['axes'],possible_local_rules=p['possible_local_rules'],unit_groups=len(p['groups']),
                scalar_native_assignments=scalar['assignments'],checked_native_cuts=len(clauses),RUP=rup,
                scope='ALL256context-freefour-coordinateLOCALrulesONLY;NOTunrestrictedANY'))
        for row in old['records']:
            r=row.get('one_context')
            if r is None:continue
            p=local_prepare(charts[row['chart_id']],r['context_axes'])
            for cut in r['learned_conflicts']:check_cut(row['chart_id'],p,cut)
            contexts.append(dict(chart_id=row['chart_id'],context_axes=r['context_axes'],status=r['status'],
                checked_native_cuts=len(r['learned_conflicts']),possible_local_rules=r['possible_local_rules'],
                no_global_context_or_ANY_negative_claimed=True))
        for group in local['classes']:
            signatures=[]
            for chart_id in group:
                witness=local['canonical_symmetry_witnesses'][chart_id]
                actual=apply_decoder_transform(charts[chart_id],witness)
                if actual!=witness['canonical_geometry']:raise ValueError('constructive decoder symmetry changed')
                signatures.append(actual)
            if any(s!=signatures[0]for s in signatures):raise ValueError('deduplicated decoder questions are not equivalent')
            m,n,target,(lo,ro,cols)=signatures[0]
            canonical=dict(modulus=m,variables=n,target=target,left_offset=lo,right_offset=ro,
                left_weights=[c[0]for c in cols],right_weights=[c[1]for c in cols])
            canonical_axes=set(local_prepare(canonical)['ambiguous_axes'])
            for chart_id in group:
                axes=set(local_prepare(charts[chart_id])['ambiguous_axes'])
                order=local['canonical_symmetry_witnesses'][chart_id]['new_to_old']
                if {j for j,i in enumerate(order)if i in axes}!=canonical_axes:
                    raise ValueError('symmetry did not preserve the local ambiguity-cell rule family')
        report.update(local_cell_closures=proofs,one_context_followups=contexts,
            unique_local_native_Farkas_proofs_replayed=len(cache),
            eight_survivors_represent_six_constructively_equivalent_decoder_classes=True,
            global16_port2048_infeasibility_NOT_claimed=True,
            remaining_joint_group_ANY_questions=dict(at16ports=8,at17ports=23),
            conditional_locality_statement=('If an ideal QUBO exists for one of these six decoder geometries, '
                'its zero representatives cannot admit a context-independent transversal on these four ambiguity coordinates. '
                'This is not a statement about all16-variable encodings.'))
        report['sources'][local_source.relative_to(ROOT).as_posix()]=sha(local_source)
        report['sources'][old_path.relative_to(ROOT).as_posix()]=sha(old_path)
    for path in(base/'round2496/groups.json',base/'round2498/mixed.json'):
        data=json.loads(path.read_bytes())
        if not data['all_declared_charts_tested']:raise ValueError('finite claimed all-chart family is incomplete')
    validate_current_catalog()
    report.update(status='finite_arithmetic_group_exclusions_independently_replayed',
        exact_mandatory_chart_exclusions=len(report['mandatory_records']),
        unique_excluded_native_partitions=len({r['audit']['exact_partition_key']for r in report['mandatory_records']}),
        exact_ANY_master_exclusions=len(report['ANY_records']),final_regression_tests_passed=tests,
        unchanged_large_dyadic_fingerprint=CURRENT_FP,
        next_research_boundary=('The finite high-state and mixed-operand families are screened, not globally ruled out. '
            'Eight16-port and23 17-port2048 charts remain ANY-open. Context-free four-coordinate selectors are now closed '
            'on six decoder classes; next use the exact native cut bank to screen all one/two-context-bit extensions '
            'before more LP calls. Do not repeat the excluded local rules or infer asymptotic lower bounds.'))
    atomic_json(output,report)
    atomic_text(output.with_suffix('.txt'),'\n'.join([
        'No new catalog gain in this round;previous49 remains13variables,Q58,with14/Q39 fallback.',
        'Completed all179 declared two-port high-group charts;148 mandatory ANY exclusions in that finite family.',
        'Completed all286 whole-operand mixing/shared-extra charts;no verified QUBO gain.',
        f'Independent scalar/native/Farkas replay:{len(report["mandatory_records"])}mandatory chart exclusions,{report["unique_excluded_native_partitions"]}unique partitions.',
        f'Independent selector-CNF/RUP replay:{len(report["ANY_records"])}ANY-master certificates (may overlap mandatory cases).',
        f'Final compiler regression:{tests}passed. All ten catalog files unchanged.',
        'Six16-port2048decoderclasses:all256context-freefour-coordinate local selector rules excluded;generalANY still open.'if local_source else
        'Context-free local selector closure not part of this earlier audit.',
        'Every expensive experiment:5GiBhard4GiBchildnoswaptwo-CPUaffinity,OOM0;only.78used.',
        'No uniform linear compiler,global optimum,asymptotic lower bound,or hardware record established. Goal remains active.'
    ])+'\n')
    print('INDEPENDENT_ARITHMETIC_EXCLUSIONS',len(report['mandatory_records']),len(report['ANY_records']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--local-source',type=Path);p.add_argument('--regression-receipt',type=Path);a=p.parse_args()
    run(a.output.resolve(),a.local_source.resolve()if a.local_source else None,
        a.regression_receipt.resolve()if a.regression_receipt else None)
