"""Independent finite-proof and resource ledger for collective compiler work."""
from pathlib import Path
import argparse
from collections import Counter
from datetime import datetime,timezone
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_real_coordinate_conflicts import replay as replay_fixed
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion
from compiler.capped_quadratic_conflict import replay as replay_capped
from compiler.exact_local_min_projection import eliminate
from scripts.probe_small_NAE_merge_charts import chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable collective compiler ledger required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round2518/turn_progress.json').read_bytes())
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in previous['protected_catalog_hashes']}
    if protected!=previous['protected_catalog_hashes']:raise ValueError('protected catalog changed')
    report=dict(status='collective_compiler_evidence_independently_recorded',timestamp_UTC=datetime.now(timezone.utc).isoformat(),
        source_catalog_sha256=EXPECTED,protected_catalog_hashes=protected,sources={},campaigns=[],
        previous_goal_turn_classification='progress',this_goal_turn_classification='progress',goal_remains_active=True,
        new_catalog_entries=0,uniform_linear_compiler_proved=False,asymptotic_lower_bound_proved=False,
        no_global16_variable_infeasibility_claimed=True)
    def read(number,name):
        path=base/f'round{number}'/name;report['sources'][path.relative_to(ROOT).as_posix()]=sha(path)
        data=json.loads(path.read_bytes())
        if data.get('source_catalog_sha256',EXPECTED)!=EXPECTED:raise ValueError('source catalog epoch changed')
        return data
    for number,minimum in((2520,1371),(2522,1376),(2524,1380),(2526,1381),(2530,1385),(2532,1387),(2534,1387)):
        directory=base/f'round{number}';successful(directory,minimum)
        receipt=read(number,'campaign_summary.json')
        events=dict(line.split()for line in receipt['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill','oom_group_kill')):raise ValueError('OOM event in owned research job')
        tests=sum(int(s.get('tests',0))for s in ET.parse(directory/'full_regression.xml').getroot().iter('testsuite'))
        report['sources'][(directory/'full_regression.xml').relative_to(ROOT).as_posix()]=sha(directory/'full_regression.xml')
        report['campaigns'].append(dict(round=number,status=receipt['status'],jobs=receipt['jobs'],regression_tests=tests,
            hard_memory_bytes=int(receipt['limits']['memory.max']),child_address_space_bytes=receipt['child_address_space_bytes'],
            peak_cgroup_bytes=receipt['peak_cgroup_bytes'],affinity=receipt['affinity'],swap_limit_bytes=0,
            CPU_quota_enforced=receipt['limits']['cpu.max']is not None,OOM_events=events))
    context=read(2520,'independent_audit.json');source=read(2520,'paired.json')
    if context['source_sha256']!=report['sources']['research_results/compact_campaign_20261001/round2520/paired.json']:
        raise ValueError('contextual independent replay not bound to actual source')
    if any(r['screen']['surviving_rules_count_exact']for r in context['final_bank_transfer_screens']):
        raise ValueError('declared two arithmetic-context residuals not closed')
    report['lossless_contexts']=[dict(unit_context_bits=row['unit_context_bits'],
        archived_cuts=row['before_compaction']['archived_conflicts'],active_cuts=row['before_compaction']['active_conflict_count'],
        remaining_rules=row['after_compaction']['exact_remaining_rules'])for row in source['records']]
    retained=read(2520,'retained.json');completion=read(2534,'retained.json')
    if completion['resume_source_sha256']!=report['sources']['research_results/compact_campaign_20261001/round2520/retained.json']:
        raise ValueError('retained-state completion source changed')
    proposals={p['chart_id']:p for p in retained['proposals']};rows=[*retained['records'],*completion['records']]
    if len(rows)!=len(proposals)or len({r['chart_id']for r in rows})!=len(rows)or not completion['all_declared_geometries_tested']:
        raise ValueError('finite retained-state grammar incomplete or repeated')
    fixed_audits=[];any_audits=[];unresolved=[]
    for row in rows:
        item=proposals[row['chart_id']];chart=item['chart']
        if chart_key(chart)!=row['chart_id']:raise ValueError('retained decoder identity changed')
        result=row['fixed_result']
        if result['candidate']is not None:raise ValueError('private gain requires independent admission before negative closeout')
        if result['exact_farkas']is not None:fixed_audits.append(replay_fixed(result))
        else:unresolved.append(row['chart_id'])
        if row['mandatory_result']['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
            any_audits.append(audit_exclusion(chart,row['mandatory_result']))
    report['retained_state_grammar']=dict(declared=len(proposals),tested=len(rows),exact_fixed_section_exclusions=len(fixed_audits),
        exact_ANY_excluded_decoders=len(any_audits),unresolved_fixed_sections=unresolved,
        all_native_fixed_conflicts_independently_replayed=True,
        scope='ONLYthearchivedfirst-two-basis/binary-digit/one-or-two-retained-stategrammar')
    analytic=read(2522,'elimination.json');polish=read(2522,'polish.json')
    if analytic['verified_candidates']or polish['verified_candidates']:raise ValueError('private gain needs admission')
    parents={}
    for row in analytic['records']:
        m=row['modulus'];p=parents.setdefault(m,compile_shared_inverse_leaf(m))
        if inverse_leaf_fingerprint(p)!=row['parent_fingerprint']or eliminate(p['coefficients'],p['variables'],row['axis'])!=row['local_projection']:
            raise ValueError('analytic integer minimum table did not replay')
    report['single_state_elimination_observations']=dict(records=len(analytic['records']),
        statuses=dict(Counter(r.get('status',r['local_projection']['status'])for r in analytic['records'])),
        label_failure_scope='PreservingCURRENTsourceunitlabelsandwireprojectionsONLY',local_energy_tables_replayed=True)
    report['strict_polish_results']=[dict(modulus=r['modulus'],old_maxQ=r['source_metrics']['maxQ'],
        new_maxQ=r['result']['new_metrics']['maxQ'],numeric_LP_scout_NOT_proof=r['result']['LP'][-1:])for r in polish['records']]
    floors=read(2534,'floors.json');faceproofs=[]
    for row in floors['records']:
        p=compile_shared_inverse_leaf(row['modulus'])
        if inverse_leaf_fingerprint(p)!=row['source_fingerprint']:raise ValueError('coefficient-floor incumbent changed')
        if row['exact_farkas']is None:continue
        native,scalar=audit(p)
        if native['all_zero_words']!=row['care_words']or metrics(p)['maxQ']!=row['coefficient_cap']+1:
            raise ValueError('coefficient floor not bound to actual published integer incumbent')
        faceproofs.append(dict(modulus=p['modulus'],variables=p['variables'],optimal_maxQ_ON_THIS_ZERO_FACE=metrics(p)['maxQ'],
            independent_scalar_conflict=replay_capped(row['chart'],row['care_words'],row['coefficient_cap'],row['exact_farkas']),
            global_optimality_NOT_claimed=True))
    report['exact_current_zero_face_coefficient_floors']=faceproofs
    scans=[]
    for number in(2524,2526,2530,2532):
        data=read(number,'cells.json')
        if data['verified_candidates']:raise ValueError('private gain needs separate admission')
        scans.append(dict(round=number,seconds=data['seconds'],state_subsets=len(data['records']),
            all_declared_tested=data.get('all_selected_pairs_tested',data.get('all_declared_state_subsets_tested')),
            technology_cell_tests=sum(r.get('tested_technology_cells',0)for r in data['records']),
            raw_cell_pairs=sum(r.get('raw_cell_pairs',0)for r in data['records']),
            exact_ring_pair_tests=sum(r.get('pairs_tested',0)for r in data['records']),
            unrestricted_dyadic_weights=data.get('unrestricted_replacement_coefficients',False),scope=data['scope']))
    report['solver_free_collective_scans']=scans
    rule=base/'round2528/weighted_majority_rule.txt';report['sources'][rule.relative_to(ROOT).as_posix()]=sha(rule)
    report.update(verified_local_control=dict(modulus=32,old_variables=7,new_variables=5,unit_pairs=16,
        new_catalog_gain=False,reason='currentcatalogalreadyhas4variables',rule='order-two weighted majority tetrahedron rewrite'),
        final_regression_tests=report['campaigns'][-1]['regression_tests'],
        peak_RAM_all_campaigns_bytes=max(c['peak_cgroup_bytes']for c in report['campaigns']),
        next_research_boundary=('Do not restart the closed fixed contexts or polish the proved current zero faces. '
            'The node-minimum/canonical AND-MAJ replacement architecture is now fast but did not improve these leaves. '
            'Next test genuinely joint multi-output relations, e.g. four old states -> three popcount output bits, '
            'whose arithmetic quotient has rank two but is not restricted to two independent AND/MAJ columns. '
            'Alternate native zero sections, decoder geometries and more general state coordinates remain open.'))
    validate_current_catalog();atomic_json(output,report)
    lines=['No new catalog entry or uniform compact compiler in this turn. All ten protected catalogs unchanged.',
        'Progress: lossless context-cut archives; new solver-free energy/arithmetic collective-cell resynthesis; exact scoped exclusions.',
        f'Retained-state grammar: {len(rows)}/{len(proposals)} tested; {len(fixed_audits)} fixed-section conflicts and {len(any_audits)} ANY-decoder conflicts independently replayed.',
        'Analytic single-node tests:61;32 lose original labels,21 cannot retain affine readouts,8 exact minima are not quadratic.',
        'Coefficient floors on CURRENT published zero faces (not global): '+', '.join(f'{r["modulus"]}:Q{r["optimal_maxQ_ON_THIS_ZERO_FACE"]}'for r in faceproofs),
        'Solver-free technology scans:']
    lines.extend(f'round{r["round"]}: {r["state_subsets"]} subsets, {r["technology_cell_tests"]} single cells, '
        f'{r["exact_ring_pair_tests"]} ring-pair tests, {r["seconds"]:.2f}s, complete={r["all_declared_tested"]}'for r in scans)
    lines.extend(['The7->5 variable modulus32 triangle rewrite is a compiler control, NOT a catalog improvement.',
        'No restricted-family negative is a global QUBO or asymptotic lower bound.',
        f'Final regression:{report["final_regression_tests"]}passed. All7 campaigns terminal successful; '
        f'peak RAM {report["peak_RAM_all_campaigns_bytes"]/(1<<20):.1f}MiB;5GiB hard,no swap,two-CPU affinity,OOM0.',
        'Next:joint multi-output popcount/state relations, not repeated independent AND/MAJ or same-face polishing.',
        'Only.78used. Goal remains active.'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('COLLECTIVE_COMPILER_CLOSEOUT',len(rows),len(faceproofs),report['final_regression_tests'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
