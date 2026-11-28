"""Record full finite circuit searches without mistaking them for global bounds."""
from pathlib import Path
import hashlib,json,sys,xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def read(name):return json.loads((D/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    prior=read('round1016_1030_progress.json');main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main)!=prior['main_catalog_sha256']:raise ValueError('main catalog changed')
    for name,digest in prior['companion_catalogs_unchanged'].items():
        if sha(main.parent/name)!=digest:raise ValueError('companion catalog changed')
    scalar=read('round1034/scalar_pairs.json');counter=read('round1032/counter_pairs.json')
    if not scalar['native_report']['complete']or not counter['native_report']['complete']:raise ValueError('four-cell grammar not finished')
    if scalar['resumed_completed_outer_rows']['1111']!=7998:raise ValueError('completed first pattern was not reused')
    traces={row['pattern']:row for saved in(scalar,counter)for row in saved['native_report']['traces']}
    if set(traces)!={'1111','1112','1122','1222'}or any(not v['complete']for v in traces.values()):raise ValueError('missing weighted four-cell pattern')
    if (traces['1112']['exact_screened_queries']!=7998*10156*37
            or traces['1122']['exact_screened_queries']!=10156*10155//2*9
            or traces['1222']['exact_screened_queries']!=7998*10156):raise ValueError('weighted mixed query cardinality differs')
    first=read('round1032/scalar_pairs.json')['native_report']['traces'][0]
    if not first['complete']or first['exact_screened_queries']!=1494262300:raise ValueError('original scalar four-way scan differs')
    lp=read('round1037/reuse.json')
    if(lp['LP_queries'],lp['LP_reported_infeasible'],lp['LP_feasible'],lp['integer_queries'])!=(896,896,0,0):raise ValueError('selected LP reuse diagnostics changed')
    built=read('round1041/export.json');scan=read('round1041/fanout.json');raw=scan['native_report'];replay=read('round1044/verified_bank.json')
    bank=D/'round1041/conditional_cells.npz'
    if (built['bank_sha256']!=sha(bank)or replay['bank_sha256']!=sha(bank)or scan['conditional_bank_sha256']!=sha(bank)
            or built['functions']!=3005864 or replay['functions_checked']!=3005864
            or built['quotient_rank']!=294 or not replay['projection_injective']
            or not replay['no_constructor_or_bilinear_lookup_called']or not raw['complete']or raw['found']):
        raise ValueError('full cubic bank generation,replay,or search binding differs')
    if(set(raw['completed_pair_target_masks'])!={m for m in range(1,256)if m.bit_count()>=3}
            or len(raw['completed_pair_target_masks'])!=219 or raw['single_queries']!=247
            or raw['pair_queries']!=(3005864-7998)*99+7998*219):raise ValueError('full conditional target/function coverage differs')
    with np.load(bank,allow_pickle=False)as f:q=f['quotients'];desc=f['descriptors']
    binary=D/'round1041/fanout.input.bin';seed=np.fromfile(binary,dtype='<u8',offset=binary.stat().st_size-8*q.shape[1]*8).reshape(8,-1)
    boundary=[]
    for g in range(8):
        available=q[desc[:,0]==g]
        repeated=bool(np.any(np.all(available==seed[g],axis=1)));zero=bool(np.any(np.all(available==0,axis=1)))
        if not repeated or not zero:raise ValueError('degenerate constant/repeated-control function class missing')
        boundary.append(dict(controller=g,affine_zero_class_present=zero,repeated_control_class_present=repeated))
    control=read('round1043/control.json')['native_report']
    if not control['found']or control['hash_keys']!=1 or control['shared_hash_entries']!=2 or control['new_indices']!=[0,1]:raise ValueError('high-word nonlinear cancellation/hash collision control failed')
    resources=[];failures=[]
    for number in(1032,1033,1034,1035,1036,1037,1038,1040,1041,1043,1044):
        r=read(f'round{number}/campaign_summary.json');aggregate=sum(map(int,r['concurrent_owned_memory_caps'].values()))
        if(r['status']not in('complete','complete_with_failed_jobs')or r['unstarted_jobs']
                or str(r['limits']['memory.swap.max'])!='0'or aggregate>134909212672
                or len(r['affinity'])>64 or'oom_kill 0'not in r['final_memory_events']):raise ValueError('unsafe or unfinished campaign')
        resources.append(dict(round=number,status=r['status'],hard_RAM_bytes=int(r['limits']['memory.max']),
            aggregate_owned_hard_RAM_bytes=aggregate,sampled_peak_bytes=r['peak_cgroup_bytes'],CPU_affinity_count=len(r['affinity']),
            minimum_host_available_bytes=r['minimum_system_available_bytes'],swap_limit_bytes=0,OOM_kills=0))
        failures.extend(dict(round=number,**job)for job in r['jobs']if job['returncode'])
    suites=list(ET.parse(D/'round1045/regression.xml').getroot().iter('testsuite'))
    tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in('tests','failures','errors','skipped')}
    if tests!=dict(tests=89,failures=0,errors=0,skipped=0):raise ValueError('focused regression not green')
    archive=D/'round1045/circuit_fanout_sources.zip'
    if not archive.exists():raise ValueError('source archive missing')
    result=dict(format='cryptoqubo.circuit-fanout-research-progress.v1',date='2026-10-25',goal_status='active',
        previous_goal_turn_classification='progress:published exact32768complementgauge gain22->20;no variablecount gain',
        this_goal_turn_classification='progress:complete weighted four-cell exchange and independently replayed full nonlinear conditional-fanout alphabet;these exclusions change the next architecture,not the public catalog',
        catalog_improvements=0,new_moduli=0,variable_count_improvements=0,main_catalog_sha256=sha(main),
        authoritative_snapshot=prior['authoritative_snapshot'],companion_catalogs_unchanged=prior['companion_catalogs_unchanged'],
        weighted_four_cell_exchange=dict(reports=['round1032/scalar_pairs.json','round1032/counter_pairs.json','round1034/scalar_pairs.json'],
            bank='round1025/enriched_costs.npz',one_state_cells=7998,two_state_cells=10156,
            all_cost_patterns=['1111','1112','1122','1222'],all_complete=True,no_gain_in_this_bank=True,
            original_four_scalar_exact_screen_queries=1494262300,mixed_pattern_traces=traces,
            safety='All full-code hash collisions retained. Equal full pair functions deduplicated without changing feasibility. Positive full-care verifier mandatory.',
            persistence='Completed1111reused with zero rechecks in1034. Row-level checkpoints now preserve partial outer-loop work. Legacy1032partial1112had no row checkpoint and was explicitly not reused.',
            not_a_general_fiveplus_cell_or_QUBO_lower_bound=True),
        retained_state_LP_first=dict(report='round1037/reuse.json',retained_controls_tested=8,LP_queries=896,
            LP_reported_infeasible=896,integer_queries_needed=0,seconds=lp['seconds'],
            exact_parameterization='Augment integer-invertible care minor by one retained nonlinear state;count variables0..3need no guessed coefficient-height box.',
            restricted_phase_scope='Raw target and canonical base-affine phase only. Numerical LP infeasibilities are not independently rational-certified. Other phases/multiple retained inputs remain open.'),
        initial_cascade_progress=dict(report='round1036/cascade.json',
            conditional_control_cost_counted_once=True,all8teacher_controls_and848freeBooleanroots_tested=True,
            storage='138412new two-stateclasses retained with per-seedcaps;22561156mixed comparisons,not full mixed-function space.',
            superseded_proxy='1038/1040individually-quadratic-output filter could wrongly exclude higher-order cancellation. Their negative was NOT generalized;1041removes the filter.'),
        full_conditional_fanout=dict(bank='round1041/conditional_cells.npz',bank_sha256=sha(bank),functions=3005864,
            conditional_functions=3005864-7998,free_one_state_functions=7998,Boolean_affine_free_roots=848,retained_teacher_controls=8,
            ordinary_quadratic_rank=224,complete_function_rank=294,
            constructor_seconds=built['seconds'],native_scan_seconds=raw['seconds'],independent_replay_seconds=replay['seconds'],
            all247one_output_targets_and219two_output_targets_complete=True,exact_pair_queries=raw['pair_queries'],
            all_cubic_parts_kept_until_joint_parity_match=True,no_one_or_two_new_output_reduction_in_this_family=True,
            independent_replay='round1044/verified_bank.json',independent_truth_reconstruction_of_ALL3005864codes=True,
            high_word_false_collision_and_nonlinear_cancellation_control='round1043/control.json',
            constant_and_repeated_control_boundary_classes=boundary,
            scope='Fixed16384A->32768carry. One/two new parallel fanout gates;each gate is AND(u,a) or Maj(u,a,b),u a retained old carry state,a/b one of848free affine Boolean roots,plus7998verifiedfreeone-statecells. Both literal-phase classes included modulo physical affine inputs. No parent-state retirement,no new-output-to-new-output depth,no arbitrary affine-count/multioutput primitive. NOT general circuit/QUBO or all-width infeasibility.'),
        technical_repairs=dict(round1033='NumPy packed-array last-axis contiguity error;fixed with explicit padded contiguous packing and regression.',
            round1035='150000function storage guard at~162MB,not OOM or infeasibility. Repaired with bounded diverse storage and later full vectorized immutable bank.',
            round1042='Control launcher exited1before a campaign summary;no scientific result. Deployment ordering was subsequently verified and1043controlpassed. No precise underlying cause claimed.'),
        regressions=tests,source_archive='round1045/circuit_fanout_sources.zip',source_archive_sha256=sha(archive),
        resources=resources,failed_jobs=failures,all_essential_evidence_local=True,all_owned_jobs_terminal=True,server80_not_used=True,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        maximum_sampled_peak_bytes=max(r['sampled_peak_bytes']for r in resources),
        minimum_host_available_bytes=min(r['minimum_host_available_bytes']for r in resources),
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='Do not rerun unchanged independent<=4cell or retained<=2fanout scans. A cheap stronger next probe is a general affine0..3count using ALL retained teacher outputs simultaneously,not one at a time. Then remove raw/canonical-phase restriction with a Boolean phase master and verified LP/Farkas cuts,or jointly retire parent history in a multioutput window. Current fixed-parent parallel outputs remain too restrictive for the6r-C amortized invariant. Every positive needs independent full native/COPY/offset/unitcoverage composition before catalog promotion. Never.80;only.78/.111,aggregate enforcedRAMandCPU<=half,swap0.')
    target=D/'round1032_1044_progress.json';atomic_json(target,result)
    print(dict(report=str(target),catalog_gains=0,full_fanout_functions=3005864,tests=tests['tests'],uniform_compiler=False),flush=True);return result


if __name__=='__main__':run()
