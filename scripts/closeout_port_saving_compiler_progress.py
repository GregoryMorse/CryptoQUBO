"""Replay finite grammar exclusions and record the genuine port-saving gain.

Read an EXPLICIT new catalog snapshot, never a stale native DEFAULT cache.
No cache writes, no inference of uniform bounds from finite width counts.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from sat_qubo.modular_cache import load_modular_cache


def run(catalog_snapshot,output):
    started=time.monotonic();directory=ROOT/'research_results/compact_campaign_20261001'
    first=json.loads((directory/'round679/paired_root_recharts8192.json').read_text())
    rest=json.loads((directory/'round683/remaining_pair_recharts8192.json').read_text())
    records=first['cases']+rest['cases'];cases={r['id']:r['case'] for r in records};proofs={}
    if len(cases)!=1466 or len(cases)!=len(records):raise ValueError('finite paired-root census changed')
    for r in records:
        if r.get('exact_proof') is not None:proofs[r['id']]=(r['exact_proof'],'initial native cube')
    for number in (680,681,682,684,687,689,690,691):
        for path in (directory/f'round{number}').glob('case*.json'):
            d=json.loads(path.read_text());identifier=d.get('case_id')
            if identifier not in cases or d.get('exact_proof') is None:continue
            if d['case']!=cases[identifier]:raise ValueError('teacher changed under identical case id')
            proofs[identifier]=(d['exact_proof'],str(path.relative_to(directory)))
    for row in json.loads((directory/'round693/recovered_two_negatives.json').read_text())['rows']:
        if row['proof'] is not None:proofs[row['case_id']]=(row['proof'],'round693/recovered_two_negatives.json')
    if set(proofs)!=set(cases):raise ValueError(f'not all restricted teachers resolved: {len(proofs)} of {len(cases)}')
    replays=[]
    for identifier,(proof,origin) in sorted(proofs.items()):
        check=replay_farkas(cases[identifier],proof)
        replays.append(dict(case_id=identifier,source=origin,positive_rhs=check['rhs'],
            proof_sha256=hashlib.sha256(json.dumps(proof,sort_keys=True).encode()).hexdigest()))
    cache=load_modular_cache(catalog_snapshot);reject_inefficient_entries(cache)
    if cache_entry_score(cache[8192,1,False])!=(41,0,27,1,215,1242,28):raise ValueError('not the reviewed explicit new catalog')
    promotion=json.loads((directory/'round694/promotion.json').read_text())
    positive=json.loads((directory/'round694/independent41Q27_proof.json').read_text())
    if cache_entry_score(positive['legacy_entry'])!=cache_entry_score(cache[8192,1,False]):raise ValueError('public point differs from independent proof')
    summaries={}
    for number in range(679,695):
        path=directory/f'round{number}/campaign_summary.json'
        if path.exists():summaries[str(number)]=json.loads(path.read_text())
    faults={key:[j['name'] for j in d['jobs'] if j.get('returncode')] for key,d in summaries.items()}
    report=dict(format='cryptoqubo.port-saving-compiler-progress.v1',date='2026-10-24',goal_status='active',
        catalog_snapshot=catalog_snapshot.as_posix(),catalog_snapshot_sha256=hashlib.sha256(catalog_snapshot.read_bytes()).hexdigest(),
        catalog_entries=len(cache),public_main_sha256=promotion['new_main_sha256'],
        strict_maxQ2_and_shared_JSON_unchanged=True,strict_maxQ2_comparison_TXT_refreshed=True,
        authoritative_frontier={str(m):cache_entry_score(cache[m,1,False]) for m in (128,256,512,1024,2048,4096,8192)},
        new_public_gain=dict(modulus=8192,previous_variables=42,previous_maxQ=16,variables=41,auxiliaries=0,maxQ=27,
            **{k:v for k,v in positive['metrics'].items() if k!='maxQ'},
            full_native_assignments_in_each_of_two_orders=33554432,all_unit_pairs=4096,
            all_COPY_and_offset_ports_counted=True,previous42Q16_and44Q6_alternatives_preserved=True,
            proof='round694/independent41Q27_proof.json',promotion='round694/promotion.json'),
        constructive_result=dict(existing_root_cells=296,unimodular_single_pivots=1230,port_only_saving_derivations=1,
            root='T=z0+z6-z9-z16+z19;replace z9 by T',
            native_state_count_unchanged=25,shared_operand_port_removed=True,
            construction_uses_no_coefficient_solver=True,analytic_domain_weight=17,exact_finite_domain_weight=10,
            analytic_maxQ=38,tightened_maxQ=27,whole_cube_ratio_seconds=2.7975283470004797,
            coefficient_line_lex_optimal_NOT_global_coefficient_optimal=True),
        restricted_negative_result=dict(root_pairs=43660,distinct_retiring_teacher_geometries=1466,
            all1466_independently_replayed_now=True,certificates=replays,
            scope='fixed inherited teachers in the left-only pivot/triple grammar ONLY; not all radix representations or zero transversals',
            no_coefficient_bound_used=True,global_leaf_infeasibility_NOT_proved=True),
        numeric_engineering=dict(exact_zero_elimination_and_bounded_phase_I_simplex=True,
            round690_queries=1131,round690_exact_sampled_negatives=1130,last_sampled_survivor_exactly_rejected_in691=True,
            round690_seconds=summaries['690']['elapsed_seconds'],
            constant_zero_objective_barrier_unbounded_status_was_numeric_failure_NOT_math=True,
            raw_controller684_stopped_with_checkpoints_preserved=True,
            no_timeout_treated_as_UNSAT=True,LP_polish113Q_result_discarded_in_favor_of_solver_free27Q=True),
        theorem_ledger=dict(notation='r=log2(modulus), NOT the numeric modulus',
            uniform_linear_compiler_proved=False,uniform_sparse_maxQ2_family_proved=False,
            required_recurrence='construct V(r+1)<=V(r)+6 for EVERY r, with a preserved semantic/decoder invariant',
            conditional_bound_from_current_point='if that uniform lift is proved for r>=13, V(r)<=6r-37',
            sparsity_requires_separate_bounded_net_edge_increment=True,
            assembled_coefficients_require_separate_uniform_bound=True,
            current_port_saving_does_NOT_retire_growing_native_state_history=True,
            modular_leaf_is_NOT_automatically_a_forward_circuit_or_end_to_end_factorization_encoding=True),
        verification=dict(native_coordinate_and_admission_tests_passed=24,local_final_catalog_tests_passed=15,
            broad_local_tests_initially_33_pass_9_skip_1_fail_then_stale_summary_fixed=True),
        resources=dict(server='157.181.172.78',forbidden_server80_never_used=True,
            hard_memory_all_simultaneous_caps_bytes_at_most=92*2**30,host_half_RAM_bytes=134909212672,
            maximum_affinity_CPUs=32,host_CPUs=128,campaign_swap_bytes=0,
            peak_observed_cgroup_bytes=max(d['peak_cgroup_bytes'] for d in summaries.values()),
            minimum_host_available_bytes=min(d['minimum_system_available_bytes'] for d in summaries.values()),
            raw_684_stale_running_summary_preserved_as_evidence=True,
            recorded_nonzero_job_returns={k:v for k,v in faults.items() if v},
            known_687_numeric_status_control_fixed_and_rerun_in689=True),
        next_priority='Use port-aware coordinate/relational rewrites, counting left-only/right-only/shared states separately. The new five-state root removes a COPY port but leaves25 native states: a uniform linear family still requires replacing/retiring the growing history. Do not repeat the1466 exactly excluded inherited teachers. Seek a weight/lineage-defined bounded-size rule across widths, allowing new representatives; prove its semantic invariant and assembled coefficient/edge budget before calling it a compiler.',
        seconds=time.monotonic()-started)
    atomic_json(output,report)
    text=('PORT-SAVING COMPILER PROGRESS -- 2026-10-24\n\n'
        'Published8192,k1:41variables,0aux,maxQ27,215nonzero coefficients,175couplers,L1=1242.\n'
        'max|h|=0.25,max|J|=6,maxdegree24. NO hardware embedding or annealing-success claim.\n'
        'Previous42/Q16 and44/Q6 remain archived as coefficient alternatives.\n'
        'All4096unitpairs,full residue interfaces,COPY and offset ports independently verified.\n'
        'Two complete native integer cube orders:33,554,432assignments each.\n'
        'Main JSON/TXT updated. Strict maxQ2 and shared JSON unchanged;strict TXT comparison refreshed.\n\n'
        'NEW CONSTRUCTIVE MOVE\n'
        'T=z0+z6-z9-z16+z19 is Boolean on every source zero. Replace z9 by T.\n'
        'This makes one shared state right-only:one COPY port saved,NO native state removed.\n'
        'Q transfer uses an integer-affine substitution plus a nonnegative integer-domain repair.\n'
        'No coefficient solver. Analytic weight17 givesQ38;exact finite weight10 givesQ27.\n'
        'The separate LP polish producedQ113:valid but worse,NOT promoted.\n\n'
        'RESTRICTED GRAMMAR CLOSED\n'
        'All1466 state-retiring geometries from43660old-root pairs have exact integer\n'
        'fixed-teacher exclusions,replayed here. These are NOT global radix impossibility results.\n'
        'The bounded Phase-I/simplex path resolved the bulk in6.2minutes,not endless timeouts.\n'
        'Do not repeat these teachers. ANY representative changes remain logically open.\n\n'
        'LINEAR COMPILER:STILL OPEN\n'
        'r=log2(modulus). A uniform V(r+1)<=V(r)+6 lift from13would giveV(r)<=6r-37.\n'
        'Finite points do not prove this. Bound every assembled coefficient and NET edge increment\n'
        'separately. This saving does NOT remove the growing native history.\n'
        'A modular inverse leaf is not automatically a forward multiplication circuit or a\n'
        'complete factoring encoding;retain semantic/range interfaces.\n\n'
        'Only.78 used. At most32/128CPUs;hard simultaneous caps<=92GiB<half hostRAM;swap0.\n'
        f'Peak sampled campaignRAM={report["resources"]["peak_observed_cgroup_bytes"]}bytes.\n'
        'Goal remains ACTIVE. No uniform sparse linear maxQ2 compiler has been proved.\n')
    # Generated closeout text, not a manually authored code/source rewrite.
    output.with_suffix('.txt').write_text(text,encoding='utf-8',newline='\n')
    print(dict(replayed=len(replays),published=cache_entry_score(cache[8192,1,False]),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog-snapshot',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.catalog_snapshot,a.output)
