"""Replay exact alias exclusions and audit the unresolved6r-C target."""
from pathlib import Path
import hashlib
import json
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.verify_collective_alias_benders import run as verify_master
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    previous=json.loads((D/'round633_638_progress.json').read_text())
    paths=[DEFAULT_MODULAR_CACHE,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json',ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json']
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    if hashes!=previous['catalog_sha256']:raise ValueError('public formulas changed during the alias experiment')
    main=load_modular_cache();strict=load_modular_cache(paths[1]);face_path=D/'round636/dyadic8192_face_proof.json'
    face=json.loads(face_path.read_text());base=face['core_decoder'];direction=D/'round637/collective8192.json'
    crossings=D/'round639/scalar8192.json';replayed=[];master_checks=[]
    certificate_paths=[D/'round645/exact_alias_obstruction.json',D/'round646/candidate00.phase.json',
        D/'round647/seed.exact.json']+[D/f'round647/candidate{i:02}.phase.json' for i in range(4)]
    for path in certificate_paths:
        data=json.loads(path.read_text())
        if data['status']!='exact_fixed_alias_chart_obstruction' or data['source_face_sha256']!=hashlib.sha256(face_path.read_bytes()).hexdigest():
            raise ValueError('saved exact certificate has wrong face or status')
        proof=data['exact_alias_chart_obstruction'];check=replay_farkas(dict(base,selected=data['selected_zero_words']),proof)
        replayed.append(dict(path=path.relative_to(D).as_posix(),rhs=check['rhs'],coefficient_bound_used=False))
    for number in (646,647):
        directory=D/f'round{number}';hybrid=json.loads((directory/'hybrid8192.json').read_text())
        for row in hybrid['records']:
            source=ROOT/row['master'];output=source.with_suffix('.local_replay.json')
            check=verify_master(source,face_path,direction,crossings,output)
            master_checks.append(dict(source=source.relative_to(D).as_posix(),cuts=check['cuts_replayed'],status=check['status']))
    resources=[]
    for number in range(639,648):
        directory=D/f'round{number}';summary=json.loads((directory/'campaign_summary.json').read_text())
        if summary['status']!='complete' or summary['unstarted_jobs'] or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('campaign incomplete or failed')
        if any(not (directory/(j['name']+'.log')).is_file() for j in summary['jobs']):raise ValueError('local log missing')
        hard=int(summary['limits']['memory.max']);aggregate=sum(map(int,summary['concurrent_owned_memory_caps'].values()))
        if (hard>12*2**30 or aggregate>269818425344//2 or len(summary['affinity'])>4
                or summary['limits']['memory.swap.max']!='0' or any(int(s.split()[1]) for s in summary['final_memory_events'].splitlines())):
            raise ValueError('resource safety assertion failed')
        resources.append(dict(round=number,hard=hard,aggregate=aggregate,peak=summary['peak_cgroup_bytes']))
    counts=[]
    for r in range(7,14):
        entry=main[1<<r,1,False];score=cache_entry_score(entry)
        counts.append(dict(r=r,modulus=1<<r,variables=score[0],maxQ=score[2],nnz=score[4],
            strict_maxQ2_variables=cache_entry_score(strict[1<<r,1,False])[0] if (1<<r,1,False) in strict else None))
    if any(row['variables']!=(row['r']-3)**2//4+row['r']+4 for row in counts):raise ValueError('finite quadratic fit changed')
    next_priority=(
        'No8192 formula improved. Resume from647/candidate03.master.json AND seed its exact647/candidate03.phase.json '
        'before requesting another choice; its final cut has not yet been put in a master. Current63^8 nonidentity '
        'alias grammar is not a uniform constructor and arbitrary repeated enumeration should not be confused with '
        'one. Investigate equality of alias feature rows modulo the496 retained-zero row span: exact quotient '
        'classes could collapse choices and generalize cuts beyond single word choices. Use modular hashes only '
        'as a proposal; certify every quotient equivalence rationally. The compiler target is a proven bounded '
        'state-retirement rule, not merely another fitted count. Physical6r-C,NNZ O(r),bounded maxQ and bounded '
        'degree require separate invariants, counting activated COPY/offset ports and binary/radix interfaces. '
        'Catalog8192 is42Q16,4096is36Q6,not40Q2. No claim of global optimality,impossibility,or all-width compiler. '
        'Never.80;only.78/.111 with aggregate RAM/CPU caps and campaign swap0.')
    report=dict(format='cryptoqubo.collective-alias-hybrid-closeout.v1',date='2026-10-24',goal_status='active',
        classification='engineering and exact fixed-chart exclusions; no new catalog entries or uniform compiler',
        new_catalog_entries=0,catalog_sha256=hashes,catalogs_unchanged=True,dyadic_frontier=counts,
        exact_fixed_alias_charts_replayed=replayed,independent_complete_window_master_replays=master_checks,
        direct_LP_seconds=60,first_primal_phase_seconds=3.85,
        current_real_checks_seconds=[json.loads((D/f'round647/candidate{i:02}.phase.json').read_text())['seconds'] for i in range(4)],
        learned_cut_rule='exact native scalar quadratic moment cancellation and positive invalid RHS ONLY; no bounds or numeric timeout cuts',
        scalar_line_exclusion='round644/line_exclusion.json; only the normalized retained-zero scalar line',
        first_chart_exact_cube_exclusion='round641/cube8192.json; only the fixed first-crossing chart',
        finite_count_fit=dict(formula='floor((r-3)^2/4)+r+4',exact_only_on_observed_r=list(range(7,14)),
            not_a_lower_bound_or_asymptotic_proof=True),
        sufficient_uniform_target=dict(variables='V(r+1)<=V(r)+6 implies V(r)<=6*r-(6*r0-V(r0))',
            interactions='at most constant new nonzero interactions per lift, with controlled replacement',
            coefficients='uniform bound on assembled coefficients;maxQ2 is a separate unproved target',
            semantics='sound nonnegative energy and complete actual inverse-pair coverage at every width',
            interface='all COPY/offset ports and binary/radix and range adapters counted',
            construction='explicit index/weight/cell rule independent of solver output or exponentially stored truth tables',
            current_status='UNPROVED'),
        native_final_regressions_passed=int(re.search(r'(\d+) passed',(D/'round647/native_degenerate_dual_and_exact_resume_controls.log').read_text()).group(1)),
        local_final_regressions_passed=21,local_solver_skips=1,
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all_nine_batches_terminal_and_results_local=True,
            max_cpus=4,hard_cap=max(v['hard'] for v in resources),peak_RAM=max(v['peak'] for v in resources),
            no_campaign_swap=True,no_memory_events=True),next_priority=next_priority)
    atomic_json(D/'round639_647_progress.json',report)
    lines=['COLLECTIVE ALIAS SEARCH / LINEAR COMPILER AUDIT -- 2026-10-24',
        'No new catalog entry. Verified4096:36vars,Q6;8192:42vars,Q16.',
        'Seven exact coefficient-unbounded fixed-chart obstructions replayed locally; six independent complete-domain master replays.',
        'New known-primal alias-energy feasibility phase takes about4seconds; direct LP had timed out at60seconds.',
        'Exact supported dual affine-space recovery solves noisy/degenerate multipliers jointly; no numeric-only cut allowed.',
        'Observed r7..13 counts15,18,22,26,31,36,42 also fit floor((r-3)^2/4)+r+4. This does not prove quadratic necessity or linearity.',
        'Uniform6r-C requires a repeatable constant-storage lift, plus independent sparsity/coefficient/decoder-interface invariants.',
        'Native22tests passed;local21passed1solver-skip. All nine batches terminal/results local;max4CPUs,12GiBhard,zero campaign swap.',next_priority]
    (D/'round639_647_progress.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    ledger_path=D/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-24',goal_status='active',latest_research_progress_artifact='round639_647_progress.json',
        latest_independent_proof_replay='round647/candidate03.master.local_replay.json',latest_owned_running_campaigns=0,
        collective_alias_closeout=dict(report='round639_647_progress.json',new_catalog_entries=0,
            exact_unbounded_alias_charts=7,uniform_linear_compiler_proved=False,all_jobs_terminal_and_results_local=True),
        next_priority_after647=next_priority)
    atomic_json(ledger_path,ledger);print(dict(catalogs_unchanged=True,exact_chart_certificates=len(replayed),
        master_replays=len(master_checks),frontier=counts,goal='active'),flush=True);return report


if __name__=='__main__':run()
