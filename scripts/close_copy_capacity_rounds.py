"""Save exact capacity/label-pruning evidence without claiming a new leaf."""
from pathlib import Path
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.close_compact_graph_frontier_rounds import terminal_resource,digest
from scripts.replay_frontier_dual_face import replay_data
from scripts.analyze_copy_capacity import copy_moments
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache


BASE=ROOT/'research_results/compact_campaign_20261001'


def run():
    main_rounds=(417,418,419,420,421,423,424,425,426)
    controls=tuple(range(417,429))
    resources=[terminal_resource(BASE/f'round{r}'/'campaign_summary.json') for r in main_rounds]
    resources += [terminal_resource(BASE/f'round{r}_controls'/'campaign_summary.json') for r in controls]
    if not all(r['all_jobs_exited_zero'] for r in resources):raise ValueError('failed jobs remain; do not publish a clean closeout')
    capacity=json.loads((BASE/'round426/copy_capacity.json').read_text())
    source_replays=[replay_data(t) for t in capacity['source_trades']]
    digit_replays={name:replay_data(json.loads((BASE/'round425'/f'{name}_digits.json').read_text())) for name in ('state8','state18')}
    original_replay=replay_data(json.loads((BASE/'round419/two_hop4096.json').read_text()))
    # Re-evaluate every recorded placement, using independently replayed
    # source identities; a necessary capacity condition is not sufficiency.
    for row in capacity['census']:
        placements={tuple(a['axes']):True for a in row['not_excluded_by_trade_library']}
        placements.update({tuple(a['axes']):False for a in row['exactly_excluded_placements']})
        for axes,reported_possible in placements.items():
            fixed={};possible=True
            for trade in capacity['source_trades']:
                proof=trade['integer_certificate'];moment=copy_moments(proof['full_weighted_coefficients'],30,20,axes)
                norm=sum(map(abs,moment));rhs=proof['rhs']
                if rhs>2*norm:possible=False;break
                if norm and rhs==2*norm:
                    for i,v in enumerate(moment):
                        if not v:continue
                        value=2 if v>0 else -2
                        if i in fixed and fixed[i]!=value:possible=False
                        fixed[i]=value
            if possible!=reported_possible:raise AssertionError('COPY capacity census failed replay')
    paths=[ROOT/'sat_qubo/data'/name for name in ('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    hashes={p.relative_to(ROOT).as_posix():digest(p) for p in paths}
    previous=json.loads((BASE/'round411_415_progress.json').read_text())['current_catalog_hashes']
    if hashes!=previous:raise ValueError('catalog changed outside this round; inspect before recording unchanged state')
    main=load_modular_cache(paths[0]);strict=load_modular_cache(paths[1])
    frontier=[dict(modulus=m,main_score=cache_entry_score(main[(m,1,False)]) if (m,1,False) in main else None,
        strict_maxQ2_score=cache_entry_score(strict[(m,1,False)]) if (m,1,False) in strict else None)
        for m in (512,1024,2048,4096,8192)]
    diagnostics=[]
    for r,names in ((417,('source4096','two_hop4096')),(420,('paired_A4096','paired_B4096','swap4096','shear4096')),
        (421,('state8_4096','state18_4096')),(423,('triangle18_4096','both_4096')),
        (424,('face_Q4_4096',)),(426,('controller2_state18','state8_state15'))):
        for name in names:
            path=BASE/f'round{r}'/(name+'.json');d=json.loads(path.read_text())
            diagnostics.append(dict(source=path.relative_to(ROOT).as_posix(),sha256=digest(path),
                status=d['status'],stop_reason=d['stop_reason'],actual_disjoint_variables=d.get('actual_disjoint_variables'),
                best_score=d.get('best_score'),new_catalog_certificate=False))
    report=dict(format='cryptoqubo.exact-copy-capacity-closeout.v1',goal_status='active',
        new_catalog_entries=0,catalog_changes=0,catalog_hashes_unchanged=True,current_catalog_hashes=hashes,
        frontier=frontier,original_full_support_scalar_proof=original_replay,
        source_trade_scalar_replays=source_replays,all_digit_scalar_replays=digit_replays,
        copy_capacity_census_replayed=True,copy_capacity_counts=[dict(extra_digits=r['extra_digits'],
            total=r['possible_placements'],not_excluded=[a['axes'] for a in r['not_excluded_by_trade_library']]) for r in capacity['census']],
        capacity_is_necessary_not_sufficient=True,diagnostics=diagnostics,
        bit_vector_probe=json.loads((BASE/'round418/bv_probe.json').read_text()),
        resources=resources,maximum_sampled_individual_campaign_RAM_bytes=max(r['peak_memory_bytes'] for r in resources),
        minimum_system_available_bytes=min(r['minimum_system_available_bytes'] for r in resources),
        all_terminal_results_and_logs_retrieved=True,forbidden_server_used=False,
        uniform_linear_sparse_Q2_compiler_proved=False,overall_goal_achieved=False,
        next_priority='Return to compactness: replace/merge collective exposed states instead of adding more COPY ports to the same teacher. Use exact trades involving core ports2,8,15,18,22 to select multi-output windows. Check earlier parity-merge attempts before repeating them. Other radix teachers and representative choices remain open;none of these conditional negative results disproves a linear family. Preserve unbounded feasibility first and exact full certificates before catalog promotion.')
    report_path=BASE/'round417_426_progress.json';text_path=report_path.with_suffix('.txt');atomic_json(report_path,report)
    lines=['Goal ACTIVE. No new catalog leaf in rounds417-426; catalog JSON hashes unchanged.',
        '4096 remains36 variables,maxQ6;strict maxQ2 frontier remains2048 at32 variables,153NNZ.',
        'Exact fixed-source-teacher trades (zero-based active-core ports):',
        '  q[8,18]>=4; q[15,18]<=-4; q[2,8]+q[8,22]>=6.',
        'These identities hold for unit invalid-energy gap1,not for every possible teacher/radix.',
        'Exact label cuts:all4094 admissible split weights ruled out for each one-copy endpoint;independent direct decoder sums replayed.',
        'Exact LEFT-COPY capacity census:0/20 one-copy placements survive;3/210 two-copy placements survive necessary bounds.',
        'Surviving placements:(2,18),(8,15),(8,18). All3 were screened at added digit weights2 and had numeric lower bounds>2;not a global impossibility result.',
        'Uniform local decoder involutions and COPY-split proofs are implemented;they do not imply uniform quadratic separability.',
        'No overall6r-C bound or sparse linear maxQ2 compiler proved.',
        'All experiments terminal,artifacts local,.78only;hard RAM8GiB max per campaign,swap0,CPU4 max per campaign;all memory events zero.',
        report['next_priority']]
    text_path.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    ledger_path=BASE/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(goal_status='active',latest_verified_progress_artifact=report_path.name,latest_verified_progress_text=text_path.name,
        current_main_JSON_SHA256=digest(paths[0]),current_maxQ2_JSON_SHA256=digest(paths[1]),
        current_strict_maxQ2_JSON_SHA256=digest(paths[1]),current_shared_decoder_JSON_SHA256=digest(paths[2]),
        latest_exact_COPY_capacity_artifact='round426/copy_capacity.json',latest_exact_COPY_capacity_notes='round426/copy_capacity_notes.txt',
        round417_to426_closeout=dict(report=report_path.name,new_catalog_entries=0,
            exact_all_digit_pruning=True,capacity_census_replayed=True,all_owned_jobs_terminal=True,
            maximum_sampled_campaign_RAM=report['maximum_sampled_individual_campaign_RAM_bytes'],
            uniform_linear_compiler_proved=False),next_evidence_based_routes=report['next_priority'])
    atomic_json(ledger_path,ledger)
    print(dict(report=report_path.relative_to(ROOT).as_posix(),catalog_changes=0,
        exact_copy_capacity_counts=report['copy_capacity_counts'],
        maximum_sampled_campaign_RAM=report['maximum_sampled_individual_campaign_RAM_bytes']),flush=True)
    return report


if __name__=='__main__':run()
