"""Close finite graph/frontier rounds with exact proof replay and live facts.

This never marks the overall research goal complete and never promotes a
candidate. Catalog changes require the separate full integer audit publisher.
"""
from pathlib import Path
from fractions import Fraction
import hashlib
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_supported_offset_inverse_leaf import support_columns
from scripts.certify_supported_offset_obstruction import integer_obstruction
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache

BASE=ROOT/'research_results/compact_campaign_20261001'


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def replay_obstruction(path):
    saved=json.loads(path.read_text());proof=saved['integer_certificate']
    if saved['status']!='exact_restricted_obstruction_verified' or proof is None:
        raise ValueError('an exact restricted integer proof is required')
    case=offset_geometry(2048,extra_coordinates='first');n=case['width']
    columns=support_columns(case,saved['graph_family'])
    if tuple(saved['graph_columns'])!=columns or tuple(saved['seed_core_coefficients'])!=tuple(case['seed']):
        raise ValueError('exact teacher chart or supported graph changed')
    if tuple(saved['teacher_zero_words'])!=tuple(case['selected']):
        raise ValueError('retained unit witnesses changed')
    # Independent scalar feature/arithmetic evaluator, not the search row
    # generator. Only a few sparse rows are needed for these certificates.
    def direct(words):
        matrix=[];bounds=[]
        for word in words:
            if type(word) is not int or not 0<=word<1<<n:raise ValueError('bounded integer cube words required')
            bits=tuple(word>>i&1 for i in range(n))
            vector=(*bits,*(bits[i]*bits[j] for i in range(n) for j in range(i+1,n)),1)
            matrix.append(tuple(vector[i] for i in columns))
            left=(case['left_offset']+sum(int(v)*b for v,b in zip(case['left_weights'],bits)))%case['modulus']
            right=(case['right_offset']+sum(int(v)*b for v,b in zip(case['right_weights'],bits)))%case['modulus']
            bounds.append(int(left*right%case['modulus']!=1))
        return np.asarray(matrix,dtype=np.int64).reshape(len(words),len(columns)),bounds
    iw,il=zip(*proof['inequality_word_weights'])
    zw,zm=zip(*proof['zero_word_weights']) if proof['zero_word_weights'] else ((),())
    if not set(zw)<=set(case['selected']):raise ValueError('unjustified zero-equality witness')
    F,b=direct(iw);Z,zero_labels=direct(zw)
    if any(zero_labels):raise AssertionError('a teacher equality has invalid arithmetic semantics')
    checked=integer_obstruction(F,b,Z,il,zm,cap=saved['coefficient_cap'])
    if checked['strict_integer_gap']<=0 or any(checked[k]!=tuple(proof[k]) if k=='weighted_coefficients' else checked[k]!=proof[k] for k in checked):
        raise AssertionError('strict integer proof failed independent scalar replay')
    return dict(source=path.relative_to(ROOT).as_posix(),sha256=digest(path),
        graph_family=saved['graph_family'],free_coefficients=len(columns),
        independently_recomputed_scalar_rows=True,integer_gap=checked['strict_integer_gap'],
        maxQ_lower_bound=str(Fraction(checked['rhs'],checked['weighted_coefficient_l1'])),
        scope='Fixed supported graph AND fixed retained teacher witnesses only',
        all_radix_or_all_transversal_UNSAT=False)


def terminal_resource(path):
    s=json.loads(path.read_text())
    if (s['status'] not in ('complete','complete_with_failed_jobs','stopped_wall_limit') or
        'final_memory_events' not in s):raise ValueError('terminal finalized campaign required: '+str(path))
    if s['hostname'] not in ('dfe1.elte.hu','dfe2.elte.hu') or s['limits']['memory.swap.max']!='0':
        raise ValueError('authorized zero-swap campaign required')
    events=dict(line.split() for line in s['final_memory_events'].splitlines())
    if any(int(v) for v in events.values()):raise ValueError('unexpected memory-pressure or OOM event')
    return dict(source=path.relative_to(ROOT).as_posix(),status=s['status'],
        hard_memory_bytes=int(s['limits']['memory.max']),peak_memory_bytes=s['peak_cgroup_bytes'],
        minimum_system_available_bytes=s['minimum_system_available_bytes'],
        CPUs=len(s['affinity']),parallel=s['parallel'],swap_bytes=0,
        child_address_space_bytes=s['child_address_space_bytes'],all_memory_events_zero=True,
        all_jobs_exited_zero=all(j['returncode']==0 for j in s['jobs']),
        jobs=s['jobs'],elapsed_seconds=s['elapsed_seconds'])


def run():
    resources=[terminal_resource(BASE/f'round{r}{suffix}'/'campaign_summary.json')
        for r in range(411,416) for suffix in ('','_controls')]
    resources.append(terminal_resource(BASE/'round416_controls/campaign_summary.json'))
    proofs=[replay_obstruction(BASE/'round415'/f'{name}2048.json') for name in ('source','routed')]
    main_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    strict_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    shared_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    main=load_modular_cache(main_path);strict=load_modular_cache(strict_path)
    frontier=[]
    for m in (512,1024,2048,4096,8192):
        key=(m,1,False)
        frontier.append(dict(modulus=m,exponent=m.bit_length()-1,
            main_score=cache_entry_score(main[key]) if key in main else None,
            strict_maxQ2_score=cache_entry_score(strict[key]) if key in strict else None))
    summaries=[]
    for r in (411,414):
        path=BASE/f'round{r}'/'routed_COPY_progress.json'
        if path.exists():
            audit=json.loads(path.read_text());summaries.append(dict(source=path.relative_to(ROOT).as_posix(),
                main_changes=audit['main_catalog_changes'],strict_changes=audit['strict_maxQ2_catalog_changes'],
                exact_independent_integer_audits=audit['audits']))
    frontier_search=json.loads((BASE/'round414/offset4096.json').read_text())
    hashes={p.relative_to(ROOT).as_posix():digest(p) for p in (main_path,strict_path,shared_path)}
    report=dict(format='cryptoqubo.supported-graph-frontier-closeout.v1',goal_status='active',
        catalog_frontier=frontier,catalog_publications=summaries,current_catalog_hashes=hashes,
        exact_restricted_support_obstructions=proofs,resources=resources,
        maximum_sampled_individual_campaign_RAM_bytes=max(r['peak_memory_bytes'] for r in resources),
        all_terminal_results_retrieved=True,forbidden_server_used=False,
        frontier4096=dict(status=frontier_search['status'],stop_reason=frontier_search['stop_reason'],
            best_score=frontier_search['best_score'],iterations=frontier_search['LP_iterations'],
            master_rows=frontier_search['master_rows'],seconds=frontier_search['seconds'],
            experiment_result_not_necessarily_catalog_improvement=True),
        linear_sparse_maxQ2_compiler_proved=False,
        conditional_target=dict(parameter='r=log2(modulus)',base_exponent=11,base_Q2_variables=32,
            required_step='V(r+1)<=V(r)+6 AND E(r+1)<=E(r)+O(1), globally assembled maxQ<=2, exact inverse coverage',
            resulting_conditional_variable_bound='V(r)<=6r-34',
            solver_free_radix_and_coefficient_rule_required=True,proof_exists=False),
        next_priority='Find bounded-cost collective state replacement/lift; do not infer a family from fitted counts. Retain all offsets, prefer unbounded feasibility then integer recovery, persist learned cuts, and do not confuse fixed-teacher graph obstructions with global nonexistence.')
    report_path=BASE/'round411_415_progress.json';text_path=report_path.with_suffix('.txt')
    atomic_json(report_path,report)
    lines=['Verified graph/frontier progress; overall research goal ACTIVE.',
        '2048 strict maxQ2:32 variables,aux0,NNZ192 ->153,L1 242 ->204 (round411).',
        'Full positive replay:2^26 exact active assignments; high-COPY proof covers2^32 disjoint assignments and1024 inverse pairs.',
        'Exact restricted lower bounds:source support3;routed support28/13. Fixed teacher witnesses only; no all-radix claim.',
        'COPY router plus128 retained source-zero gauges per route does not reach Q2 (best Q3); not a uniform obstruction.',
        f'4096 finite search:{frontier_search["stop_reason"]};best experimental score{frontier_search["best_score"]};see catalog snapshot for accepted best.',
        'General6r-C sparse maxQ2 compiler NOT proved. Six new variables alone does not control edge growth or coefficient accumulation.',
        'Only.78 used;hard RAM8GiB per campaign,swap0,child AS3GiB,at most4 cores per campaign;all rounds terminal and retrieved.']
    text_path.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    ledger_path=BASE/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(goal_status='active',latest_verified_progress_artifact=report_path.name,
        latest_verified_progress_text=text_path.name,current_main_JSON_SHA256=digest(main_path),
        current_maxQ2_JSON_SHA256=digest(strict_path),current_strict_maxQ2_JSON_SHA256=digest(strict_path),
        current_shared_decoder_JSON_SHA256=digest(shared_path),round411_to415_closeout=report,
        next_evidence_based_routes=report['next_priority'],next_priority_after_routed_COPY=dict(
            first='Exact fixed-teacher source/routed support obstructions now proved;two-hop support reaches32-variable2048Q2 with153NNZ. This is a graph-template result,not a universal lower bound.',
            second=report['next_priority'],
            safety='Only.78/.111,never.80;finite hard aggregate RAM below half host capacity,zero campaign swap,child AS caps,CPU affinity,finite deadlines and quarter-host available-memory reserve.'))
    atomic_json(ledger_path,ledger)
    print(dict(report=report_path.relative_to(ROOT).as_posix(),frontier=frontier,
        exact_restricted_proofs=len(proofs),maximum_sampled_campaign_RAM=report['maximum_sampled_individual_campaign_RAM_bytes']),flush=True)
    return report


if __name__=='__main__':run()
