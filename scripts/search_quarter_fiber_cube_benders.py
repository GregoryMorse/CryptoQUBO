"""ANY output representatives: exact cube/Farkas cuts before coefficient work.

The SAT master chooses independently within each complete local code fiber,
not a uniform table or pre-chosen one-bit context. A selected graph is NOT
accepted merely because it has no native cube. It needs unrestricted LP
feasibility, integer recovery, and an independent full restored-cube audit.
Every negative cut has a scalar integer replay; scoped UNSAT additionally
requires independently checked RUP. No coefficient cap precedes feasibility.
"""
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import (
    contracted_case,quarter_code_fibers,complete_arithmetic_fibers,find_parity_cube_obstruction,replay_farkas,search,
)
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def verify_cut(case, groups, variables, proof, clause):
    pool={w for g in groups for w in g}
    zero_words=tuple(w for w,_ in proof['zero_word_weights'])
    if any(w not in pool for w in zero_words):
        raise ValueError('cut uses a zero outside the complete allowed fiber pool')
    replay=replay_farkas(dict(case,selected=zero_words),proof)
    expected=sorted({-variables[w] for w in zero_words})
    if clause!=expected:
        raise ValueError('SAT clause does not match the exact zero-row obstruction')
    return replay


def verify_record(record):
    """Independent saved-certificate replay: no LP or search solver needed."""
    base=contracted_case(source=record['source'])
    order=record.get('state_group_order',4)
    if order==8:
        from scripts.eighth_state_geometry import eighth_code_fibers
        case,groups=eighth_code_fibers(base,tuple(record['digits']),affine_phase=record['phase'])
    elif order==4:
        case,groups=quarter_code_fibers(base,tuple(record['digits']),affine_phase=record['phase'])
    else:raise ValueError('unsupported state-window group order')
    if record.get('complete_arithmetic_fibers_released'):
        groups=complete_arithmetic_fibers(case)
    variables,clauses=selection_cnf(groups)
    for cut in record['exact_cuts']:
        verify_cut(case,groups,variables,cut['proof'],cut['clause'])
        clauses.append(cut['clause'])
    negative=record['status']=='exact_fixed_window_ANY_infeasible'
    if negative:
        verify_rup_proof(clauses,record['terminal_RUP'])
    positive=record.get('best_verified_shared_leaf')
    if positive:
        verify_shared_leaf(positive)
    return dict(exact_cuts_replayed=len(record['exact_cuts']),scoped_UNSAT_verified=negative,
                integer_positive_verified=bool(positive))


def seed_cuts(case,groups,variables,paths,digits,phase,state_group_order=4):
    """Reuse previous exact trades only after replaying them in THIS geometry."""
    result=[];seen=set()
    for path in paths:
        saved=json.loads(Path(path).read_text());kind=saved.get('format');proofs=[]
        if state_group_order!=4 and kind in ('cryptoqubo.complete-uniform-quarter-window-grammar.v1',
                                            'cryptoqubo.current4096-one-bit-context-quarter-codes.v1'):
            continue
        if kind=='cryptoqubo.complete-uniform-quarter-window-grammar.v1' and state_group_order==4:
            for row in saved['records']:
                if tuple(row['output_digits'])==tuple(digits) and row['affine_phase']==phase:
                    proof=row['cube_proof'] or row.get('coefficient_search',{}).get('exact_proof')
                    if proof:proofs.append(proof)
        elif kind=='cryptoqubo.current4096-one-bit-context-quarter-codes.v1' and state_group_order==4:
            if tuple(digits)==(1,1,2) and phase==0:
                for row in saved['records']:
                    proof=row['cube_proof'] or row.get('coefficient_search',{}).get('exact_proof')
                    if proof:proofs.append(proof)
        elif kind in ('cryptoqubo.quarter-fiber-exact-cube-benders.v1','cryptoqubo.eighth-fiber-exact-cube-benders.v1'):
            if (tuple(saved['digits'])==tuple(digits) and saved['phase']==phase and
                    saved.get('state_group_order',4)==state_group_order):
                proofs.extend(row['proof'] for row in saved['exact_cuts'])
        else:
            raise ValueError('unrecognized exact-trade seed report format')
        for proof in proofs:
            clause=sorted({-variables[w] for w,_ in proof['zero_word_weights']})
            key=tuple(clause)
            if key in seen:continue
            verify_cut(case,groups,variables,proof,clause)
            seen.add(key);result.append(dict(kind='seed_verified',proof=proof,clause=clause,origin=str(path)))
    return result


def exact_master_decision(clauses):
    """Never include exploratory exclusions in an infeasibility decision."""
    from pysat.solvers import Solver
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as rigorous:
        rigorous.conf_budget(20000);decision=rigorous.solve_limited()
        proof=(rigorous.get_proof() or [])+['0'] if decision is False else []
        if decision is False:
            verify_rup_proof(clauses,proof)
    return decision,proof


def run(source_report,output,digits,phase=0,seconds=180,maximum_iterations=20000,seed_reports=(),
        all_arithmetic_codes=False,explore_numeric_negative=False,exact_ray_kernel=False,state_group_order=4):
    from pysat.solvers import Solver
    if not 5 <= seconds <= 300 or not 1 <= maximum_iterations <= 20000:
        raise ValueError('finite SAT/cube/LP campaign limits required')
    started=time.monotonic()
    saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    if state_group_order==8:
        from scripts.eighth_state_geometry import eighth_code_fibers
        case,groups=eighth_code_fibers(base,tuple(digits),affine_phase=phase)
        all_arithmetic_codes=True
    elif state_group_order==4:
        case,groups=quarter_code_fibers(base,tuple(digits),affine_phase=phase)
    else:raise ValueError('supported state groups are4and8')
    if all_arithmetic_codes:
        groups=complete_arithmetic_fibers(case)
        case=dict(case,representative_rule='ANY_complete_arithmetic_fiber')
    variables,clauses=selection_cnf(groups)
    before=time.monotonic();learned=seed_cuts(case,groups,variables,seed_reports,digits,phase,state_group_order)
    seed_seconds=time.monotonic()-before
    seed_count=len(learned);terminal_RUP=[];best=None;last_trial=None
    deadline=started+seconds;status='unresolved';reason='deadline'
    iterations=0;LP_calls=0;cube_cuts=0;farkas_cuts=0;LP_seconds=0.;cube_seconds=0.;SAT_seconds=0.
    heuristic_exclusions=[]
    last_checkpoint=started
    def report():
        return dict(format=('cryptoqubo.eighth-fiber-exact-cube-benders.v1' if state_group_order==8 else
                            'cryptoqubo.quarter-fiber-exact-cube-benders.v1'),source=saved['source'],
                    state_group_order=state_group_order,
                    digits=tuple(digits),phase=phase,unit_groups=len(groups),pool_size=len(variables),
                    target_disjoint_variables=16+case['width'],status=status,stop_reason=reason,
                    iterations=iterations,LP_calls=LP_calls,exact_cube_cuts=cube_cuts,exact_Farkas_cuts=farkas_cuts,
                    seed_cuts_loaded=seed_count,
                    seed_replay_seconds=seed_seconds,
                    exact_cuts=learned,terminal_RUP=terminal_RUP,last_coefficient_trial=last_trial,
                    best_verified_shared_leaf=best,seconds=time.monotonic()-started,
                    LP_seconds=LP_seconds,cube_seconds=cube_seconds,SAT_seconds=SAT_seconds,
                    selectors_are_emitted_auxiliaries=False,public_catalog_mutated=False,
                    complete_arithmetic_fibers_released=all_arithmetic_codes,
                    exact_sparse_ray_kernel_enabled=exact_ray_kernel,
                    exploratory_numeric_negative_exclusions=heuristic_exclusions,
                    exploratory_exclusions_are_NOT_exact_cuts=True,
                    uniform_linear_recurrence_proved=False,global_all_radix_UNSAT_claimed=False,
                    scope=('All arithmetic representatives for this fixed decoder; ' if all_arithmetic_codes else
                           'All local output representatives for this fixed radix/phase and retained source states; ')+
                          'not all modular inverse encodings. Cube-free is NOT a positive certificate.')
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as master:
        for cut in learned:master.add_clause(cut['clause'])
        preferred=set(case['selected'])
        master.set_phases([v if w in preferred else -v for w,v in variables.items()])
        for iteration in range(maximum_iterations):
            if time.monotonic()>=deadline-5:
                break
            before=time.monotonic();master.conf_budget(20000);sat=master.solve_limited()
            SAT_seconds+=time.monotonic()-before
            if sat is None:
                continue
            if sat is False:
                # Incremental solvers may report root-level UNSAT without an
                # explicit final line. Propose empty, but still require the
                # independent checker to derive it by unit propagation.
                rigorous_clauses=clauses+[r['clause'] for r in learned]
                if heuristic_exclusions:
                    rigorous_decision,terminal_RUP=exact_master_decision(rigorous_clauses)
                    if rigorous_decision is not False:
                        reason='exploratory_exclusions_exhausted_NOT_proven_UNSAT';break
                else:
                    terminal_RUP=(master.get_proof() or [])+['0']
                    verify_rup_proof(rigorous_clauses,terminal_RUP)
                status='exact_fixed_window_ANY_infeasible';reason='SAT_UNSAT_with_verified_RUP';break
            positives={v for v in master.get_model() if v>0};chosen=[]
            for group in groups:
                selected=[w for w in group if variables[w] in positives]
                if len(selected)!=1:
                    raise AssertionError('SAT master did not select exactly one representative per fiber')
                chosen.append(selected[0])
            selected_case=dict(case,selected=tuple(sorted(chosen)));iterations+=1
            before=time.monotonic();proof=find_parity_cube_obstruction(selected_case)
            cube_seconds+=time.monotonic()-before;kind='native_cube'
            if proof is None:
                LP_calls+=1;before=time.monotonic()
                last_trial=search(selected_case,min(10.,max(.05,deadline-time.monotonic()-3)),
                                  exact_ray_kernel=exact_ray_kernel)
                LP_seconds+=time.monotonic()-before
                if last_trial['verified_shared_leaf']:
                    best=last_trial['verified_shared_leaf'];status='verified_smaller_shared_leaf';reason='verified_integer_positive';break
                proof=last_trial['exact_proof'];kind='Farkas'
                if proof is None:
                    stages=last_trial['stages']
                    numeric_infeasible=(bool(stages) and stages[-1]['status']==3 and
                                        stages[-1].get('unbounded_confirmation_status',3)==3)
                    if explore_numeric_negative and numeric_infeasible:
                        # A practical branch exclusion, deliberately NOT a
                        # logical learned clause and never used in UNSAT proof.
                        exclusion=sorted(-variables[w] for w in chosen)
                        heuristic_exclusions.append(dict(selected_words=sorted(chosen),
                                                         clause=exclusion,numeric_trial=last_trial))
                        master.add_clause(exclusion)
                        if len(heuristic_exclusions)%8==0:
                            atomic_json(output,report())
                            print(dict(iterations=iterations,LP_calls=LP_calls,unproved_exploratory_exclusions=len(heuristic_exclusions),
                                       seconds=time.monotonic()-started),flush=True)
                        continue
                    reason='coefficient_search_unresolved_without_exact_cut';break
            clause=sorted({-variables[w] for w,_ in proof['zero_word_weights']})
            verify_cut(case,groups,variables,proof,clause)
            master.add_clause(clause);learned.append(dict(kind=kind,proof=proof,clause=clause))
            if kind=='native_cube':cube_cuts+=1
            else:farkas_cuts+=1
            if len(learned)%128==0 or time.monotonic()-last_checkpoint>5:
                atomic_json(output,report())
                last_checkpoint=time.monotonic()
                print(dict(iterations=iterations,cube_cuts=cube_cuts,Farkas_cuts=farkas_cuts,
                           LP_calls=LP_calls,seconds=time.monotonic()-started),flush=True)
        else:
            reason='finite_iteration_limit'
    result=report();atomic_json(output,result)
    print({k:result[k] for k in ('status','stop_reason','iterations','exact_cube_cuts','exact_Farkas_cuts','LP_calls','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-report',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--digits',required=True);p.add_argument('--phase',type=int,default=0)
    p.add_argument('--seed-report',type=Path,action='append',default=[])
    p.add_argument('--all-arithmetic-codes',action='store_true')
    p.add_argument('--explore-numeric-negative',action='store_true')
    p.add_argument('--exact-ray-kernel',action='store_true')
    p.add_argument('--state-group-order',type=int,choices=(4,8),default=4)
    p.add_argument('--seconds',type=float,default=180);a=p.parse_args()
    run(a.source_report,a.output,tuple(map(int,a.digits.split(','))),a.phase,a.seconds,
        seed_reports=a.seed_report,all_arithmetic_codes=a.all_arithmetic_codes,
        explore_numeric_negative=a.explore_numeric_negative,exact_ray_kernel=a.exact_ray_kernel,
        state_group_order=a.state_group_order)
