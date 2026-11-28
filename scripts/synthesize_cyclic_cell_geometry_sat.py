"""SAT arithmetic master with the same unrestricted real-QUBO LP oracle."""
import time
import numpy as np
from compiler.cnf_cyclic_zero_master import build_master,zero_rule_clauses,decode_model,cnf_digest
from compiler.quadratic_zero_implications import rule_from_identity,rule_key
from compiler.decoder_spectator_quotient import lift_candidate
from scripts.synthesize_joint_cyclic_inverse_cell import problem,selected_chart,normalized_parent_seed
from scripts.synthesize_cyclic_cell_geometry_benders import initial_rules
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates
from scripts.probe_small_chart_cube_sat_lp import optimize_until_resolved
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict,verify_rup_proof


def solve_geometry_sat(parent,digits,env,*,seconds=60,fixed_weights=None,seed_parent=False,
        geometry_bank=None,cube_limit=512,maximum_iterations=10000):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120:raise ValueError('bounded geometry-SAT budget required')
    started=time.monotonic();deadline=started+seconds;p=problem(parent,digits);a=p['input_variables'];n=a+digits
    _,F=features(range(1<<n),n);F=F.astype(np.int64);initial,bank_ref=initial_rules(n,geometry_bank,cube_limit)
    cnf,ids=build_master(a,digits,p['order'],p['residual'],fixed_weights,encoding_version=2)
    arithmetic_digest=cnf_digest(cnf.clauses);bootstrap=list(cnf.clauses)
    for rule in initial:bootstrap.extend(zero_rule_clauses(ids,rule))
    seen={rule_key(r)for r in initial};learned=[];candidate=None;chosen=None;care=[];lines=[];iterations=0
    sat_seconds=lp_seconds=certificate_seconds=0.;reason='deadline';status='unresolved_or_numeric_negative_NOT_portable_infeasibility'
    with Solver(name='g4',bootstrap_with=bootstrap,with_proof=True)as master:
        if seed_parent:
            seed=normalized_parent_seed(parent,p);wanted=set(np.flatnonzero(F@np.asarray(seed['coefficients'])==0))
            master.set_phases([v if w in wanted else-v for w,v in enumerate(ids['zero'])])
        while time.monotonic()<deadline and iterations<maximum_iterations:
            t=time.monotonic();master.conf_budget(10000);answer=master.solve_limited();sat_seconds+=time.monotonic()-t
            if answer is None:continue
            if answer is False:
                lines=master.get_proof()or[]
                if not lines or lines[-1].strip()!='0':lines.append('0')
                all_clauses=bootstrap+[c for r in learned for c in zero_rule_clauses(ids,r)]
                try:verify_rup_proof(all_clauses,lines)
                except ValueError:reason='SAT_UNSAT_without_portable_RUP_NOT_a_proof';break
                status='exact_infeasible_within_joint_cyclic_decoder_grammar';reason='exact_arithmetic_CNF_and_zero_geometry_RUP';break
            readout,care=decode_model(master.get_model(),ids);selected=np.asarray(care,dtype=np.int64)
            bounds=np.ones(len(F),dtype=np.int64);bounds[selected]=0
            # Independent literal arithmetic check before using any SAT word.
            b=(np.arange(len(F))[:,None]>>np.arange(n))&1
            labels=readout['base']+b[:,:a]@np.asarray(readout['shears'])+b[:,a:]@np.asarray(readout['weights'])
            h=np.asarray(p['residual'])[np.arange(len(F))&((1<<a)-1)]
            if np.any((labels[selected]-h[selected])%p['order']):raise ValueError('CNF master arithmetic failed independent replay')
            with gp.Model('SAT_selected_zero_set_unbounded_quadratic_LP',env=env)as theory:
                theory.Params.Threads=1;theory.Params.Method=1;theory.Params.SoftMemLimit=.8;theory.Params.OutputFlag=0
                theory.Params.FeasibilityTol=1e-9;theory.Params.InfUnbdInfo=1;theory.Params.DualReductions=0
                q=theory.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
                gap=theory.addMConstr(F.astype(float),q,'>',bounds.astype(float))
                eq=theory.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(selected)));theory.setObjective(0)
                t=time.monotonic();optimize_until_resolved(theory,deadline);lp_seconds+=time.monotonic()-t;iterations+=1
                if theory.Status==gp.GRB.INFEASIBLE:
                    t=time.monotonic();proof=recover_farkas_conflict(F,bounds,F,selected,gap.FarkasDual,eq.FarkasDual,
                        kernel_support_limit=128,kernel_feature_limit=128)
                    if proof is None:reason='unrecovered_numeric_ray_NOT_a_cut';break
                    rule=rule_from_identity(F,proof);certificate_seconds+=time.monotonic()-t;key=rule_key(rule)
                    if key in seen:raise AssertionError('SAT word violates an installed exact zero implication')
                    seen.add(key);learned.append(rule)
                    for clause in zero_rule_clauses(ids,rule):master.add_clause(clause)
                elif theory.SolCount:
                    chart=selected_chart(parent,p,readout['weights'],readout['shears'],readout['base'])
                    axes=[p['kept'].index(i)for i in p['spectators']]
                    for values in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=4096):
                        energy=F@np.asarray(values,dtype=np.int64)
                        if np.any(energy<bounds)or np.any(energy[selected]):continue
                        try:candidate=lift_candidate(chart,list(values),axes)
                        except ValueError:continue
                        chosen=readout;break
                    status='independently_integer_verified_joint_inverse_cell'if candidate is not None else status
                    reason='integer_verified'if candidate is not None else'continuous_positive_without_integer_recovery';break
                else:reason='unresolved_theory_LP_NOT_infeasibility';break
        else:reason='iteration_budget'if iterations>=maximum_iterations else'deadline'
    return dict(status=status,problem=p,candidate=candidate,chosen_readout=chosen,reduced_selected_zero_words=care,
        fixed_weights=fixed_weights,normalized_verified_parent_seed_supplied=seed_parent,engine='geometry_sat',
        geometry_bank=bank_ref,initial_axis_cube_limit=cube_limit,initial_rules=len(initial),learned_zero_implications=learned,
        arithmetic_CNF_encoding_version=2,arithmetic_CNF_sha256=arithmetic_digest,arithmetic_CNF_variables=cnf.variables,arithmetic_CNF_clauses=len(cnf.clauses),
        master_SAT_RUP_lines=lines,LPs_solved=iterations,master_seconds=sat_seconds,LP_seconds=lp_seconds,
        certificate_seconds=certificate_seconds,stop_reason=reason,runtime=time.monotonic()-started,seconds=time.monotonic()-started,
        coefficient_cap_before_feasibility=False,semantic_rows_may_have_multiple_correct_zeros=True,
        master_has_no_QUBO_coefficients=True,SAT_auxiliaries_are_NOT_QUBO_variables=True)
