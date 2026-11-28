"""Joint affine-phase/ANY representative search with exact transferable cuts.

The quadratic feature matrix stays fixed as an affine high-lift phase changes;
only its 0/1 gap RHS changes. A checked Farkas identity therefore yields a
phase-independent clause if any positive multiplier hits a static invalid
row. Otherwise it yields one conditional clause per variable gap row.
These are exact consequences, not Sidon constraints or coefficient bounds.
SAT XOR-chain variables are computational only, not physical QUBO states.
"""
from __future__ import annotations
import argparse
from collections import deque
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_repeated_input_lift import make_case,required,accept
from scripts.refine_dyadic_partial_zero_faces import validate_seed
from scripts.search_dyadic_sat_lp_any import selection_cnf,coefficient_cone,recover_farkas_conflict,verify_farkas_conflict,verify_report,verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def xor_clauses(inputs,output,new_variable,definitions=None):
    """output literal equals XOR(inputs); output may be negated."""
    if not inputs:return [[-output]]
    if len(inputs)==1:return [[-inputs[0],output],[inputs[0],-output]]
    clauses=[];left=inputs[0]
    for i,right in enumerate(inputs[1:]):
        result=output if i==len(inputs)-2 else new_variable()
        if definitions is not None:definitions.append((left,right,result))
        clauses.extend([[-left,-right,-result],[-left,right,result],
                        [left,-right,result],[left,right,-result]])
        left=result
    return clauses


def phase_selection_cnf(case):
    g=case['g'];groups=list(case['groups'].values())
    variables,clauses=selection_cnf(groups);last=len(variables)
    def allocate():
        nonlocal last
        last+=1;return last
    phase=[allocate() for _ in range(g['phase_matrix'].shape[1])];definitions=[]
    residual=[allocate() for _ in range(len(g['carry']))]
    cached={1<<j:var for j,var in enumerate(phase)}
    def parity(mask):
        if mask in cached:return cached[mask]
        highest=1<<(mask.bit_length()-1)
        left=parity(mask^highest);right=cached[highest];output=allocate()
        clauses.extend(xor_clauses([left,right],output,allocate,definitions))
        cached[mask]=output;return output
    for i,row in enumerate(g['phase_matrix']):
        inputs=[phase[j] for j,value in enumerate(row) if value]
        output=residual[i] if not g['carry'][i] else -residual[i]
        if case.get('shared_XOR_prefixes') and inputs:
            mask=sum(1<<j for j,value in enumerate(row) if value)
            clauses.extend(xor_clauses([parity(mask)],output,allocate,definitions))
        else:clauses.extend(xor_clauses(inputs,output,allocate,definitions))
    invalid_literals={int(row):(residual[int(g['parent_rows'][row])]
        if not case['transition'][row] else -residual[int(g['parent_rows'][row])]) for row in variables}
    # Exactly one representative per group; each selected row must decode valid.
    clauses.extend([[-variables[row],-invalid_literals[row]] for row in variables])
    if last>4096:raise ValueError('master exceeds independently checked finite RUP bound')
    return dict(selectors=variables,clauses=clauses,phase_variables=phase,
        residual_variables=residual,invalid_literals=invalid_literals,variables=last,groups=groups,
        xor_definitions=definitions)


def balanced_phase_order(width,seed):
    """Visit every phase once, spreading early probes across all coordinates."""
    if len(seed)!=width or any(v not in (0,1) for v in seed):raise ValueError('Boolean aligned seed required')
    origin=sum(int(v)<<i for i,v in enumerate(seed))
    for i in range(1<<width):
        gray=i^(i>>1);reverse=sum(((gray>>j)&1)<<(width-1-j) for j in range(width))
        word=origin^reverse
        yield tuple((word>>j)&1 for j in range(width))


def complete_seed_hints(master,g,phase,selected):
    selected=set(map(int,selected))
    assignment={var:row in selected for row,var in master['selectors'].items()}
    assignment.update({var:bool(value) for var,value in zip(master['phase_variables'],phase)})
    residual=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(phase))%2
    assignment.update({var:bool(value) for var,value in zip(master['residual_variables'],residual)})
    def value(literal):return assignment[abs(literal)]==(literal>0)
    for left,right,output in master['xor_definitions']:
        result=value(left)^value(right);raw=result if output>0 else not result
        if abs(output) in assignment and assignment[abs(output)]!=raw:
            raise AssertionError('known phase disagrees with encoded XOR arithmetic')
        assignment[abs(output)]=raw
    if len(assignment)!=master['variables']:raise AssertionError('incomplete technology-chain SAT warmstart')
    if not all(any(value(literal) for literal in clause) for clause in master['clauses']):
        raise AssertionError('seed does not satisfy the phase/representative master')
    return [var if assigned else -var for var,assigned in sorted(assignment.items())]


def transferable_clauses(proof,selectors,invalid_literals,semantic_rows):
    """A^T lambda + E^T mu=0 implies no selected zeros if lambda.b>0.

    Static invalid rows always have RHS1. Semantic rows have RHS=their invalid
    literal, so one positive such RHS suffices independently of multiplier size.
    The caller must first verify the signed integer identity exactly.
    """
    base=[-selectors[row] for row in proof['zero_rows']]
    if any(row>=semantic_rows for row in proof['gap_rows']):return [base]
    return [base+[-literal] for literal in dict.fromkeys(invalid_literals[row] for row in proof['gap_rows'])]


def verify_transfer(case,master,proof):
    phase=tuple(proof['reference_phase']);g=case['g']
    if len(phase)!=len(master['phase_variables']) or any(type(v) is not int or v not in (0,1) for v in phase):
        raise ValueError('valid explicit reference phase required')
    matrix=np.vstack((g['matrix'],case['case']['reduced']['invalid_matrix'])).astype(np.int64)
    bounds=np.concatenate((required(case,phase),np.ones(len(matrix)-len(g['matrix']),dtype=np.int8)))
    contradiction=verify_farkas_conflict(matrix,bounds,g['matrix'],proof)
    if contradiction!=proof['strict_integer_contradiction']:raise ValueError('incorrect reference contradiction')
    clauses=transferable_clauses(proof,master['selectors'],master['invalid_literals'],len(g['matrix']))
    if clauses!=proof['learned_clauses']:raise ValueError('incorrect phase-general clauses')
    return clauses


def seed_transfers(parent,source,case,master,record,d,control):
    if record['new_digit_high_lift']!=d or record['control']!=control:
        raise ValueError('saved conflicts from a different arithmetic case')
    if record.get('format')=='cryptoqubo.joint-phase-SAT-LP-ANY.v1':
        verify_joint_report(parent,record)
        result=[]
        for old in record['exact_transferred_conflicts']:
            proof=dict(old)
            proof['learned_clauses']=transferable_clauses(proof,master['selectors'],master['invalid_literals'],len(case['g']['matrix']))
            verify_transfer(case,master,proof);proof['transferred_seed']=True;result.append(proof)
        return result
    verify_report(parent,source,record)
    result=[]
    for old in record['exact_Farkas_conflicts']:
        proof=dict(old);proof.pop('learned_clause',None)
        proof['reference_phase']=list(record['fixed_phase'])
        proof['learned_clauses']=transferable_clauses(proof,master['selectors'],master['invalid_literals'],len(case['g']['matrix']))
        verify_transfer(case,master,proof);proof['transferred_seed']=True;result.append(proof)
    return result


def minimize_zero_core(matrix,bounds,semantic,proof,env,*,deadline,maximum_trials=16):
    """Greedily strengthen a conflict; only exact new identities remove zeros.

    A feasible, numeric, timed-out or unreconstructed deletion trial removes
    nothing. This is a bounded core heuristic, not a minimal-core proof.
    """
    import gurobipy as gp
    verify_farkas_conflict(matrix,bounds,semantic,proof)
    if not 1<=maximum_trials<=64:raise ValueError('bounded deletion trial count required')
    best=dict(proof);selected=list(best['zero_rows']);trials=[];start=time.monotonic()
    for row in list(selected):
        if time.monotonic()>=deadline or len(trials)>=maximum_trials:break
        if row not in selected or len(selected)<=1:continue
        candidate=np.asarray([r for r in selected if r!=row],dtype=np.int64)
        with gp.Model('exact_bounded_zero_core_deletion',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            model.Params.TimeLimit=min(.1,max(.001,deadline-time.monotonic()))
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            gap=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            zeros=model.addMConstr(semantic[candidate].astype(float),q,gp.GRB.EQUAL,np.zeros(len(candidate)))
            model.setObjective(0);model.optimize();stronger=None
            if model.Status==gp.GRB.INFEASIBLE:
                stronger=recover_farkas_conflict(matrix,bounds,semantic,candidate,gap.FarkasDual,zeros.FarkasDual,
                    kernel_support_limit=110,kernel_feature_limit=110)
                if stronger:
                    if not set(stronger['zero_rows'])<=set(candidate):raise AssertionError('core escaped its tested subset')
                    best=stronger;selected=list(stronger['zero_rows'])
            trials.append(dict(deleted_row=row,numeric_status=int(model.Status),exact_stronger_core=stronger is not None))
    return best,dict(before=len(proof['zero_rows']),after=len(best['zero_rows']),trials=trials,
        seconds=time.monotonic()-start,global_minimum_core_proved=False)


def core_minimizer_smoke_test():
    import gurobipy as gp
    matrix=np.asarray([[1],[1],[0]],dtype=np.int64);bounds=np.asarray([1,0,0])
    proof=dict(gap_rows=[0],gap_weights=[1],zero_rows=[1,2],zero_weights=[-1,1])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        best,record=minimize_zero_core(matrix,bounds,matrix,proof,env,deadline=time.monotonic()+3,maximum_trials=4)
    if best['zero_rows']!=[1] or record['after']!=1:raise AssertionError('exact core minimizer failed its control')
    verify_farkas_conflict(matrix,bounds,matrix,best)
    return dict(status='exact_control_passed',before=2,after=1)


def run(parent,source,output,*,d=1,control=False,seconds=80,maximum_lps=5000,seed_record=None,
        fair_phases=False,case_factory=make_case,seed_factory=validate_seed,acceptor=accept,
        minimize_cores_every=0,extra_core_seeds=None,cube_cut_seeds=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120 or not 1<=maximum_lps<=10000:raise ValueError('bounded finite experiment required')
    if not 0<=minimize_cores_every<=64:raise ValueError('bounded core-minimization frequency required')
    start=time.monotonic();deadline=start+seconds;case=case_factory(parent,d,control);g=case['g']
    source_q,seed_phase,_,_,preferred,_=seed_factory(case,source)
    master=phase_selection_cnf(case);variables=master['selectors'];base=master['clauses']
    learned=seed_transfers(parent,source,case,master,seed_record,d,control) if seed_record else []
    extra_count=0
    if extra_core_seeds:
        architecture='full' if case.get('search_architecture')=='full_controller_energy' else 'projected'
        for row in extra_core_seeds['results']:
            if row['architecture']!=architecture:continue
            proof=dict(row['exact_best_conflict']);verify_transfer(case,master,proof)
            proof['exact_reduced_core_seed']=True;learned.append(proof);extra_count+=1
    initial_count=len(learned);seed_clauses=[clause for proof in learned for clause in proof['learned_clauses']]
    cube_cut_seeds=cube_cut_seeds or (seed_record or {}).get('parity_cube_cut_seeds')
    cube_audit=None;cube_clauses=[]
    if cube_cut_seeds:
        from scripts.generate_dyadic_parity_cube_cuts import verify_cube_record
        cube_audit,cube_clauses=verify_cube_record(parent,case,cube_cut_seeds,return_clauses=True)
        seed_clauses.extend(cube_clauses)
    matrix=np.vstack((g['matrix'],case['case']['reduced']['invalid_matrix'])).astype(np.int64)
    fixed_count=len(matrix)-len(g['matrix']);semantic=g['matrix'];best=None;stop='deadline';iterations=0
    counts={};sat_seconds=lp_seconds=certificate_seconds=0.;proof_lines=[];proof_replay=None;phases_seen={};core_records=[]
    failed_numeric_ray=None
    agenda=deque(balanced_phase_order(len(seed_phase),seed_phase)) if fair_phases else None
    arithmetic_rejections=phase_master_rejections=0
    source_energy=semantic.astype(float) @ source_q
    with Solver(name='g4',bootstrap_with=base+seed_clauses,with_proof=True) as sat:
        hints=complete_seed_hints(master,g,seed_phase,preferred)
        if control:
            assignment={abs(literal):literal>0 for literal in hints}
            if not all(any(assignment[abs(literal)]==(literal>0) for literal in clause) for clause in seed_clauses):
                raise AssertionError('transferred cuts excluded the independently verified known control')
        sat.set_phases(hints)
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('joint_phase_ANY_real_separator',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                q=model.addMVar(semantic.shape[1],lb=-gp.GRB.INFINITY)
                gap=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,
                    np.concatenate((required(case,seed_phase),np.ones(fixed_count))).astype(float))
                selected=np.asarray([rows[0] for rows in master['groups']],dtype=np.int64)
                equalities=model.addMConstr(semantic[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.update();qs=q.tolist();eqs=equalities.tolist()
                while time.monotonic()<deadline and iterations<maximum_lps:
                    assumptions=[];requested=None
                    if fair_phases:
                        if not agenda:stop='all_phases_master_rejected_without_independent_global_proof';break
                        requested=agenda.popleft();requested_rhs=required(case,requested)
                        candidate=[]
                        for rows in master['groups']:
                            available=rows[requested_rhs[rows]==0]
                            if not len(available):break
                            candidate.append(int(available[np.argmin(source_energy[available])]))
                        if len(candidate)!=len(master['groups']):arithmetic_rejections+=1;continue
                        assumptions=[v if b else -v for v,b in zip(master['phase_variables'],requested)]
                        sat.set_phases(complete_seed_hints(master,g,requested,candidate))
                    before=time.monotonic();sat.conf_budget(10000)
                    state=sat.solve_limited(assumptions=assumptions)
                    sat_seconds+=time.monotonic()-before
                    if state is None:
                        if requested is not None:agenda.appendleft(requested)
                        continue
                    if state is False:
                        if fair_phases:phase_master_rejections+=1;continue
                        stop='SAT_solver_UNSAT';proof_lines=sat.get_proof() or []
                        try:proof_replay=verify_rup_proof(base+cube_clauses+[c for p in learned for c in p['learned_clauses']],proof_lines)
                        except ValueError as error:proof_replay=dict(independent_RUP_replay=False,error=str(error))
                        break
                    positives={v for v in sat.get_model() if v>0}
                    phase=tuple(int(v in positives) for v in master['phase_variables'])
                    if requested is not None:
                        if phase!=requested:raise AssertionError('phase assumptions not respected')
                        agenda.append(requested)
                    phase_key=''.join(map(str,phase));phases_seen[phase_key]=phases_seen.get(phase_key,0)+1
                    rhs=required(case,phase)
                    chosen=[]
                    for rows in master['groups']:
                        picks=[int(row) for row in rows if variables[int(row)] in positives]
                        if len(picks)!=1 or rhs[picks[0]]:raise AssertionError('master phase/representative encoding mismatch')
                        chosen.append(picks[0])
                    chosen=np.asarray(chosen,dtype=np.int64)
                    gap.RHS=np.concatenate((rhs,np.ones(fixed_count))).astype(float)
                    for i in np.flatnonzero(chosen!=selected):
                        for j in np.flatnonzero(semantic[selected[i]]!=semantic[chosen[i]]):
                            model.chgCoeff(eqs[i],qs[j],float(semantic[chosen[i],j]))
                    selected=chosen
                    if deadline-time.monotonic()<=.05:break
                    model.Params.TimeLimit=min(1,deadline-time.monotonic())
                    before=time.monotonic();model.optimize();lp_seconds+=time.monotonic()-before;iterations+=1
                    key=str(int(model.Status));counts[key]=counts.get(key,0)+1
                    if model.Status==gp.GRB.INFEASIBLE:
                        before=time.monotonic()
                        bounds=np.concatenate((rhs,np.ones(fixed_count,dtype=np.int8)))
                        proof=recover_farkas_conflict(matrix,bounds,semantic,selected,gap.FarkasDual,equalities.FarkasDual,
                            kernel_support_limit=110 if case.get('search_architecture') in ('full_controller_energy','all_physical_coordinate_energy') else 80,
                            kernel_feature_limit=110 if case.get('search_architecture') in ('full_controller_energy','all_physical_coordinate_energy') else 100)
                        if proof is None:
                            failed_numeric_ray=dict(reference_phase=list(phase),selected_zero_rows=selected.tolist(),
                                gap_dual=list(map(float,gap.FarkasDual)),zero_dual=list(map(float,equalities.FarkasDual)),
                                coefficient_features=matrix.shape[1],numeric_only=True,not_an_infeasibility_certificate=True)
                            stop='numeric_infeasibility_without_exact_ray';break
                        if minimize_cores_every and (iterations-1)%minimize_cores_every==0 and len(proof['zero_rows'])>6:
                            proof,core_record=minimize_zero_core(matrix,bounds,semantic,proof,env,
                                deadline=min(deadline,time.monotonic()+.8),maximum_trials=16)
                            core_record['iteration']=iterations;core_records.append(core_record)
                        proof['reference_phase']=list(phase)
                        proof['learned_clauses']=transferable_clauses(proof,variables,master['invalid_literals'],len(semantic))
                        verify_transfer(case,master,proof);certificate_seconds+=time.monotonic()-before
                        for clause in proof['learned_clauses']:sat.add_clause(clause)
                        learned.append(proof)
                    elif model.SolCount:
                        best=acceptor(case,phase,q.X,selected)
                        stop='verified_integer_leaf' if best else 'numeric_positive_without_integer_reconstruction';break
                    else:stop='unresolved_LP_status';break
                    if iterations%250==0:print(dict(new_LPs=iterations,total_exact_conflicts=len(learned),
                        SAT_seconds=sat_seconds,LP_seconds=lp_seconds,certificate_seconds=certificate_seconds),flush=True)
                else:stop='LP_limit' if iterations>=maximum_lps else 'deadline'
    negative=stop=='SAT_solver_UNSAT' and bool(proof_replay and proof_replay['independent_RUP_replay'])
    report=dict(format='cryptoqubo.joint-phase-SAT-LP-ANY.v1',
        status='verified_finite_lift' if best else 'exact_all_phase_family_infeasible' if negative else 'unresolved',
        stop_reason=stop,new_digit_high_lift=d,control=control,modulus=1024,
        physical_variables=case['case']['physical_variables'],auxiliary_bits=0,
        master_computational_variables=master['variables'],master_selector_variables=len(variables),
        affine_phase_bits=len(master['phase_variables']),affine_phases=1<<len(master['phase_variables']),
        initial_transferred_exact_conflicts=initial_count,new_LPs_solved=iterations,
        initial_exact_reduced_core_seeds=extra_count,core_minimization_frequency=minimize_cores_every,
        parity_cube_seed_audit=cube_audit,parity_cube_seed_clauses=len(cube_clauses),
        bounded_exact_core_minimizations=core_records,
        distinct_affine_phases_observed=len(phases_seen),observed_phase_candidate_counts=phases_seen,
        phase_fair_round_robin=fair_phases,arithmetic_phase_rejections=arithmetic_rejections,
        SAT_phase_rejections_not_independently_proved=phase_master_rejections,
        search_architecture=case.get('search_architecture','projected_controller_independent_energy'),
        repeated_digit_multiplier=case.get('repeated_digit_multiplier',1),
        seed_phase_regrouping_was_required=case.get('seed_phase_regrouping_was_required',False),
        seed_ranking_polynomial_is_feasible_at_search_phase=case.get('seed_ranking_polynomial_is_feasible_at_search_phase',True),
        shared_XOR_prefixes=bool(case.get('shared_XOR_prefixes')),
        complete_computational_XOR_seed_supplied=True,
        exact_transferred_conflicts=learned,numeric_LP_status_counts=counts,
        SAT_seconds=sat_seconds,LP_seconds=lp_seconds,certificate_seconds=certificate_seconds,
        SAT_proof_RUP_lines=proof_lines,SAT_proof_replay=proof_replay,
        parent_decoder_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        scope=case.get('scope','same512 decoder; repeated64 input digit; ALL2048 active affine phases; retained256 domain; controller-independent quadratic; ANY unit coverage'),
        coefficient_envelope=None,scoped_infeasibility_independently_proved=negative,
        global_radix_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-start)
    if best:report['best_certificate']=best
    if failed_numeric_ray:report['failed_numeric_ray']=failed_numeric_ray
    if cube_cut_seeds:report['parity_cube_cut_seeds']=cube_cut_seeds
    atomic_json(output,report)
    print({k:report[k] for k in ['status','stop_reason','new_LPs_solved','initial_transferred_exact_conflicts','SAT_seconds','LP_seconds','seconds']},flush=True)
    return report


def verify_joint_report(parent,record):
    if record.get('search_architecture')=='all_physical_coordinate_energy':
        from scripts.search_dyadic_controller_coupled_sat_lp import make_all_physical_case
        case=make_all_physical_case(parent,record['new_digit_high_lift'],record['control'],
            digit_multiplier=record.get('repeated_digit_multiplier',1))
    elif record.get('search_architecture')=='full_controller_energy':
        from scripts.search_dyadic_controller_coupled_sat_lp import make_full_case
        case=make_full_case(parent,record['new_digit_high_lift'],record['control'],
            digit_multiplier=record.get('repeated_digit_multiplier',1))
    else:case=make_case(parent,record['new_digit_high_lift'],record['control'])
    master=phase_selection_cnf(case)
    digest=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    if digest!=record['parent_decoder_sha256']:raise ValueError('parent chart mismatch')
    clauses=list(master['clauses'])
    if record.get('parity_cube_cut_seeds'):
        from scripts.generate_dyadic_parity_cube_cuts import verify_cube_record
        _,extra=verify_cube_record(parent,case,record['parity_cube_cut_seeds'],return_clauses=True)
        clauses.extend(extra)
    for proof in record['exact_transferred_conflicts']:clauses.extend(verify_transfer(case,master,proof))
    if record['scoped_infeasibility_independently_proved']:verify_rup_proof(clauses,record['SAT_proof_RUP_lines'])
    if record.get('best_certificate'):verify_shared_leaf(record['best_certificate'])
    return dict(all_phase_general_clauses_independently_replayed=True,
        exact_conflicts=len(record['exact_transferred_conflicts']),
        complete_leaf_verified=bool(record.get('best_certificate')),
        scoped_all_phase_negative_verified=record['scoped_infeasibility_independently_proved'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--seed-conflicts',type=Path)
    parser.add_argument('--d',type=int,choices=(0,1),default=1);parser.add_argument('--control',action='store_true')
    parser.add_argument('--seconds',type=float,default=80);parser.add_argument('--maximum-lps',type=int,default=5000)
    parser.add_argument('--fair-phases',action='store_true')
    parser.add_argument('--minimize-cores-every',type=int,default=0);parser.add_argument('--extra-core-seeds',type=Path)
    parser.add_argument('--self-test-core',action='store_true')
    parser.add_argument('--cube-cut-seeds',type=Path)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
        if args.portfolio else compile_shared_inverse_leaf(512))
    source=json.loads(args.source.read_text())
    seeds=json.loads(args.seed_conflicts.read_text()) if args.seed_conflicts else None
    extra=json.loads(args.extra_core_seeds.read_text()) if args.extra_core_seeds else None
    cubes=json.loads(args.cube_cut_seeds.read_text()) if args.cube_cut_seeds else None
    smoke=core_minimizer_smoke_test() if args.self_test_core else None
    record=run(parent,source,args.output,d=args.d,control=args.control,seconds=args.seconds,
        maximum_lps=args.maximum_lps,seed_record=seeds,fair_phases=args.fair_phases,
        minimize_cores_every=args.minimize_cores_every,extra_core_seeds=extra,cube_cut_seeds=cubes)
    if smoke:record['core_minimizer_smoke_test']=smoke
    record['independent_replay']=verify_joint_report(parent,record);atomic_json(args.output,record)
