"""Bounded feasibility-first LP portfolio on rebuilt m/16 digit domains.

No coefficient bound, inherited zero representatives, or oversized SAT
proof master is imposed. Fixed transversals are only candidate faces; their
failure is not a negative decision for all ANY faces or all radices.
"""
from __future__ import annotations
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case,phase_census,small_digit_accept
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.search_dyadic_joint_phase_sat_lp import balanced_phase_order
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict,verify_farkas_conflict
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def candidate_faces(case,phase):
    g=case['g'];rhs=required(case,phase)
    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
    if any(not len(rows) for rows in groups):return
    words=g['words'];bits=features(words & np.uint64((1<<g['old'])-1),g['old'])[1]
    parent_energy=bits.astype(np.int64) @ np.asarray(case['parent']['coefficients'],dtype=np.int64)
    hamming=features(words,g['core'])[0].sum(axis=1)
    seen=set()
    policies=(('minimum_parent_energy',lambda row:(parent_energy[row],hamming[row],int(words[row]))),
        ('minimum_hamming',lambda row:(hamming[row],int(words[row]))),
        ('minimum_word',lambda row:(int(words[row]),)),
        ('maximum_parent_energy',lambda row:(-parent_energy[row],hamming[row],int(words[row]))))
    for name,key in policies:
        selected=np.asarray([min(map(int,rows),key=key) for rows in groups],dtype=np.int64)
        fingerprint=selected.tobytes()
        if fingerprint not in seen:
            seen.add(fingerprint);yield name,selected


def fixed_face_lp_control(case,phase,q_known,env,seconds=2):
    """The coefficient LP must accept independently known complete zeros."""
    import gurobipy as gp
    g=case['g'];rhs=required(case,phase);invalid=case['case']['reduced']['invalid_matrix']
    energy=g['matrix'].astype(np.int64) @ np.asarray(q_known,dtype=np.int64)
    selected=[]
    for rows in case['groups'].values():
        candidates=rows[(rhs[rows]==0)&(energy[rows]==0)]
        if not len(candidates):raise ValueError('known control has no correct zero in a unit group')
        selected.append(int(candidates[0]))
    if np.any(energy<rhs) or np.any(invalid.astype(np.int64) @ np.asarray(q_known,dtype=np.int64)<1):
        raise ValueError('known integer control does not satisfy its cone')
    with gp.Model('known_complete_fixed_face_LP_control',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1;model.Params.TimeLimit=seconds
        q=model.addMVar(g['matrix'].shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(g['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
        model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
        model.addMConstr(g['matrix'][selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
        model.setObjective(0);model.optimize()
        if model.Status!=gp.GRB.OPTIMAL:raise ValueError('unbounded fixed-face LP rejected its exact positive control')
    return dict(status='known_complete_integer_face_LP_verified',physical_variables=g['core'],groups=len(selected))


def energy_face_lp(matrix,rhs,groups,env,*,seconds=3,iterations=8,initial=None,initial_preferred_rows=None):
    """Alternate representative ranking and LP energy minimization.

    No chosen representative is forced to zero. For fixed nonnegative group
    weights the selected-row linear objective majorizes sum(min row energy),
    with equality at the ranking point. Its LP update cannot increase that
    weighted objective. Reweighting uncovered groups is a heuristic restart,
    not a global optimization or infeasibility certificate.
    """
    import gurobipy as gp
    matrix=np.asarray(matrix,dtype=np.int64);rhs=np.asarray(rhs,dtype=np.int64)
    groups=[np.asarray(rows,dtype=np.int64) for rows in groups]
    if (matrix.ndim!=2 or len(matrix)!=len(rhs) or not groups or
        any(not len(rows) or np.any(rows<0) or np.any(rows>=len(matrix)) or np.any(rhs[rows]!=0) for rows in groups)):
        raise ValueError('nonempty correct-row groups and aligned cone required')
    if not 0<seconds<=120 or not 1<=iterations<=64:raise ValueError('finite energy-face budget required')
    preferred=None if initial_preferred_rows is None else list(initial_preferred_rows)
    if preferred is not None and(len(preferred)!=len(groups)or
        any(type(w)is not int or w not in group for w,group in zip(preferred,groups))):
        raise ValueError('one actual preferred row per correct-row group required')
    started=time.monotonic();deadline=started+seconds;trace=[];best=None;best_key=None
    candidate=None if initial is None else np.asarray(initial,dtype=float)
    if candidate is not None and (candidate.shape!=(matrix.shape[1],) or not np.all(np.isfinite(candidate)) or
        np.any(matrix @ candidate<rhs-1e-7)):
        raise ValueError('initial point is not a finite feasible cone point')
    with gp.Model('unfrozen_ANY_energy_faces',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9
        q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
        for iteration in range(iterations+1):
            if candidate is not None:
                energy=matrix @ candidate
                selected=np.asarray([rows[np.argmin(energy[rows])] for rows in groups],dtype=np.int64)
                minima=energy[selected];covered=minima<=1e-7
                if np.any(energy<rhs-1e-7):raise ValueError('positive cone point failed full care audit')
                key=(int(covered.sum()),-float(np.maximum(minima,0).sum()))
                if best_key is None or key>best_key:
                    best_key=key;best=dict(values=candidate.copy(),selected=selected.copy(),covered_groups=key[0],
                        minimum_energy_sum=float(np.maximum(minima,0).sum()))
                if np.all(covered):break
                # Keep all representatives free; change only the LP objective.
                weights=np.where(covered,1,4 if iteration%3 else 16)
                objective=(matrix[selected]*weights[:,None]).sum(axis=0).astype(float)
            else:
                # Preferences change ONLY the first objective, never the cone
                # or its zero equations. Even a refuted teacher section is
                # safe: its energies are minimized, not required to vanish.
                objective=(matrix[preferred].astype(float).sum(axis=0)if preferred is not None else
                    sum(matrix[rows].astype(float).mean(axis=0) for rows in groups))
            if iteration==iterations or time.monotonic()>=deadline:break
            model.setObjective(objective @ q,gp.GRB.MINIMIZE)
            # Continue this same LP after a slice timeout. A .5s observation
            # is not a resolved optimization and need not discard its basis.
            from scripts.probe_small_chart_cube_sat_lp import optimize_until_resolved
            slices=optimize_until_resolved(model,deadline,initial=.5)
            record=dict(iteration=iteration,numeric_status=int(model.Status),same_LP_slices=slices)
            trace.append(record)
            if model.Status!=gp.GRB.OPTIMAL or not model.SolCount:break
            candidate=np.asarray(q.X)
            if not np.all(np.isfinite(candidate)):raise ValueError('nonfinite energy-face polynomial')
            record['objective']=float(objective @ candidate)
    result=dict(best=best,trace=trace,seconds=time.monotonic()-started,
        frozen_zero_equations=0,global_infeasibility_proved=False)
    if preferred is not None:
        result.update(initial_preferred_energy_rows=preferred,preferences_are_objective_NOT_constraints=True)
    return result


def run_energy_faces(parent,source,output,*,seconds=90,maximum_lps=160,multipliers=(1,3,9,17)):
    """Positive-only bounded search; no coefficient cap or frozen zeros."""
    import gurobipy as gp
    if not 1<=seconds<=120 or not 1<=maximum_lps<=1000:raise ValueError('finite bounded portfolio required')
    if not multipliers or len(multipliers)>16 or any(type(b) is not int or b not in range(1,32,2) for b in multipliers):
        raise ValueError('bounded odd multiplier portfolio required')
    started=time.monotonic();deadline=started+seconds;attempts=[];cases=[];best=None;best_partial=None;LPs=0
    seed=tuple(source['best_numeric_candidate']['phase'])
    if len(seed)!=13 or any(v not in (0,1) for v in seed):raise ValueError('aligned Boolean phase seed required')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for d in (1,0):
            for multiplier in multipliers:
                if time.monotonic()>=deadline or LPs>=maximum_lps:break
                case=make_small_digit_case(parent,multiplier=multiplier,d=d);g=case['g']
                invalid=case['case']['reduced']['invalid_matrix']
                matrix=np.vstack((g['matrix'],invalid)).astype(np.int64)
                admissible=set(phase_census(case)['arithmetic_admissible_phases'])
                cases.append(dict(multiplier=multiplier,high_lift=d,admissible_phases=len(admissible)))
                per_case=max(1,maximum_lps//(8*len(multipliers)*2));visited=0
                for phase in balanced_phase_order(13,seed):
                    if sum(int(v)<<i for i,v in enumerate(phase)) not in admissible:continue
                    if visited>=per_case or time.monotonic()>=deadline or LPs>=maximum_lps:break
                    rhs=np.r_[required(case,phase),np.ones(len(invalid),dtype=np.int8)]
                    groups=[rows[rhs[rows]==0] for rows in case['groups'].values()]
                    result=energy_face_lp(matrix,rhs,groups,env,seconds=min(8,max(.001,deadline-time.monotonic())),
                        iterations=min(8,maximum_lps-LPs))
                    LPs+=len(result['trace']);visited+=1;point=result['best']
                    item=dict(multiplier=multiplier,high_lift=d,phase=phase,LP_trace=result['trace'],
                        covered_groups=0 if point is None else point['covered_groups'])
                    attempts.append(item)
                    if point is not None:
                        if best_partial is None or point['covered_groups']>best_partial['covered_groups']:
                            best_partial=dict(multiplier=multiplier,high_lift=d,phase=phase,
                                covered_groups=point['covered_groups'],minimum_energy_sum=point['minimum_energy_sum'],
                                values=list(map(float,point['values'])),not_a_catalog_entry=True)
                        if point['covered_groups']==512:
                            best=small_digit_accept(case,phase,point['values'],point['selected'])
                            item['integer_full_cube_audit_passed']=best is not None
                    if best:break
                if best:break
            if best or time.monotonic()>=deadline or LPs>=maximum_lps:break
    report=dict(format='cryptoqubo.unfrozen-energy-face-LP-portfolio.v1',
        status='verified_finite_lift' if best else 'no_verified_complete_leaf',
        parent_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        modulus=1024,physical_variables=14,auxiliary_bits=0,coefficient_envelope=None,
        frozen_zero_equations=0,LPs=LPs,cases=cases,attempts=attempts,best_numeric_partial=best_partial,
        public_catalog_mutated=False,global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print(dict(status=report['status'],LPs=LPs,best_numeric_coverage=0 if best_partial is None else best_partial['covered_groups'],
        seconds=report['seconds']),flush=True)
    return report


def run(parent,source,output,*,seconds=90,maximum_lps=500,multipliers=(1,3,9,17),high_lifts=(1,0)):
    import gurobipy as gp
    if not 1<=seconds<=120 or not 1<=maximum_lps<=1000:raise ValueError('finite bounded LP portfolio required')
    if (not multipliers or len(multipliers)>16 or any(type(b) is not int or b not in range(1,32,2) for b in multipliers)
        or tuple(sorted(high_lifts))!=(0,1)):
        raise ValueError('bounded odd digit portfolio with both high lifts required')
    start=time.monotonic();deadline=start+seconds;seed=tuple(source['best_numeric_candidate']['phase'])
    if len(seed)!=13 or any(v not in (0,1) for v in seed):raise ValueError('aligned Boolean phase seed required')
    attempts=[];cases=[];counts=Counter();best=None;conflicts=[];stop='deadline'
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for d in high_lifts:
            for multiplier in multipliers:
                if time.monotonic()>=deadline or len(attempts)>=maximum_lps:break
                case=make_small_digit_case(parent,multiplier=multiplier,d=d);g=case['g'];semantic=g['matrix']
                invalid=case['case']['reduced']['invalid_matrix'];matrix=np.vstack((semantic,invalid)).astype(np.int64)
                census=phase_census(case);admissible=set(census['arithmetic_admissible_phases'])
                case_record=dict(multiplier=multiplier,high_lift=d,arithmetic_admissible_phases=len(admissible),
                    newly_available_rows=case['newly_available_old512_invalid_rows'],LPs=0);cases.append(case_record)
                if not admissible:continue
                # Distribute the finite budget across the decoder portfolio;
                # do not spend everything on the first unchanged radix.
                per_case=max(8,maximum_lps//(len(multipliers)*len(high_lifts)))
                with gp.Model('rebuilt_lower_carry_unbounded_separator',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                    model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                    q=model.addMVar(semantic.shape[1],lb=-gp.GRB.INFINITY);scalars=q.tolist()
                    initial=np.asarray([rows[0] for rows in case['groups'].values()],dtype=np.int64)
                    gap=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(matrix)))
                    zero=model.addMConstr(semantic[initial].astype(float),q,gp.GRB.EQUAL,np.zeros(len(initial)))
                    selected=initial;model.setObjective(0);model.update();eqs=zero.tolist()
                    for phase in balanced_phase_order(13,seed):
                        word=sum(int(v)<<j for j,v in enumerate(phase))
                        if word not in admissible:continue
                        for policy,chosen in candidate_faces(case,phase):
                            if time.monotonic()>=deadline or case_record['LPs']>=per_case or len(attempts)>=maximum_lps:break
                            rhs=np.r_[required(case,phase),np.ones(len(invalid),dtype=np.int8)]
                            gap.RHS=rhs.astype(float)
                            for i in np.flatnonzero(chosen!=selected):
                                for j in np.flatnonzero(semantic[selected[i]]!=semantic[chosen[i]]):
                                    model.chgCoeff(eqs[i],scalars[j],float(semantic[chosen[i],j]))
                            selected=chosen;model.Params.TimeLimit=min(.5,max(.001,deadline-time.monotonic()))
                            model.optimize();status=int(model.Status);counts[status]+=1;case_record['LPs']+=1
                            item=dict(multiplier=multiplier,high_lift=d,phase=phase,policy=policy,numeric_status=status)
                            if status==gp.GRB.OPTIMAL and model.SolCount:
                                candidate=np.asarray(q.X);energy=semantic.astype(float) @ candidate
                                if (not np.all(np.isfinite(candidate)) or np.any(energy<rhs[:len(semantic)]-1e-7) or
                                    np.any(invalid.astype(float) @ candidate<1-1e-7) or
                                    np.max(np.abs(energy[selected]),initial=0)>1e-7):
                                    raise ValueError('numeric positive point failed a complete care/zero audit')
                                best=small_digit_accept(case,phase,candidate,selected)
                                item['integer_full_cube_audit_passed']=best is not None
                                if not best:item['numeric_positive_not_a_catalog_entry']=list(map(float,candidate))
                            elif status==gp.GRB.INFEASIBLE and len(conflicts)<8:
                                proof=recover_farkas_conflict(matrix,rhs,semantic,selected,gap.FarkasDual,zero.FarkasDual,
                                    kernel_support_limit=110,kernel_feature_limit=110)
                                if proof:
                                    verify_farkas_conflict(matrix,rhs,semantic,proof)
                                    conflicts.append(dict(multiplier=multiplier,high_lift=d,phase=phase,proof=proof))
                                    item['exact_fixed_face_conflict']=len(conflicts)-1
                            attempts.append(item)
                            if best:break
                        if best or case_record['LPs']>=per_case or time.monotonic()>=deadline or len(attempts)>=maximum_lps:break
                if best:break
            if best or time.monotonic()>=deadline or len(attempts)>=maximum_lps:break
    if best:stop='verified_integer_complete_leaf'
    elif len(attempts)>=maximum_lps:stop='LP_limit'
    elif time.monotonic()<deadline:stop='bounded_candidate_portfolio_completed'
    report=dict(format='cryptoqubo.smaller-digit-fixed-face-LP-portfolio.v1',
        status='verified_finite_lift' if best else 'no_verified_complete_leaf',stop_reason=stop,
        physical_variables=14,modulus=1024,auxiliary_bits=0,coefficient_envelope=None,
        architecture='smaller_digit_released_lower_carry',cases=cases,attempts=attempts,
        parent_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        numeric_status_counts=dict(counts),exact_fixed_face_conflicts=conflicts,
        every_candidate_phase_arithmetic_complete=True,public_catalog_mutated=False,
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-start)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print(dict(status=report['status'],stop_reason=stop,LPs=len(attempts),numeric_status_counts=dict(counts),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--seconds',type=float,default=90)
    parser.add_argument('--maximum-lps',type=int,default=500);parser.add_argument('--multipliers',type=int,nargs='+',default=[1,3,9,17])
    parser.add_argument('--energy-faces',action='store_true',help='unfrozen ANY-unit energy-minimization heuristic')
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    if (args.portfolio is None)!=(args.index is None):
        parser.error('--portfolio and --index must be supplied together; omit both for the cached standard parent')
    parent=(compile_shared_inverse_leaf(512) if args.portfolio is None else
        json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate'])
    search=run_energy_faces if args.energy_faces else run
    search(parent,json.loads(args.source.read_text()),args.output,seconds=args.seconds,maximum_lps=args.maximum_lps,multipliers=tuple(args.multipliers))
