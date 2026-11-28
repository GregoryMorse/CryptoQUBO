"""Exact geometry-Benders for the two-state high-sector ANY family.

Every pruning clause requires an independently checked integer Farkas ray.
All representatives are available, modulo two lossless output symmetries.
Only Farkas+RUP closure proves this finite family infeasible. Coefficients
are unbounded real numbers at feasibility; integer/full-cube audits gate
positive results. SAT selectors are search variables, not QUBO auxiliaries.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_any_high_sector_cell import any_sector_case
from scripts.search_dyadic_sat_lp_any import (
    selection_cnf,recover_farkas_conflict,verify_farkas_conflict,verify_rup_proof)
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.search_trace_relation_window import solve_window
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def selector_master(case):
    groups=case['groups'];variables,clauses=selection_cnf(groups)
    g=case['bits'].shape[1];width=g-2;top=(3<<width)
    # Complementing BOTH equal-weight top outputs preserves the trace modulo
    # M. Fix the zero-input representative to00. Swapping the outputs then
    # fixes the first odd-parity representative to01, without moving00.
    if case.get('witness_scope','teacher')=='arithmetic':
        # Only a lossless global complement gauge is fixed. A low-state
        # representative may have either top parity, so prescribing00 would
        # discard legitimate charts. Complementing BOTH top bits preserves
        # trace (2*(M/2)=0), right decoder and every whole arithmetic fibre.
        anchor=[variables[row] for row in groups[0] if not row&(1<<width)]
        if not anchor:raise AssertionError('complete fibre has no complement-gauge representative')
        clauses += [anchor]
    else:
        if groups[0][0]&top or groups[0][1]&top!=top:
            raise AssertionError('zero input must admit00 and11')
        odd=next(i for i,group in enumerate(groups) if (group[0]>>width).bit_count()%2)
        clauses += [[variables[groups[0][0]]],[variables[groups[odd][0]]]]
    identity=dict(exponent=case['problem']['exponent'],trace=case['problem']['trace_weights'],
        right=case['problem']['right_weights'],offset=case['problem']['trace_offset'],groups=groups,
        symmetry='top00 at input0; top01 at first odd-parity input; lossless output complement/swap')
    if case.get('witness_scope','teacher')=='arithmetic':
        identity.update(witness_scope='arithmetic',symmetry='first top bit0 at input0; lossless global double complement')
    digest=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return variables,clauses,digest


def verify_record(record):
    case=any_sector_case(record['exponent'],record.get('low_rewrite','original'),
        record.get('witness_scope','teacher'))
    variables,clauses,digest=selector_master(case)
    if digest!=record['family_sha256']:raise ValueError('certificate family mismatch')
    matrix=case['integerF'];bounds=(~case['valid']).astype(np.int64)
    for conflict in record['exact_Farkas_conflicts']:
        if verify_farkas_conflict(matrix,bounds,matrix,conflict)!=conflict['strict_integer_contradiction']:
            raise ValueError('incorrect reported contradiction')
        if any(row not in variables for row in conflict['zero_rows']):raise ValueError('non-fibre equality')
        if conflict['learned_clause']!=[-variables[row] for row in conflict['zero_rows']]:
            raise ValueError('incorrect Benders pruning clause')
        clauses.append(conflict['learned_clause'])
    if record['scoped_infeasibility_independently_proved']:
        verify_rup_proof(clauses,record['SAT_proof_RUP_lines'])
    if record.get('best_certificate'):verify_shared_leaf(record['best_certificate'])
    return dict(exact_integer_conflicts_replayed=len(record['exact_Farkas_conflicts']),
        positive_full_cube_verified=bool(record.get('best_certificate')),
        negative_Farkas_and_RUP_verified=record['scoped_infeasibility_independently_proved'])


def checked_resume_conflicts(case,record):
    """Transfer rays, never an old-family UNSAT decision, to a larger fibre."""
    verify_record(record)
    variables,_,digest=selector_master(case)
    if record['family_sha256']==digest:mode='same_exact_family'
    else:
        if case.get('witness_scope')!='arithmetic' or record.get('witness_scope','teacher')!='teacher':
            raise ValueError('resume is another family, not a checked teacher-to-arithmetic transfer')
        old=any_sector_case(record['exponent'],record.get('low_rewrite','original'),'teacher')
        if (old['problem']['exponent']!=case['problem']['exponent'] or
            not np.array_equal(old['integerF'],case['integerF']) or
            not np.array_equal(old['valid'],case['valid'])):
            raise ValueError('conflict transfer changed the exact coefficient cone')
        mode='independently_replayed_Farkas_transfer_to_complete_arithmetic_fibres'
    learned=[];bounds=(~case['valid']).astype(np.int64)
    for previous in record['exact_Farkas_conflicts']:
        conflict=dict(previous)
        verify_farkas_conflict(case['integerF'],bounds,case['integerF'],conflict)
        if any(row not in variables for row in conflict['zero_rows']):
            raise ValueError('transferred equality is absent from the target fibres')
        conflict['learned_clause']=[-variables[row] for row in conflict['zero_rows']]
        learned.append(conflict)
    return learned,mode


def run(exponent,output,seconds=90,maximum_lps=2000,resume=None,low_rewrite='original',witness_scope='teacher'):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120 or not 1<=maximum_lps<=4000:
        raise ValueError('finite wall and LP-call budgets required')
    started=time.monotonic();deadline=started+seconds;case=any_sector_case(exponent,low_rewrite,witness_scope)
    matrix=case['integerF'];bounds=(~case['valid']).astype(np.int64);groups=case['groups']
    variables,base,digest=selector_master(case);learned=[];resume_sha=None;resume_mode=None
    if resume is not None:
        previous=json.loads(resume.read_text())
        learned,resume_mode=checked_resume_conflicts(case,previous)
        resume_sha=hashlib.sha256(resume.read_bytes()).hexdigest()
    best=None;reason='deadline';iterations=0;counts={};proof_lines=[];proof_replay=None
    sat_seconds=lp_seconds=certificate_seconds=0.;ray_failed=None

    def report():
        exact_negative=reason=='SAT_UNSAT' and bool(proof_replay and proof_replay.get('independent_RUP_replay'))
        return dict(format='cryptoqubo.high-sector-SAT-LP.v1',exponent=exponent,modulus=1<<exponent,
            low_rewrite=low_rewrite,
            witness_scope=witness_scope,
            status='verified_integer_leaf' if best else 'exact_fixed_family_ANY_infeasible' if exact_negative else 'unresolved',
            stop_reason=reason,family_sha256=digest,resumed_source_sha256=resume_sha,
            resumed_certificate_mode=resume_mode,
            exact_Farkas_conflicts=learned,SAT_proof_RUP_lines=proof_lines,SAT_proof_replay=proof_replay,
            scoped_infeasibility_independently_proved=exact_negative,best_certificate=best,
            actual_shared_variables=case['bits'].shape[1]+4,
            actual_disjoint_wrapper_variables=case['bits'].shape[1]+case['problem']['k']+10,
            auxiliary_bits=0,unit_groups=len(groups),offline_selector_variables=len(variables),
            representatives_per_group=[len(group) for group in groups],
            LPs_this_run=iterations,numeric_LP_status_counts=counts,coefficient_envelope=None,
            SAT_seconds=sat_seconds,LP_seconds=lp_seconds,certificate_seconds=certificate_seconds,
            unrecovered_numeric_ray=ray_failed,seconds=time.monotonic()-started,
            public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
            scope=('All decoded-valid arithmetic representatives in every right-controller fibre, with fixed radix weights and lossless double-complement gauge. No teacher low states pinned; not all radices.' if witness_scope=='arithmetic' else
                'Fixed low teacher coordinates with ANY two-way parity-compatible top outputs, modulo exact complement/swap symmetries. Not all radices or arbitrary low representatives.')+
                ' Timeout or numeric infeasibility without exact replay is not a proof.')

    with Solver(name='g4',bootstrap_with=base+[c['learned_clause'] for c in learned],with_proof=True) as master:
        preferred=[]
        for row in case['parent']['zero_rows']:
            low=sum(int(row[i])<<j for j,i in enumerate(case['retained_axes']))
            old=[row[i] for i in case['removed_axes']]
            if low_rewrite=='majority_pair':top=[old[0]^old[3]^old[4],old[1]^old[2]]
            else:top=old if exponent==10 else [old[0]^old[3],old[1]^old[2]]
            preferred.append(low+sum(int(v)<<(len(case['retained_axes'])+j) for j,v in enumerate(top)))
        master.set_phases([var if row in preferred else -var for row,var in variables.items()])
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('unbounded_ANY_sector_LP_oracle',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                gap=model.addMConstr(case['F'],q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                selected=np.asarray([group[0] for group in groups],dtype=np.int64)
                eq=model.addMConstr(case['F'][selected],q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.update();eq_vars=eq.tolist();q_vars=q.tolist()
                while time.monotonic()<deadline and iterations<maximum_lps:
                    before=time.monotonic();master.conf_budget(10000);state=master.solve_limited()
                    sat_seconds+=time.monotonic()-before
                    if state is None:continue
                    if state is False:
                        reason='SAT_UNSAT';proof_lines=master.get_proof() or []
                        try:proof_replay=verify_rup_proof(base+[c['learned_clause'] for c in learned],proof_lines)
                        except ValueError as error:proof_replay=dict(independent_RUP_replay=False,error=str(error))
                        break
                    positives={v for v in master.get_model() if v>0}
                    chosen=np.asarray([next(int(row) for row in group if variables[row] in positives) for group in groups])
                    for i in np.flatnonzero(chosen!=selected):
                        for j in np.flatnonzero(matrix[selected[i]]!=matrix[chosen[i]]):
                            model.chgCoeff(eq_vars[i],q_vars[j],float(matrix[chosen[i],j]))
                    selected=chosen
                    # Resume the SAME unresolved oracle rather than blocking or
                    # pruning an assignment because an observation timed out.
                    while time.monotonic()<deadline:
                        model.Params.TimeLimit=min(1.,max(.01,deadline-time.monotonic()))
                        before=time.monotonic();model.optimize();lp_seconds+=time.monotonic()-before
                        if model.Status!=gp.GRB.TIME_LIMIT or model.SolCount:break
                    iterations+=1;key=str(int(model.Status));counts[key]=counts.get(key,0)+1
                    if model.Status==gp.GRB.INFEASIBLE:
                        before=time.monotonic()
                        conflict=recover_farkas_conflict(matrix,bounds,matrix,selected,gap.FarkasDual,eq.FarkasDual,
                            kernel_support_limit=110,kernel_feature_limit=110)
                        certificate_seconds+=time.monotonic()-before
                        if conflict is None:
                            ray_failed=dict(selected_rows=list(map(int,selected)),gap_dual=list(map(float,gap.FarkasDual)),
                                            zero_dual=list(map(float,eq.FarkasDual)))
                            reason='numeric_infeasibility_without_exact_ray';break
                        conflict['learned_clause']=[-variables[row] for row in conflict['zero_rows']]
                        master.add_clause(conflict['learned_clause']);learned.append(conflict)
                    elif model.SolCount:
                        case['selected']=selected
                        for trial in common_denominator_candidates(q.X,matrix[selected],maximum=4096,denominator_limit=64):
                            energy=matrix@np.asarray(trial,dtype=np.int64)
                            if np.any(energy<bounds) or np.any(energy[selected]):continue
                            problem=dict(case['problem'],zero_rows=case['bits'][selected].tolist(),coefficients=trial)
                            case.update(problem=problem,known_cell_q=trial,force_seeded_master=True)
                            best=compile_leaf(problem);best['verification']=verify_shared_leaf(best);best['metrics']=metrics(best)
                            best['symbolic_unit_audit']=verify_sector_witnesses(problem,best);best['COPY_quality']=copied_quality(best)
                            best['class_product_masks']=[];best['construction']=case['family'];break
                        if time.monotonic()<deadline:
                            leaf,_,_=solve_window(case,env,deadline,maximum_gauges=48)
                            if leaf and (best is None or tuple(leaf['COPY_quality'])<tuple(best['COPY_quality'])):best=leaf
                        reason='verified_integer_leaf' if best else 'feasible_LP_no_integer_recovery';break
                    else:
                        reason='deadline' if time.monotonic()>=deadline else 'unresolved_LP_status'
                        break
                    if iterations%25==0:
                        atomic_json(output,report())
                        print(dict(LPs=iterations,exact_conflicts=len(learned),LP_seconds=lp_seconds,certificate_seconds=certificate_seconds),flush=True)
                else:reason='LP_call_limit' if iterations>=maximum_lps else 'deadline'
    record=report();record['independent_replay']=verify_record(record);atomic_json(output,record)
    print({k:record[k] for k in ('status','stop_reason','LPs_this_run','actual_disjoint_wrapper_variables','seconds')},flush=True)
    return record


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--exponent',type=int,choices=(10,11),required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--maximum-lps',type=int,default=2000)
    p.add_argument('--resume',type=Path)
    p.add_argument('--low-rewrite',choices=('original','majority_pair'),default='original')
    p.add_argument('--witness-scope',choices=('teacher','arithmetic'),default='teacher')
    a=p.parse_args();run(a.exponent,a.output,a.seconds,a.maximum_lps,a.resume,a.low_rewrite,a.witness_scope)
