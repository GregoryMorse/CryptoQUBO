"""Incremental SAT/LP interval Benders with ALL physical affine phases.

Every learned inequality is an independently integer-checked null dependency
of the actual all-retained count design. Large exact weights use binary
bit-heap CNF,not unary/PB-library expansion. The search state preserves all
exact theory cuts across bounded continuations. No timeout is infeasibility.
"""
from pathlib import Path
from threading import Timer
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import load_case,design,replay_interval_cut,recover_interval_cut,try_integer,verify_joint_reuse,sha
from scripts.search_phase_threshold_benders import phase_cnf
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,problem,carry,technology,seed_report,portfolio,output,*,removed_mask,seconds=75,maximum_iterations=1000,resume=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 5<=seconds<=180 or not 1<=maximum_iterations<=3000:raise ValueError('bounded incremental phase search required')
    started=time.monotonic();deadline=started+seconds;data,A,N,minor,forms,old,carry_bits=load_case(source,problem,carry,technology,seed_report)
    if not 2<=removed_mask.bit_count()<=old.shape[1]:raise ValueError('strict one-output replacement target required')
    B,retained=design(A,old,removed_mask);target=np.bitwise_xor.reduce(old[:,[j for j in range(old.shape[1])if removed_mask>>j&1]],axis=1)
    clauses,labels,top=phase_cnf(A,target);clauses.append([labels[0]if int(target[0])else-labels[0]])
    # S->3-S complements its output,so this constant-phase anchor loses nothing.
    arithmetic=WeightedCNF(top);pushed=0;cuts=[];seen=set();master_history=[]
    result=dict(format='cryptoqubo.all-affine-phase-retained-interval-benders.v1',status='running',removed_mask=removed_mask,
        control=bool(data.get('control',False)),
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(technology),
        retained_teacher=data['retained_teacher'],retained_teacher_forms_sha256=data['retained_teacher_forms_sha256'],
        all_physical_affine_phases_allowed=True,constant_phase_complement_symmetry_fixed=True,
        retained_teacher_indices=retained,phase_variables=A.shape[1],care_rows=len(A),count_coefficients=B.shape[1],
        cuts=cuts,iterations=0,imported_exact_cuts=0,LP_feasible=0,weighted_cut_encodings=0,SAT_variable_guard_hits=0,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        result.update(seconds=time.monotonic()-started,SAT_variables=arithmetic.top,SAT_clauses=len(clauses)+len(arithmetic.clauses),master_history=master_history)
        atomic_json(output,result)
    initial=[]
    prior=json.loads(portfolio.read_text())
    if(prior['source_sha256']!=sha(source)or prior['problem_sha256']!=sha(problem)
            or prior.get('retained_teacher_forms_sha256')!=data['retained_teacher_forms_sha256']):raise ValueError('phase portfolio source or exact teacher outputs changed')
    for row in prior['queries']:
        if row['removed_mask']==removed_mask and row.get('exact_interval_cut'):initial.append(row['exact_interval_cut'])
    if resume is not None:
        saved=json.loads(resume.read_text())
        if(saved['removed_mask']!=removed_mask or saved['source_sha256']!=sha(source)or saved['problem_sha256']!=sha(problem)
                or saved['technology_bank_sha256']!=sha(technology)
                or saved.get('retained_teacher_forms_sha256')!=data['retained_teacher_forms_sha256']):raise ValueError('resumed exact theory source/teacher changed')
        initial.extend(record['dependency']for record in saved['cuts']);result['resumed_from_sha256']=sha(resume)
        if saved.get('unencoded_exact_cut')is not None:initial.append(saved['unencoded_exact_cut'])
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as master,gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start();master.set_phases([-j for j in range(1,A.shape[1]+1)])
        master.append_formula(arithmetic.clauses);pushed=len(arithmetic.clauses)
        def learn(cut,truth=None,imported=False):
            nonlocal pushed
            replay_interval_cut(B,cut,truth)
            signature=tuple(zip(cut['rows'],cut['weights']))
            if signature in seen:
                if truth is not None:raise ValueError('SAT master returned a label vector forbidden by an existing exact cut')
                return True
            encoding='binary_weighted_interval'
            try:arithmetic.interval(labels,cut);result['weighted_cut_encodings']+=1
            except MemoryError:
                result['SAT_variable_guard_hits']+=1;result['unencoded_exact_cut']=cut
                result['status']='SAT_variable_guard_checkpoint_NOT_infeasibility';return False
            seen.add(signature)
            master.append_formula(arithmetic.clauses[pushed:]);pushed=len(arithmetic.clauses)
            cuts.append(dict(dependency=cut,encoding=encoding,imported=imported));result['imported_exact_cuts']+=int(imported)
            return True
        for cut in initial:
            if not learn(cut,imported=True):save();return result
            opposite=dict(cut,weights=[-w for w in cut['weights']],negative_weight_sum=sum(w for w in cut['weights']if w>0))
            if not learn(opposite,imported=True):save();return result
        with gp.Model('continuous_all_retained_interval_oracle',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.
            model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            coeff=model.addMVar(B.shape[1],lb=-gp.GRB.INFINITY);low=model.addConstr(B.astype(float)@coeff>=0);high=model.addConstr(-B.astype(float)@coeff>=-1);model.setObjective(0)
            save()
            for iteration in range(maximum_iterations):
                if time.monotonic()>=deadline:result['status']='deadline_NOT_infeasibility';break
                before=time.monotonic();timer=Timer(min(2,max(.01,deadline-time.monotonic())),master.interrupt);timer.daemon=True;timer.start()
                answer=master.solve_limited(expect_interrupt=True);timer.cancel();master.clear_interrupt()
                sat_seconds=time.monotonic()-before
                if answer is None:result['status']='SAT_master_timeout_NOT_infeasibility';break
                if not answer:
                    proof=master.get_proof();proof_path=output.with_suffix('.sat-proof.txt');proof_path.write_text('\n'.join(proof)+'\n')
                    cnf_path=output.with_suffix('.cnf');all_clauses=[*clauses,*arithmetic.clauses]
                    with cnf_path.open('w')as f:
                        f.write(f'p cnf {arithmetic.top} {len(all_clauses)}\n')
                        for row in all_clauses:f.write(' '.join(map(str,row))+' 0\n')
                    result.update(status='SAT_master_reported_UNSAT_NOT_independently_replayed',SAT_proof_sha256=sha(proof_path),CNF_sha256=sha(cnf_path));break
                assignment={v for v in master.get_model()if v>0};phase=np.asarray([int(j+1 in assignment)for j in range(A.shape[1])],dtype=np.int64)
                truth=target^(A@phase%2)
                if any(int(truth[i])!=int(labels[i]in assignment)for i in range(len(A))):raise ValueError('phase CNF label mismatch')
                if truth[0]!=target[0]:raise ValueError('constant-complement symmetry anchor violated')
                low.RHS=2*truth;high.RHS=-2*truth-1;model.Params.TimeLimit=min(2,max(.01,deadline-time.monotonic()));before=time.monotonic();model.optimize()
                trace=dict(iteration=iteration,SAT_seconds=sat_seconds,LP_seconds=time.monotonic()-before,LP_status=int(model.Status))
                result['iterations']=iteration+1
                if model.SolCount:
                    result['LP_feasible']+=1;result.update(candidate_phase=list(map(int,phase)),numeric_count_coefficients=list(map(float,coeff.X)))
                    form,info=try_integer(model,coeff,B,truth,seconds=min(2,max(.01,deadline-time.monotonic())));result.update(info)
                    if form is not None:
                        audit=verify_joint_reuse(A,N,minor,carry_bits,forms,removed_mask,form)
                        result.update(status='verified_all_phase_retained_count_REQUIRES_native_composition',**audit)
                    else:result['status']='LP_feasible_integer_stage_unresolved_NOT_a_QUBO'
                    master_history.append(trace);break
                if model.Status!=gp.GRB.INFEASIBLE:result['status']='LP_oracle_unresolved_NOT_infeasibility';master_history.append(trace);break
                cut=recover_interval_cut(B,truth,low.FarkasDual,high.FarkasDual)
                if cut is None:result['status']='LP_reject_without_exact_cut_NOT_a_learned_exclusion';master_history.append(trace);break
                if not learn(cut,truth):master_history.append(trace);break
                if not learn(dict(cut,weights=[-w for w in cut['weights']],negative_weight_sum=sum(w for w in cut['weights']if w>0))):master_history.append(trace);break
                trace.update(cut_rows=len(cut['rows']),negative_weight_sum=cut['negative_weight_sum']);master_history.append(trace)
                if iteration%10==0:save()
            else:result['status']='iteration_limit_NOT_infeasibility'
    save();print({k:result.get(k)for k in('status','removed_mask','iterations','LP_feasible','outputs','SAT_variables','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','technology','seed-report','portfolio','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--removed-mask',type=int,required=True);p.add_argument('--seconds',type=float,default=75);p.add_argument('--maximum-iterations',type=int,default=1000);p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.technology,a.seed_report,a.portfolio,a.output,removed_mask=a.removed_mask,seconds=a.seconds,maximum_iterations=a.maximum_iterations,resume=a.resume)
