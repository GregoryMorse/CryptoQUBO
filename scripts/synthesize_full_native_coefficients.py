"""Full native quadratic-space LP-first synthesis, retaining saved witnesses.

Unlike integer-sublattice synthesis this uses EVERY quadratic coefficient.
Finite-domain and neighborhood success is not global QUBO feasibility.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates
from scripts.synthesize_native_zero_basis import near_energies,nearby_words,hamming_counterexample
from scripts.probe_conditional_scalar_charts import compact_farkas


def solve(env,n,zeros,wrong,initial_words,output,*,cap=128,seconds=90):
    import gurobipy as gp
    started=time.monotonic();d=n*(n+1)//2+1
    if n>40 or len(zeros)>4096 or not 1<=seconds<=120:raise ValueError('bounded native coefficient problem required')
    zeros=list(map(int,zeros));wrong=list(map(int,wrong));zero_set=set(zeros)
    if len(zero_set)!=len(zeros)or any(w in zero_set for w in wrong):raise ValueError('inconsistent complete care graph')
    cut_words=list(dict.fromkeys([*wrong,*map(int,initial_words)]))
    if any(not 0<=w<1<<n or w in zero_set for w in cut_words):raise ValueError('saved invalid word is malformed')
    _,Z=features(np.asarray(zeros,dtype=np.uint64),n);_,C=features(np.asarray(cut_words,dtype=np.uint64),n)
    Z=Z.astype(np.int64);C=C.astype(np.int64);near_words,invalid=nearby_words(zeros,n)
    F=np.vstack([np.column_stack([-np.eye(d,dtype=np.int64),np.ones(d,dtype=np.int64)]),
                 np.column_stack([np.eye(d,dtype=np.int64),np.ones(d,dtype=np.int64)])])
    result=dict(format='cryptoqubo.full-native-coefficient-synthesis.v1',status='full_native_coefficients_unresolved_NOT_infeasibility',
                core_variables=n,all_quadratic_coefficients=d,complete_good_zero_words=zeros,complete_conditional_wrong_words=wrong,
                cap=cap,invalid_words=cut_words.copy(),iterations=[],full_global_positivity_NOT_proved=True,
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():result['seconds']=time.monotonic()-started;atomic_json(output,result)
    known=set(cut_words);integer_mode=False;extra=[];save()
    with gp.Model('all_native_quadratic_coefficients',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.5
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Method=1
        model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
        q=model.addMVar(d+1,lb=-gp.GRB.INFINITY)
        norm_constraints=model.addConstr(F.astype(float)@q>=0)
        wrong_constraints=model.addConstr(C.astype(float)@q[:d]>=1)
        equality=model.addConstr(Z.astype(float)@q[:d]==0);model.setObjective(q[-1]);added=[]
        for iteration in range(120):
            remaining=seconds-(time.monotonic()-started)
            if remaining<=.1:break
            model.Params.TimeLimit=min(45,remaining)if not integer_mode else remaining
            model.optimize();entry=dict(iteration=iteration,integer_mode=integer_mode,solver_status=int(model.Status));result['iterations'].append(entry)
            if not model.SolCount:
                save()
                # A large LP may still be finding its first feasible basis.
                # Continue the SAME model after a short timeout;do not call
                # this infeasible or silently discard the remaining budget.
                if model.Status==gp.GRB.TIME_LIMIT and seconds-(time.monotonic()-started)>.2:continue
                break
            point=np.asarray(q.X[:d]);entry['numeric_norm']=float(q.X[-1])
            if not integer_mode and model.Status==gp.GRB.OPTIMAL and q.X[-1]>cap+1e-7:
                bound=model.addConstr(-q[-1]>=-cap);model.setObjective(0);model.optimize()
                if model.Status==gp.GRB.INFEASIBLE:
                    constraints=np.vstack([F,np.column_stack([C,np.zeros(len(C),dtype=np.int64)]),
                        *[np.r_[row,0][None,:]for row in extra],np.r_[np.zeros(d,dtype=np.int64),-1][None,:],
                        np.column_stack([Z,np.zeros(len(Z),dtype=np.int64)])])
                    rhs=np.r_[np.zeros(2*d,dtype=np.int64),np.ones(len(C)+len(extra),dtype=np.int64),-cap,np.zeros(len(Z),dtype=np.int64)]
                    ray=np.r_[np.asarray(norm_constraints.FarkasDual),np.asarray(wrong_constraints.FarkasDual),
                              *[float(c.FarkasDual)for c in added],float(bound.FarkasDual),np.asarray(equality.FarkasDual)]
                    proof=compact_farkas(constraints,rhs,len(constraints)-len(Z),ray)
                    result.update(status='exact_full_native_cap_infeasible_on_saved_witnesses'if proof else'numerically_infeasible_full_native_cap_NOT_exact',farkas=proof)
                save();break
            E=near_energies(point,n,zeros);violated=np.flatnonzero(invalid&(E<1-1e-7))
            if not len(violated):
                candidates=[]
                if integer_mode:candidates=[tuple(map(int,np.rint(point)))]
                else:
                    candidates=list(common_denominator_candidates(point,Z,maximum=cap,denominator_limit=32))
                rejected=False
                for candidate in candidates:
                    exact=np.asarray(candidate,dtype=np.int64)
                    if(np.max(abs(exact))>cap or np.any(Z@exact)or np.any(C@exact<1)
                            or any(int(row@exact)<1 for row in extra)or np.any(near_energies(candidate,n,zeros)[invalid]<1)):continue
                    word,complete,checks=hamming_counterexample(candidate,n,zeros,3,max(.01,min(5,seconds-(time.monotonic()-started))))
                    probe=dict(radius=3,complete=complete,assignments_with_duplicates=checks,word=word)
                    if word is not None:
                        from scripts.profile_conditional_parent_ratio import evaluate
                        probe.update(candidate_coefficients=list(candidate),energy=evaluate(candidate,word,n))
                        _,row=features(np.asarray([word],dtype=np.uint64),n);row=row[0].astype(np.int64)
                        if word in known:raise ValueError('exact candidate violates an enforced witness')
                        known.add(word);result['invalid_words'].append(word);extra.append(row)
                        added.append(model.addConstr(row.astype(float)@q[:d]>=1));rejected=True
                    result.setdefault('radius3_probes',[]).append(probe)
                    if word is None:
                        result.update(status='integer_full_native_candidate_REQUIRES_global_gap_proof',coefficients=list(candidate),maxQ=int(np.max(abs(exact))),
                                      radius3_complete=complete,NNZ=int(np.sum(exact!=0)))
                        save();return result
                    break
                if rejected:save();continue
                if not integer_mode:
                    result['last_numeric_coefficients']=list(map(float,point));integer_mode=True;last_norm=float(q.X[-1])
                    q[:d].VType=gp.GRB.INTEGER;model.addConstr(q[-1]<=cap)
                    q.Start=np.r_[np.rint(point),min(cap,round(last_norm))];model.Params.MIPFocus=1;model.Params.SolutionLimit=1
                    save();continue
                save();break
            order=list(map(int,violated[np.argsort(E.ravel()[violated])[:512]]))
            for j in range(len(E)):
                indices=np.flatnonzero(invalid[j]&(E[j]<1-1e-7))
                if len(indices):order.extend(j*len(zeros)+int(i)for i in indices[np.argsort(E[j,indices])[:2]])
            order=sorted(set(order),key=lambda j:E.ravel()[j]);new=[]
            for j in order:
                word=int(near_words.ravel()[j])
                if word in known:continue
                known.add(word);new.append(word)
                if len(new)==128:break
            if not new:save();break
            _,rows=features(np.asarray(new,dtype=np.uint64),n);rows=rows.astype(np.int64)
            for row in rows:extra.append(row);added.append(model.addConstr(row.astype(float)@q[:d]>=1))
            result['invalid_words'].extend(new);entry['new_cuts']=len(new);save()
    save();return result


def run(checkpoint,output,seconds=90,cap=128):
    import gurobipy as gp
    saved=json.loads(checkpoint.read_text())
    if output.exists():raise ValueError('fresh output required;retain source checkpoint')
    # Full exact reconstruction of its zeros/cuts was independently audited
    # previously;recheck the saved source integer basis against every zero.
    n=saved['core_variables'];zeros=saved['complete_good_zero_words'];wrong=saved['complete_conditional_wrong_words']
    _,Z=features(np.asarray(zeros,dtype=np.uint64),n)
    if np.any(Z.astype(np.int64)@np.asarray(saved['basis'],dtype=np.int64).T):raise ValueError('source zero basis changed')
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve(env,n,zeros,wrong,[c['word']for c in saved['near_invalid_cuts']],output,cap=cap,seconds=seconds)
    result.update(checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),source_query=saved['source_query'],
                  source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'])
    atomic_json(output,result);print(result['status'],'variables',n,'native coefficients',result['all_quadratic_coefficients'],'maxQ',result.get('maxQ'),'cuts',len(result['invalid_words']),flush=True);return result


def control(output):
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        positive=solve(env,3,[0,1,2,7],[4,5,6,3],[],output.with_suffix('.AND.json'),cap=3,seconds=8)
        negative=solve(env,3,[0,1,2,7],[4,5,6,3],[],output.with_suffix('.cap2.json'),cap=2,seconds=8)
    if positive.get('maxQ')!=3 or not negative.get('farkas'):raise ValueError('full native coefficient controls failed')
    atomic_json(output,dict(status='full_native_coefficient_controls_passed',positive=positive['status'],negative=negative['status']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--cap',type=int,default=128);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.checkpoint:run(a.checkpoint,a.output,a.seconds,a.cap)
    else:p.error('checkpoint or controls required')
