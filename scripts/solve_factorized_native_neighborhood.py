"""All-radius-two native coefficient synthesis with shared sparse gradients.

475 integer BASIS COEFFICIENT variables and81920continuous gradient helpers
are offline synthesis variables,not physical QUBO bits. All native integer
coefficients in the cap are available via the independently certified full
lattice. Any positive remains conditional until a separate global proof.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time
import numpy as np
from scipy import sparse

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.factorized_quadratic_neighborhood import gradient_map,pair_batch,coordinate_bounds
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.synthesize_native_zero_basis import nearby_words,near_energies,hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.repair_native_energy_metric import global_counterexample


def solve(B,zeros,n,bounds,known,output,*,cap=64,seconds=300,parent=None,hint=None,threads=2,metadata=None):
    import gurobipy as gp
    start=time.monotonic();deadline=start+seconds;B=np.asarray(B,dtype=np.int64);bounds=np.asarray(bounds,dtype=np.int64)
    m=len(zeros);d=n*(n+1)//2+1;k=len(B);ng=m*n;nv=d+ng+k
    if(n>40 or m>2048 or B.shape!=(k,d)or k>475 or len(bounds)!=k
       or np.max(np.abs(B),initial=0)>10**6 or np.any(bounds<0)or np.max(bounds,initial=0)>10**9
       or not 1<=cap<=128 or not 1<=threads<=2):raise ValueError('bounded reviewed sparse native model required')
    _,Z=features(zeros,n);Z=Z.astype(np.int64);zero_set=set(zeros);known=set(map(int,known))
    if np.any(Z@B.T)or known&zero_set or any(not 0<=w<1<<n for w in known):raise ValueError('native basis or retained words changed the zero graph')
    A,single_rhs=gradient_map(zeros,n);W,invalid=nearby_words(zeros,n)
    result=dict(format='cryptoqubo.factorized-native-radius-two.v1',status='building_sparse_factorized_neighborhood',
        physical_native_bits=n,native_coefficients=d,offline_integer_basis_variables=k,offline_gradient_helpers=ng,
        offline_total_variables=nv,gradient_helpers_are_NOT_physical_QUBO_auxiliaries=True,
        complete_good_zero_words=zeros,inherited_invalid_words=sorted(known),invalid_words=sorted(known),
        cap=cap,integer_coordinate_bounds=bounds.tolist(),all_radius_two_constraints_enforced=False,
        trace=[],candidates=[],global_positivity_NOT_proved=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if metadata:result.update(metadata)
    def save():result.update(seconds=time.monotonic()-start,invalid_words=sorted(known));atomic_json(output,result)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('factorized_all_native_radius_two',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=threads;model.Params.SoftMemLimit=8
            # Eliminating gradients would recreate the huge dense system.
            model.Params.Aggregate=0;model.Params.Presolve=2;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            lower=np.r_[np.full(d,-cap),single_rhs,-bounds];upper=np.r_[np.full(d,cap),np.full(ng,n*cap),bounds]
            u=model.addMVar(nv,lb=lower,ub=upper);q=u[:d];z=u[d+ng:]
            # q=B^Tz;the full certified integer lattice makes this exact
            # after z is switched to integral. No arbitrary coordinate box.
            native_map=sparse.hstack((sparse.eye(d,format='csr'),sparse.csr_matrix((d,ng)),-sparse.csr_matrix(B.T)),format='csr')
            model.addMConstr(native_map,u,gp.GRB.EQUAL,np.zeros(d))
            definitions=sparse.hstack((-A,sparse.eye(ng,format='csr'),sparse.csr_matrix((ng,k))),format='csr')
            model.addMConstr(definitions,u,gp.GRB.EQUAL,np.zeros(ng))
            pair_count=n*(n-1)//2;added_pairs=0
            for first in range(0,pair_count,32):
                C,rhs,_=pair_batch(zeros,n,first,min(first+32,pair_count),nv)
                model.addMConstr(C,u,gp.GRB.GREATER_EQUAL,rhs);added_pairs+=len(rhs)
                result.update(phase='building_pair_rows',pair_rows_built=added_pairs);save()
                if time.monotonic()>deadline-min(20,seconds*.25):
                    result['status']='factorized_model_construction_wall_unresolved';save();return result
            active=set()
            def add_words(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return
                if any(w in zero_set or not 0<=w<1<<n for w in fresh):raise ValueError('invalid source word added as a positive constraint')
                _,F=features(fresh,n)
                model.addMConstr(sparse.csr_matrix(F),q,gp.GRB.GREATER_EQUAL,np.ones(len(fresh)))
                active.update(fresh);known.update(fresh)
            add_words(known);model.update();model.setObjective(0)
            result.update(status='factorized_continuous_feasibility_running',phase='continuous_LP',
                all_radius_two_constraints_enforced=True,single_flip_bounds=ng,pair_flip_rows=added_pairs,
                model_variables=model.NumVars,model_constraints=model.NumConstrs,model_nonzeros=model.NumNZs)
            save();model.Params.TimeLimit=max(.1,min(60,deadline-time.monotonic()-10));model.optimize()
            result['LP_status']=int(model.Status);result['LP_iterations']=float(model.IterCount)
            if not model.SolCount:
                result['status']='factorized_continuous_model_unresolved_OR_numeric_negative_NOT_exact_infeasibility';save();return result
            point=np.asarray(q.X,dtype=float);g=A@point
            _,F=features(sorted(known),n)
            near=near_energies(point,n,zeros)
            if(np.max(np.abs(Z@point))>1e-5 or np.any(g<single_rhs-1e-5)
               or np.any(F@point<1-1e-5)or np.any(near[invalid]<1-1e-5)):
                raise ValueError('continuous point failed explicit native neighborhood audit')
            result.update(status='factorized_numeric_all_radius_two_feasible',numeric_coefficients=point.tolist(),
                numeric_maxQ=float(np.max(np.abs(point))),numeric_minimum_invalid_radius_two_energy=float(np.min(near[invalid])),
                numeric_point_NOT_integer_or_global_certificate=True);save()
            z.VType=gp.GRB.INTEGER;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            if hint is not None:
                # A caller may provide a checked integer kernel vector and
                # its exact coordinates. It is a hint,not a feasible start.
                hq,hz=hint
                if not np.array_equal(np.asarray(hz,dtype=np.int64)@B,np.asarray(hq,dtype=np.int64)):
                    raise ValueError('integer start hint is not in the exact native lattice')
                z.VarHintVal=np.asarray(hz,dtype=float)
            result.update(status='factorized_integer_feasibility_running',phase='integer_MIP');save()
            for iteration in range(4):
                remaining=deadline-time.monotonic()
                if remaining<4:break
                model.Params.TimeLimit=max(.1,min(90,remaining-3));model.optimize()
                row=dict(iteration=iteration,solver_status=int(model.Status),sol_count=int(model.SolCount),
                         nodes=float(model.NodeCount),runtime=float(model.Runtime));result['trace'].append(row);save()
                if not model.SolCount:
                    if model.Status==gp.GRB.INFEASIBLE:result['status']='solver_fixed_native_cap_infeasible_NO_external_certificate';break
                    continue
                coordinates=np.rint(z.X).astype(np.int64);candidate=tuple(map(int,coordinates@B));qq=np.asarray(candidate,dtype=np.int64)
                if np.any(np.abs(coordinates)>bounds)or max(map(abs,candidate))>cap or np.any(Z@qq):raise ValueError('integer point violated exact native/coordinate bounds')
                _,F=features(sorted(known),n);near=near_energies(candidate,n,zeros)
                if np.any(F.astype(np.int64)@qq<1)or np.any(near[invalid]<1):raise ValueError('integer point failed full retained/radius2audit')
                record=dict(coefficients=candidate,basis_coordinates=coordinates.tolist(),maxQ=max(map(abs,candidate)),
                            all_radius_two_words_exactly_checked=True,all_retained_words_exactly_checked=True)
                result['candidates'].append(record);save()
                word,complete,checks=hamming_counterexample(candidate,n,zeros,3,min(5,max(.01,deadline-time.monotonic()-1)))
                record.update(radius_three_complete=complete,radius_three_checks=checks)
                if word is not None:
                    record['radius_three_counterexample']=dict(word=word,energy=evaluate(candidate,word,n));add_words([word]);save();continue
                if parent is not None and deadline-time.monotonic()>1:
                    counter=global_counterexample(env,parent,candidate,n,min(4,deadline-time.monotonic()))
                    record['global_MILP_query']=counter
                    if counter.get('word')is not None:add_words([counter['word']]);save();continue
                result.update(status='integer_all_radius_two_point_REQUIRES_exact_global_proof',coefficients=candidate,maxQ=max(map(abs,candidate)))
                save();return result
            if result['status']=='factorized_integer_feasibility_running':result['status']='factorized_native_integer_search_unresolved_NOT_infeasibility'
            save();return result


def run(kernel,saturation,audit,cuts,parent,output,cap=64,seconds=300):
    k=json.loads(kernel.read_text());s=json.loads(saturation.read_text());a=json.loads(audit.read_text());p=json.loads(parent.read_text())
    if output.exists()or k['core_variables']!=40 or s['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest():raise ValueError('fresh source-bound native40model required')
    if a['status']!='native_full_integer_lattice_saturation_independently_proved'or a['source_saturation_sha256']!=hashlib.sha256(saturation.read_bytes()).hexdigest():raise ValueError('independent full integer basis proof required')
    B=np.asarray(s['full_integer_basis'],dtype=np.int64);U=np.asarray(a['integer_generator_containment_coordinates'],dtype=np.int64)
    bounds=coordinate_bounds(U,cap,16);known=set(k['initial_invalid_words']);metadata=[]
    for path in cuts:
        r=json.loads(path.read_text())
        if r['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or r['source_query']!=k['source_query']:raise ValueError('retained counterexample chart differs')
        known.update(r['invalid_words']);metadata.append(dict(path=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    parent_coefficients=p['parent_coefficients']
    if(len(parent_coefficients)!=821 or any(type(v)is not int for v in parent_coefficients)
       or any(evaluate(tuple(parent_coefficients),w,40)for w in(*k['complete_good_zero_words'],*k['complete_conditional_wrong_words']))):
        raise ValueError('parent polynomial does not match the fixed conditional graph')
    binding=dict(kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),saturation_sha256=hashlib.sha256(saturation.read_bytes()).hexdigest(),
                 independent_saturation_audit_sha256=hashlib.sha256(audit.read_bytes()).hexdigest(),parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
                 source_query=k['source_query'],retained_cut_sources=metadata,full_native_integer_space_within_cap_covered=True)
    result=solve(B,k['complete_good_zero_words'],40,bounds,known,output,cap=cap,seconds=seconds,parent=parent_coefficients,metadata=binding)
    atomic_json(output,result);print(result['status'],result.get('maxQ'),result['seconds'],flush=True)


def control(output):
    B=np.asarray([[0,0,1,-1,0,0,0],[0,0,1,0,-1,0,0],[0,0,1,0,0,-1,0]],dtype=np.int64)
    zeros=[0,1,2,7];known=[3,4,5,6]
    positive=solve(B,zeros,3,np.full(3,3),known,output.with_suffix('.positive.json'),cap=3,seconds=20,threads=1)
    negative=solve(B,zeros,3,np.full(3,2),known,output.with_suffix('.negative.json'),cap=2,seconds=20,threads=1)
    if not positive.get('coefficients')or negative.get('LP_status')!=3:raise ValueError('factorized AND positive/cap2negative controls failed')
    q=positive['coefficients'];_,F=features(range(8),3);E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if set(map(int,np.flatnonzero(E==0)))!=set(zeros)or np.any(E[known]<1):raise ValueError('all small control words failed direct integer audit')
    atomic_json(output,dict(status='factorized_sparse_gradient_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','saturation','audit','parent'):parser.add_argument('--'+name,type=Path)
    parser.add_argument('--cuts',type=Path,nargs='+');parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--control',action='store_true');parser.add_argument('--cap',type=int,default=64)
    parser.add_argument('--seconds',type=float,default=300);a=parser.parse_args()
    if a.control:control(a.output)
    else:run(a.kernel,a.saturation,a.audit,a.cuts,a.parent,a.output,a.cap,a.seconds)
