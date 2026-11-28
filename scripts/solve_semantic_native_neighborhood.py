"""Arithmetic-labelled LP/ILP: valid extra minterms may have zero energy.

Required selected zeros preserve complete unit coverage. Elsewhere the
threshold is0for valid arithmetic and1for invalid arithmetic. This finite
search is not a semantic global certificate and never promotes catalogs.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_inverse_decoder import thresholds
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.synthesize_native_zero_basis import nearby_words,near_energies


def choose_semantic_rows(words,energies,rhs,active,maximum=1024):
    W,E,R=map(np.asarray,(words,energies,rhs))
    if W.shape!=E.shape or W.shape!=R.shape or W.ndim!=2:raise ValueError('matching semantic neighborhoods required')
    candidates=[]
    for j in range(len(W)):
        bad=np.flatnonzero(E[j]<R[j]-1e-6)
        for index in bad[np.argsort(E[j,bad]-R[j,bad],kind='stable')[:2]]:
            word=int(W[j,index])
            if word not in active:candidates.append((float(E[j,index]-R[j,index]),word))
    selected=[];seen=set()
    for _,word in sorted(candidates):
        if word not in seen:
            seen.add(word);selected.append(word)
            if len(selected)>=maximum:break
    return selected


def solve(zeros,indices,n,words,decoder,seed,output,*,cap=64,seconds=150,threads=2,metadata=None):
    import gurobipy as gp
    began=time.monotonic();deadline=began+seconds;d=n*(n+1)//2+1
    if not 1<=n<=40 or not 1<=len(zeros)<=2048 or not 1<=cap<=64 or not 1<=threads<=2:
        raise ValueError('bounded native semantic prototype required')
    _,Z=features(zeros,n);Z=Z.astype(np.int64);seed=np.asarray(seed,dtype=float)
    if seed.shape!=(d,)or np.max(np.abs(Z@seed))>1e-6 or np.any(thresholds(zeros,decoder,n)):
        raise ValueError('required completeness zeros are not valid arithmetic')
    W,_=nearby_words(zeros,n);R=np.empty(W.size,dtype=np.int8)
    for start in range(0,W.size,32768):R[start:start+32768]=thresholds(W.flat[start:start+32768],decoder,n)
    R=R.reshape(W.shape);known=set(map(int,words));zero_set=set(zeros)
    if known&zero_set:raise ValueError('known rows should not duplicate required zero equations')
    result=dict(format='cryptoqubo.arithmetic-labelled-native-neighborhood.v1',status='building_semantic_native_master',
                core_variables=n,complete_good_zero_words=zeros,coefficient_cap=cap,
                threshold_rule='valid arithmetic >=0;invalid arithmetic >=1;required coverage words exactly0',
                trace=[],integer_points=[],all_radius_two_threshold_zero_rows=int(np.sum(R==0)),
                all_radius_two_rows=R.size,semantic_global_certificate_NOT_proved=True,catalog_mutated=False,
                incompatible_with_legacy_all_invalid_words_positive_schema=True)
    if metadata:result.update(metadata)
    def save():
        ordered=sorted(known);result.update(seconds=time.monotonic()-began,known_words=ordered,known_thresholds=thresholds(ordered,decoder,n).tolist())
        atomic_json(output,result)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('arithmetic_group_native_feasibility',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=threads;model.Params.SoftMemLimit=3
            model.Params.Method=1;model.Params.LPWarmStart=2;model.Params.Aggregate=0
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(d,lb=-cap,ub=cap);t=model.addVar(lb=0,ub=cap)
            model.addConstr(q<=t);model.addConstr(q>=-t);model.setObjective(t)
            model.addMConstr(sparse.csr_matrix(Z[indices]),q,gp.GRB.EQUAL,np.zeros(len(indices)))
            active=set()
            def add(new):
                fresh=sorted(set(map(int,new))-active)
                if not fresh:return
                _,F=features(fresh,n);rhs=thresholds(fresh,decoder,n)
                model.addMConstr(sparse.csr_matrix(F),q,gp.GRB.GREATER_EQUAL,rhs)
                active.update(fresh);known.update(fresh)
            add(known);model.update();q.PStart=seed;t.PStart=float(np.max(np.abs(seed)))
            integer=False
            for iteration in range(96):
                remaining=deadline-time.monotonic()
                if remaining<3:break
                model.Params.TimeLimit=min(45 if iteration==0 or integer else 15,remaining-2);model.optimize()
                row=dict(iteration=iteration,integer_mode=integer,solver_status=int(model.Status),sol_count=int(model.SolCount),
                         model_seconds=float(model.Runtime),known_rows=len(active));result['trace'].append(row)
                if not model.SolCount:
                    result['status']='semantic_native_solver_unresolved_OR_numeric_negative_NOT_proof';save();break
                point=np.asarray(q.X)
                if integer:point=np.rint(point).astype(np.int64)
                tol=0 if integer else 1e-6
                ordered=sorted(active);_,F=features(ordered,n);rhs=thresholds(ordered,decoder,n)
                if np.max(np.abs(Z@point))>tol or np.any(F.astype(np.int64)@point<rhs-tol):
                    raise ValueError('semantic point failed zeros or exact arithmetic thresholds')
                E=near_energies(point,n,zeros);bad=E<R-tol
                row.update(maxQ=float(np.max(np.abs(point))),semantic_radius_two_violations=int(np.sum(bad)))
                result['last_point_coefficients']=point.tolist()
                if np.any(bad):
                    fresh=choose_semantic_rows(W,E,R,active)
                    if not fresh:raise ValueError('semantic violation produced no fresh row')
                    add(fresh);row['new_semantic_radius_two_rows']=len(fresh);save();continue
                row['complete_arithmetic_radius_two_checked']=True
                if not integer:
                    result.update(status='semantic_LP_radius_two_feasible_NOT_global',numeric_coefficients=point.tolist())
                    save();q.VType=gp.GRB.INTEGER
                    scale=max(1.,min(4.,.8*cap/max(1.,float(np.max(np.abs(point))))))
                    q.Start=np.clip(np.rint(scale*point),-cap,cap);model.setObjective(0)
                    model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1;integer=True;continue
                result['integer_points'].append(dict(coefficients=point.tolist(),maxQ=int(np.max(np.abs(point))),
                    all_required_zeros_exact=True,all_known_arithmetic_thresholds_exact=True,
                    all_radius_two_arithmetic_thresholds_exact=True,semantic_global_proof_REQUIRED=True))
                result.update(status='semantic_integer_radius_two_point_REQUIRES_global_certificate',coefficients=point.tolist(),maxQ=int(np.max(np.abs(point))))
                save();return result
            if result['status']=='building_semantic_native_master':result['status']='semantic_native_budget_unresolved_NOT_infeasibility'
            save()
    return result


def run(kernel,decoder_path,master,witness,witness_audit,output):
    k=json.loads(kernel.read_text());d=json.loads(decoder_path.read_text());m=json.loads(master.read_text());w=json.loads(witness.read_text());a=json.loads(witness_audit.read_text())
    sha=hashlib.sha256(kernel.read_bytes()).hexdigest()
    if(output.exists()or d['kernel_sha256']!=sha or m['kernel_sha256']!=sha or w['kernel_sha256']!=sha
       or d['status']!='source_bound_native_affine_decoder_and_semantic_census_verified'
       or a['source_sha256']!=hashlib.sha256(witness.read_bytes()).hexdigest()
       or a['status']!='rational_native_neighborhood_independently_verified_by_literal_monomials'):
        raise ValueError('fresh source-bound arithmetic decoder and exact seed required')
    metadata=dict(kernel_sha256=sha,source_decoder_sha256=hashlib.sha256(decoder_path.read_bytes()).hexdigest(),
                  source_master_sha256=hashlib.sha256(master.read_bytes()).hexdigest(),source_witness_sha256=hashlib.sha256(witness.read_bytes()).hexdigest())
    r=solve(k['complete_good_zero_words'],k['basis_proof']['independent_zero_rows'],40,m['invalid_words'],d['decoder'],
            np.asarray(w['numerator_coefficients'],dtype=float)/w['denominator'],output,metadata=metadata)
    atomic_json(output,r);print(r['status'],r.get('maxQ'),r['seconds'],flush=True)


def control(output):
    decoder=dict(modulus=16,target=1,left_offset=1,right_offset=1,left_weights=[8,8,8],right_weights=[0,0,0])
    r=solve([0],[0],3,list(range(1,8)),decoder,[1,1,1,0,0,0,0],output.with_suffix('.point.json'),cap=4,seconds=15,threads=1)
    if not r.get('coefficients'):raise ValueError('semantic arithmetic native control failed')
    _,F=features(range(8),3)
    if np.any(F.astype(np.int64)@np.asarray(r['coefficients'])<thresholds(range(8),decoder,3)):raise ValueError('semantic full-cube control failed')
    atomic_json(output,dict(status='arithmetic_labelled_native_positive_control_passed',point=r))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','decoder','master','witness','witness-audit','output'):p.add_argument('--'+name,type=Path,required=name=='output')
    p.add_argument('--control',action='store_true');v=p.parse_args()
    if v.control:control(v.output)
    else:run(v.kernel,v.decoder,v.master,v.witness,v.witness_audit,v.output)
