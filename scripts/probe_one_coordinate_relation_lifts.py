"""Extend a near-matching verified cell by one existing affine coordinate."""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.two_face_relation_cells import glue_quadratic_faces
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_conditional_scalar_charts import compact_farkas


def lift_face(env,q,good,extra,seconds=2):
    import gurobipy as gp
    n=good.shape[1];bits,X=features(np.arange(1<<n,dtype=np.uint64),n);bits=bits.astype(np.int64);E=X.astype(np.int64)@np.asarray(q,dtype=np.int64)
    good_words=good@np.asarray([1<<i for i in range(n)],dtype=np.int64);energy=E[good_words];blocked=np.flatnonzero((extra==0)&(energy>0))
    if len(blocked):return dict(status='exact_wrong_zero_face_good_row_obstruction',row=int(blocked[0]))
    M=np.column_stack([np.ones(len(bits),dtype=np.int64),bits]);rows=np.flatnonzero(extra==1)
    equality=np.sum(M[good_words[rows]],axis=0,dtype=np.int64);rhs=-int(np.sum(energy[rows]))
    with gp.Model('one_coordinate_shared_quadratic_part',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=seconds;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.SoftMemLimit=.5
        L=model.addMVar(n+1,lb=-gp.GRB.INFINITY);ge=model.addConstr(M.astype(float)@L>=-E);zero=model.addConstr(equality.astype(float)@L==rhs)
        model.setObjective(0);model.optimize();report=dict(LP_status=int(model.Status),status='one_coordinate_lift_unresolved_NOT_infeasibility')
        if model.Status==gp.GRB.INFEASIBLE:
            proof=compact_farkas(np.vstack([M,equality]),np.r_[-E,rhs],len(M),np.r_[np.asarray(ge.FarkasDual),float(zero.FarkasDual)])
            report.update(status='exact_fixed_base_and_extra_affine_face_lift_infeasible'if proof else'numerical_lift_infeasibility_NOT_exact',farkas=proof)
        elif model.SolCount:
            point=np.asarray(L.X);report.update(status='numeric_lift_feasible_NEEDS_integer_recovery',numeric_affine_difference=list(map(float,point)))
            for denominator in range(1,129):
                if np.max(abs(point*denominator))>10**6:break
                integral=np.rint(point*denominator).astype(np.int64)
                if int(equality@integral)!=denominator*rhs or np.any(M@integral<-denominator*E):continue
                lifted=glue_quadratic_faces(tuple(int(denominator*v)for v in q),tuple(map(int,integral)));divisor=gcd(*lifted);lifted=tuple(v//divisor for v in lifted)
                Z=features((good_words.astype(np.uint64)|(extra.astype(np.uint64)<<np.uint64(n))),n+1)[1].astype(np.int64)
                if np.any(Z@np.asarray(lifted,dtype=np.int64)):raise ValueError('two-face integer lift lost complete source good graph')
                report.update(status='integer_nonnegative_two_face_lift',coefficients=list(lifted),denominator=denominator,affine_difference=list(map(int,integral)));break
    return report


def run(moments,checkpoint,output,seconds=35):
    import gurobipy as gp
    started=time.monotonic();before=json.loads(moments.read_text());source=json.loads(checkpoint.read_text())
    if output.exists()or before['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('fresh source-bound relation lift required')
    n=source['core_variables'];native=((np.asarray(source['complete_good_zero_words'],dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    F=np.asarray(before['feature_forms'],dtype=np.int64);p=np.asarray(before['feature_polarities'],dtype=np.int64);D=np.column_stack([np.ones(len(native),dtype=np.int64),native]);G=(D@F.T)^p
    chosen=before['best']['selected_features'];q=tuple(before['best']['template']['coefficients']);small=G[:,chosen]
    words=small@np.asarray([1<<i for i in range(6)],dtype=np.int64);cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64);E=cube@np.asarray(q,dtype=np.int64);badrows=np.flatnonzero(E[words]>0)
    if np.any(E<0)or int(E[words].sum())!=before['best']['aggregate_good_energy']:raise ValueError('base technology or residual count differs')
    candidates=[int(i)for i in np.flatnonzero(np.all(G[badrows]==1,axis=0))if i not in chosen]
    candidates.sort(key=lambda i:(sum(map(abs,F[i])),sum(F[i]!=0),i))
    best_cover=np.sum(G[badrows],axis=0,dtype=np.int64);result=dict(format='cryptoqubo.one-existing-affine-coordinate-two-face-lift.v1',
         status='bounded_two_face_lift_search_NOT_infeasibility',source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
         moment_report_sha256=hashlib.sha256(moments.read_bytes()).hexdigest(),source_violating_rows=len(badrows),
         candidate_extra_features=candidates,maximum_violating_rows_covered_by_one_feature=int(np.max(best_cover)),queries=[],
         public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for index in candidates:
            remaining=seconds-(time.monotonic()-started)
            if remaining<.05:break
            query=lift_face(env,q,small,G[:,index],min(2,remaining));result['queries'].append(dict(extra_feature=index,**query))
            if query.get('coefficients'):
                actual=[]
                for i in[*chosen,index]:
                    c,*row=map(int,F[i]);actual.append((1-c,tuple(-v for v in row))if p[i]else(c,tuple(row)))
                lifted=tuple(query['coefficients']);compiled,weights=extend_on_affine_forms(lifted,actual);audit=verify_integer_safe_substitution(lifted,actual,compiled,weights)
                Z=features(np.asarray(source['complete_good_zero_words'],dtype=np.uint64),n)[1].astype(np.int64);W=features(np.asarray(source['complete_conditional_wrong_words'],dtype=np.uint64),n)[1].astype(np.int64)
                bad=W@np.asarray(compiled,dtype=np.int64)
                if np.any(Z@np.asarray(compiled,dtype=np.int64))or np.any(bad<0)or bad[before['target_row']]<1:raise ValueError('native lifted partial cell lost good graph or target exclusion')
                result.update(status='globally_nonnegative_seven_coordinate_partial_cell_HIT_NOT_full_leaf',native_coefficients=list(compiled),domain_weights=list(weights),
                     scalar_identity_audit=audit,native_maxQ=max(map(abs,compiled)),covered_wrong_rows=list(map(int,np.flatnonzero(bad))),new_physical_variables=0)
                break
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print(result['status'],'base violations',len(badrows),'extra candidates',len(candidates),'queries',len(result['queries']),'maxQ',result.get('native_maxQ'),flush=True)


def control(output):
    import gurobipy as gp
    q=(0,0,1,0);good=np.asarray([[1,0],[1,1]],dtype=np.int64)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        positive=lift_face(env,q,good,np.ones(len(good),dtype=np.int64),5)
        allpoints=np.asarray([[w>>i&1 for i in range(2)]for w in range(4)],dtype=np.int64)
        negative=lift_face(env,q,allpoints,np.ones(4,dtype=np.int64),5)
    if not positive.get('coefficients')or not negative.get('farkas'):raise ValueError('two-face lift controls failed')
    atomic_json(output,dict(status='shared_quadratic_part_lift_positive_and_exact_negative_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--moments',type=Path);p.add_argument('--checkpoint',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=35);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.moments and a.checkpoint:run(a.moments,a.checkpoint,a.output,a.seconds)
    else:p.error('moment source/checkpoint or controls required')
