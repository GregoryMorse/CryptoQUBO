"""Residual-guided two-coordinate lifts of saved near-matching cells.

All old-old quadratic terms stay fixed. Only new linear/mixed terms are LP
variables. The complete8-cube and all source good rows are checked exactly;
integer-safe substitution adds no physical native bits.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.two_face_relation_cells import quadratic_extension_template,extend_quadratic_faces
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.probe_partial_relation_windows import solve_primitive


def lift(env,q,good,extra,seconds=2):
    import gurobipy as gp
    n=good.shape[1];k=extra.shape[1];N=n+k;known,positions=quadratic_extension_template(q,k)
    _,X=features(np.arange(1<<N,dtype=np.uint64),N);X=X.astype(np.int64);base=X@np.asarray(known,dtype=np.int64);M=X[:,positions]
    combined=np.column_stack([good,extra]);words=combined@np.asarray([1<<i for i in range(N)],dtype=np.int64)
    blocked=np.flatnonzero(np.all(extra==0,axis=1)&(base[words]>0))
    if len(blocked):return dict(status='exact_unchanged_zero_face_obstruction',row=int(blocked[0]))
    equality=np.sum(M[words],axis=0,dtype=np.int64);rhs=-int(np.sum(base[words]))
    with gp.Model('new_coordinate_mixed_coefficients_only',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=seconds;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.SoftMemLimit=.5
        z=model.addMVar(len(positions),lb=-gp.GRB.INFINITY);ge=model.addConstr(M.astype(float)@z>=-base);zero=model.addConstr(equality.astype(float)@z==rhs)
        model.setObjective(0);model.optimize();result=dict(status='mixed_coordinate_lift_unresolved_NOT_infeasibility',LP_status=int(model.Status))
        if model.Status==gp.GRB.INFEASIBLE:
            proof=compact_farkas(np.vstack([M,equality]),np.r_[-base,rhs],len(M),np.r_[np.asarray(ge.FarkasDual),float(zero.FarkasDual)])
            result.update(status='exact_fixed_base_mixed_extension_infeasible'if proof else'numerical_mixed_extension_infeasible_NOT_exact',farkas=proof)
        elif model.SolCount:
            point=np.asarray(z.X);result.update(status='numeric_mixed_extension_feasible_NEEDS_integer_recovery',numeric_additional=list(map(float,point)))
            for denominator in range(1,129):
                if np.max(abs(point*denominator))>10**6:break
                additional=np.rint(point*denominator).astype(np.int64)
                if int(equality@additional)!=denominator*rhs or np.any(M@additional<-denominator*base):continue
                integer=extend_quadratic_faces(tuple(denominator*v for v in q),k,tuple(map(int,additional)));divisor=gcd(*integer);integer=tuple(v//divisor for v in integer)
                if np.any(X[words]@np.asarray(integer,dtype=np.int64)):raise ValueError('mixed lift lost complete good graph')
                result.update(status='integer_globally_nonnegative_mixed_coordinate_cell',coefficients=list(integer),denominator=denominator);break
    return result


def covering_pairs(G,violations,excluded):
    allowed=[i for i in range(G.shape[1])if i not in excluded];universe=(1<<len(violations))-1
    masks={i:sum(int(v)<<j for j,v in enumerate(G[violations,i]))for i in allowed};maximum=max(map(int.bit_count,masks.values()),default=0)
    if maximum*2<len(violations):return [],maximum
    pairs=[]
    if maximum*2==len(violations):
        buckets={}
        for i,mask in masks.items():buckets.setdefault(mask,[]).append(i)
        for i,mask in masks.items():pairs.extend((i,j)for j in buckets.get(universe^mask,[])if j>i)
    else:
        pairs=[(i,j)for i,j in combinations(allowed,2)if masks[i]|masks[j]==universe]
    return pairs,maximum


def run(moments,checkpoint,candidate_dirs,output,seconds=60,maximum_bases=32,unrestricted=False):
    import gurobipy as gp
    started=time.monotonic();before=json.loads(moments.read_text());source=json.loads(checkpoint.read_text());digest=hashlib.sha256(moments.read_bytes()).hexdigest()
    if output.exists()or before['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('fresh bound-to-source mixed extension required')
    n=source['core_variables'];native=((np.asarray(source['complete_good_zero_words'],dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    F=np.asarray(before['feature_forms'],dtype=np.int64);p=np.asarray(before['feature_polarities'],dtype=np.int64);D=np.column_stack([np.ones(len(native),dtype=np.int64),native]);G=(D@F.T)^p
    candidates=[dict(q=before['best']['template']['coefficients'],selected=before['best']['selected_features'],score=before['best']['aggregate_good_energy'],origin=moments.as_posix())]
    for directory in candidate_dirs:
        for path in directory.glob('orbit*.json'):
            data=json.loads(path.read_text())
            if data.get('moment_report_sha256')!=digest:raise ValueError('candidate belongs to another feature dictionary')
            for iteration in data['iterations']:
                if iteration.get('selected_features'):candidates.append(dict(q=data['template_coefficients'],selected=iteration['selected_features'],score=iteration['aggregate_good_energy'],origin=path.as_posix()))
    unique={}
    for c in candidates:unique.setdefault((tuple(c['q']),tuple(c['selected'])),c)
    chosen=sorted(unique.values(),key=lambda c:(c['score'],c['origin']))[:maximum_bases];Fcost=np.sum(abs(F),axis=1);prepared=[];base_stats=[]
    for index,c in enumerate(chosen):
        q=tuple(c['q']);small=G[:,c['selected']];words=small@np.asarray([1<<i for i in range(6)],dtype=np.int64)
        cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64);E=cube@np.asarray(q,dtype=np.int64);bad=np.flatnonzero(E[words]>0)
        if np.min(E)<0 or int(E[words].sum())!=c['score']:raise ValueError('saved near-cell candidate is not the claimed integer residual')
        pairs,maxcover=covering_pairs(G,bad,set(c['selected']));pairs.sort(key=lambda ij:(int(Fcost[ij[0]]+Fcost[ij[1]]),ij))
        base_stats.append(dict(index=index,origin=c['origin'],score=c['score'],violations=len(bad),maximum_single_coverage=maxcover,all_covering_pairs=len(pairs)))
        for rank,pair in enumerate(pairs[:64]):prepared.append((rank,index,pair))
    prepared.sort();result=dict(format='cryptoqubo.residual-guided-two-existing-coordinate-lift.v1',status='bounded_mixed_cell_search_NOT_infeasibility',
          source_checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),moment_report_sha256=digest,
          source_near_cell_candidates=len(unique),bases_considered=len(chosen),base_statistics=base_stats,prepared_queries=len(prepared),queries=[],
          unrestricted_selected_window_coefficients=unrestricted,duplicate_coordinate_sets_pruned=0,
          public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    seen_axes=set();cache={}
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for _,index,pair in prepared:
            remaining=seconds-(time.monotonic()-started)
            if remaining<.05:break
            c=chosen[index];axes=[*c['selected'],*pair]
            if unrestricted:
                axes=sorted(axes);key=tuple(axes)
                if key in seen_axes:result['duplicate_coordinate_sets_pruned']+=1;continue
                seen_axes.add(key);patterns=G[:,axes]@np.asarray([1<<i for i in range(8)],dtype=np.int64);observed=tuple(map(int,np.unique(patterns)))
                if observed not in cache:cache[observed]=solve_primitive(env,8,observed,0,min(1,remaining))
                query=dict(cache[observed],observed_good_patterns=list(observed))
            else:query=lift(env,tuple(c['q']),G[:,c['selected']],G[:,pair],min(2,remaining))
            record=dict(base=index,base_coefficients=c['q'],selected_features=c['selected'],extra_features=list(pair),coordinate_axes=axes,**query);result['queries'].append(record)
            if query.get('coefficients'):
                actual=[]
                for i in axes:
                    constant,*row=map(int,F[i]);actual.append((1-constant,tuple(-v for v in row))if p[i]else(constant,tuple(row)))
                q=tuple(query['coefficients']);compiled,weights=extend_on_affine_forms(q,actual);audit=verify_integer_safe_substitution(q,actual,compiled,weights)
                Z=features(np.asarray(source['complete_good_zero_words'],dtype=np.uint64),n)[1].astype(np.int64);W=features(np.asarray(source['complete_conditional_wrong_words'],dtype=np.uint64),n)[1].astype(np.int64)
                bad=W@np.asarray(compiled,dtype=np.int64)
                if np.any(Z@np.asarray(compiled,dtype=np.int64))or np.any(bad<0)or bad[before['target_row']]<1:raise ValueError('native8-coordinate partial cell lost good graph or target exclusion')
                result.update(status='globally_nonnegative_eight_coordinate_partial_cell_HIT_NOT_full_leaf',selected_lift=record,native_coefficients=list(compiled),domain_weights=list(weights),
                     scalar_identity_audit=audit,native_maxQ=max(map(abs,compiled)),covered_wrong_rows=list(map(int,np.flatnonzero(bad))),new_physical_variables=0)
                break
    result.update(seconds=time.monotonic()-started,distinct_projected_truth_LPs=len(cache));atomic_json(output,result);print(result['status'],'bases',len(chosen),'query pool',len(prepared),'LP queries',len(result['queries']),'maxQ',result.get('native_maxQ'),flush=True)


def control(output):
    import gurobipy as gp
    base=(0,0,1,0);full=extend_quadratic_faces(base,2,(1,1,-1,-1,-1,-1,1));X=features(np.arange(16,dtype=np.uint64),4)[1].astype(np.int64);bits=features(np.arange(16,dtype=np.uint64),4)[0].astype(np.int64);good=bits[X@np.asarray(full)==0]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        positive=lift(env,base,good[:,:2],good[:,2:],5)
        four=features(np.arange(4,dtype=np.uint64),2)[0].astype(np.int64);negative=lift(env,base,four,np.ones((4,2),dtype=np.int64),5)
    if not positive.get('coefficients')or not negative.get('farkas'):raise ValueError('multi-face lift positive/negative controls failed')
    atomic_json(output,dict(status='mixed_coordinate_cell_positive_and_exact_negative_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--moments',type=Path);p.add_argument('--checkpoint',type=Path);p.add_argument('--candidates',type=Path,action='append',default=[])
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=60);p.add_argument('--maximum-bases',type=int,default=32);p.add_argument('--control',action='store_true');p.add_argument('--unrestricted',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.moments and a.checkpoint:run(a.moments,a.checkpoint,a.candidates,a.output,a.seconds,a.maximum_bases,a.unrestricted)
    else:p.error('bound feature source or controls required')
