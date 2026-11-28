"""Use an LP conflict to localize complete-fiber ANY disjunctions.

Do not confuse numerical dual rankings with exact UNSAT certificates. Only
whole-cube integer positives with complete inverse coverage are publishable.
All unchanged fibers retain their teacher zero; only selected groups receive
one-of-their-complete-arithmetic-fiber clauses. No emitted auxiliary bits.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_offset_fiber_any_inverse import arithmetic_fibers,selected_zeros,any_integer_point
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import score,atomic_json
from scripts.resume_offset_routed_integer import bounded_integer_point
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def bounded_localization_lp(gp,F,bounds,zeroF,env):
    F=np.asarray(F);bounds=np.asarray(bounds);zeroF=np.asarray(zeroF)
    if (F.ndim!=2 or zeroF.ndim!=2 or bounds.ndim!=1 or not 1<=F.shape[1]<=326 or
        F.shape[1]!=zeroF.shape[1] or not 1<=len(zeroF)<=1024 or len(F)>20000 or len(F)!=len(bounds) or
        np.any((F!=0)&(F!=1)) or np.any((zeroF!=0)&(zeroF!=1)) or np.any((bounds!=0)&(bounds!=1))):
        raise ValueError('finite exact binary constraint matrices required')
    model=gp.Model('dual_localized_fiber_conflict',env=env)
    model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.TimeLimit=2
    model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
    model.Params.FeasibilityTol=1e-9
    q=model.addMVar(F.shape[1],lb=-2,ub=2)
    model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
    equalities=model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeroF))).tolist()
    model.setObjective(0)
    return model,q,equalities


def numerical_dual_order(model,equalities):
    # FarkasDual is only a heuristic here; no rational reconstruction or
    # exact contradiction verification is performed by this function.
    try:
        weights=[float(c.FarkasDual) for c in equalities]
        if not np.all(np.isfinite(weights)):raise ValueError('nonfinite dual')
    except Exception as error:
        weights=[0.]*len(equalities)
        reason=type(error).__name__
    else:reason=None
    order=sorted(range(len(equalities)),key=lambda i:(-abs(weights[i]),i))
    return order,dict(numeric_status=int(model.Status),zero_row_duals=weights,
        ranking_fallback=reason,exact_UNSAT_proved=False)


def active_row_mask(F,bounds,hint):
    """Choose a small tight-row seed; this NEVER prunes other constraints."""
    F=np.asarray(F);bounds=np.asarray(bounds);hint=np.asarray(hint,dtype=float)
    if F.ndim!=2 or hint.shape!=(F.shape[1],) or bounds.shape!=(len(F),) or not np.all(np.isfinite(hint)):
        raise ValueError('finite same-width numerical hint required')
    slack=F@hint-bounds
    order=np.argsort(slack,kind='stable')
    count=min(len(F),max(128,min(2048,int(np.count_nonzero(slack<=1e-6)))))
    mask=np.zeros(len(F),dtype=bool);mask[order[:count]]=True
    return mask


def optimize_active_rows(gp,model,q,F,bounds,active,deadline):
    """Add violated omitted rows; numeric infeasibility is NOT exact UNSAT."""
    record=dict(passes=0,added_rows=0,all_saved_master_rows_satisfied=False)
    for _ in range(4):
        remaining=deadline-time.monotonic()
        if remaining<=0:break
        model.Params.TimeLimit=min(3.,remaining);model.optimize();record['passes']+=1
        if not model.SolCount:break
        deficit=bounds-F@q.X
        indices=np.flatnonzero((deficit>1e-7)&~active)
        if not len(indices):
            record['all_saved_master_rows_satisfied']=bool(np.max(deficit,initial=0)<=1e-7)
            break
        indices=indices[np.argsort(-deficit[indices],kind='stable')[:256]]
        model.addMConstr(F[indices].astype(float),q,gp.GRB.GREATER_EQUAL,bounds[indices].astype(float))
        active[indices]=True;record['added_rows']+=len(indices)
    record.update(numeric_status=int(model.Status),numeric_solutions=int(model.SolCount),active_rows=int(active.sum()))
    return record


def run(checkpoint,output,seconds=150):
    import gurobipy as gp
    if not 1<=seconds<=180:raise ValueError('finite localized-search deadline required')
    start=time.monotonic();deadline=start+seconds;data=json.loads(checkpoint.read_text())
    if data.get('format')!='cryptoqubo.offset-routed-relaxation.v1' or data.get('integer_certificate'):
        raise ValueError('explicit numeric continuation,not a fake integer certificate,required')
    source=data['seed_source'];source['verification']=verify_shared_leaf(source)
    case=offset_geometry(data['modulus'],source)
    if tuple(case['seed'])!=tuple(data['seed_core_coefficients']) or case['width']!=data['core_variables']:
        raise ValueError('immutable source geometry changed')
    groups=arithmetic_fibers(case);teacher_set=set(case['selected'])
    teachers=tuple(next(w for w in group if w in teacher_set) for group in groups)
    if len(set(teachers))!=len(case['selected']):raise AssertionError('one original teacher per complete group required')
    pool=tuple(w for group in groups for w in group);master=set(map(int,data['master_words']))|set(pool)
    if len(master)>20000 or any(w<0 or w>=1<<case['width'] for w in master):raise ValueError('finite exact cut-word guard')
    _,zeroF,_=rows(case,teachers);oracle=HalfCubeOracle(case)
    bad,audit=oracle.scan(case['seed'],exact=True)
    if bad:raise AssertionError('feasibility-first exact seed failed')
    bestq=case['seed'];best_selected=selected_zeros(case,bestq,groups)
    best=wrap_offset(dict(case,selected=best_selected),bestq,audit);baseline=score(best['coefficients'])
    stages=[];conflict=None;reason='deadline';mip_trials=0
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        master_words=sorted(master);_,F,bounds=rows(case,master_words)
        active=active_row_mask(F,bounds,data['numeric_coefficients'])
        model,qlp,equalities=bounded_localization_lp(gp,F[active],bounds[active],zeroF,env)
        try:
            initial_lp=optimize_active_rows(gp,model,qlp,F,bounds,active,deadline)
            order,conflict=numerical_dual_order(model,equalities);conflict['active_row_separation']=initial_lp
            releases=[()] if initial_lp['all_saved_master_rows_satisfied'] else []
            releases += [(i,) for i in order[:8]]
            releases += [tuple(sorted(order[:k])) for k in (2,4,8,16)]
            seen=set();variables=qlp.tolist()
            for release in releases:
                if release in seen:continue
                seen.add(release)
                if time.monotonic()>=deadline:break
                model.remove([equalities[i] for i in release]);model.update()
                separation=optimize_active_rows(gp,model,qlp,F,bounds,active,deadline)
                stage=dict(released_groups=release,numeric_LP_status=int(model.Status),
                    numeric_LP_solutions=int(model.SolCount),selector_variables=sum(len(groups[i]) for i in release),
                    active_row_separation=separation,exact_UNSAT_proved=False)
                stages.append(stage)
                remaining=[i for i in range(len(groups)) if i not in release]
                fixed=zeroF[remaining]
                if separation['all_saved_master_rows_satisfied'] and mip_trials<4:
                    hint=qlp.X.copy();mip_trials+=1
                    words=tuple(w for i in release for w in groups[i]);_,poolF,_=rows(case,words)
                    indices=[];cursor=0
                    for i in release:
                        indices.append(tuple(range(cursor,cursor+len(groups[i]))));cursor+=len(groups[i])
                    for iteration in range(2):
                        if time.monotonic()>=deadline:break
                        budget=min(20.,max(.01,deadline-time.monotonic()))
                        if release:
                            point,integer=any_integer_point(F,bounds,poolF,indices,hint,budget,fixed_zeroF=fixed)
                        else:
                            point,integer=bounded_integer_point(F,bounds,fixed,hint,'gurobi-nearest',budget)
                        stage.setdefault('integer_stages',[]).append(integer)
                        if point is None:break
                        iq=np.asarray(point,dtype=np.int64)
                        if np.any(F.astype(np.int64)@iq<bounds) or np.any(fixed.astype(np.int64)@iq):
                            raise AssertionError('localized integer master replay failed')
                        chosen=selected_zeros(case,point,groups)
                        bad,audit=oracle.scan(point,exact=True,deadline=deadline)
                        if bad is None:reason='oracle_deadline';break
                        if not bad:
                            candidate=wrap_offset(dict(case,selected=chosen),point,audit)
                            if score(candidate['coefficients'])<score(best['coefficients']):
                                bestq,best,best_selected=point,candidate,chosen
                            reason='verified_Q2';break
                        novel=sorted(set(bad)-master)
                        if not novel:raise AssertionError('localized master/oracle discrepancy')
                        master.update(novel)
                        if len(master)>20000:reason='finite_master_guard';break
                        _,newF,newbounds=rows(case,novel)
                        model.addMConstr(newF.astype(float),qlp,gp.GRB.GREATER_EQUAL,newbounds.astype(float))
                        active_words={w for w,used in zip(master_words,active) if used}|set(novel)
                        master_words=sorted(master);_,F,bounds=rows(case,master_words)
                        active=np.asarray([w in active_words for w in master_words],dtype=bool)
                        hint=point
                # Restore native Constr objects,not a mixture of MConstr handles.
                for i in release:
                    equalities[i]=model.addConstr(gp.quicksum(int(zeroF[i,j])*variables[j]
                        for j in np.flatnonzero(zeroF[i]))==0)
                model.update()
                if reason in ('verified_Q2','oracle_deadline','finite_master_guard'):break
            else:reason='finite_localized_sets_exhausted_not_global_UNSAT'
        finally:model.dispose()
    report=dict(format='cryptoqubo.offset-fiber-any-inverse-leaf.v1',modulus=case['modulus'],
        status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'no_new_Q2_certificate',stop_reason=reason,
        seed_source=case['source'],seed_core_coefficients=case['seed'],best_core_coefficients=bestq,
        selected_core_zero_words=best_selected,best_certificate=best,baseline_score=baseline,best_score=score(best['coefficients']),
        core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],
        arithmetic_groups=len(groups),complete_arithmetic_pool=len(pool),representatives_per_group=sorted(set(map(len,groups))),
        original_teacher_zeros_required=False,method='ACTIVE_ROW_numeric_dual_ranked_LOCALIZED_complete_fiber_ANY',
        numeric_dual_diagnostic=conflict,stages=stages,master_rows=len(master),seconds=time.monotonic()-start,
        checkpoint_source=str(checkpoint),public_catalog_mutated=False,exact_UNSAT_proved=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    atomic_json(output,report);print(dict(status=report['status'],reason=reason,best=report['best_score'],
        attempted=len(stages),integer_trials=mip_trials,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=150)
    a=p.parse_args();run(a.checkpoint,a.output,a.seconds)
