"""Exact coefficient floors on current published zero faces, not global optima."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.capped_quadratic_conflict import replay
from compiler.lazy_fixed_chart_lp import violations
from compiler.medium_farkas_recovery import recover as recover_medium
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import medium_cube
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def certify(point,env):
    import gurobipy as gp
    cap=metrics(point)['maxQ']-1;_,F,_,valid=medium_cube(point);bounds=(~valid).astype(np.int8)
    care=point['verification']['all_zero_words'];d=F.shape[1];started=time.monotonic();deadline=started+20
    report=dict(status='fixed_face_floor_unresolved_NOT_optimality',modulus=point['modulus'],
        source_fingerprint=inverse_leaf_fingerprint(point),coefficient_cap=cap,care_words=care,
        chart={k:point[k]for k in('modulus','target','variables','left_offset','right_offset','left_weights','right_weights')},
        exact_farkas=None,iterations=[],global_coefficient_minimality_proved=False,
        scope='THISdecoderandALLcurrentlypublishedzeros;notalternatewitnesssections,radicesorglobalminima')
    with gp.Model('current_fixed_face_strict_cap',env=env)as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        model.Params.OutputFlag=0;model.Params.SoftMemLimit=.75;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(d,lb=-gp.GRB.INFINITY);active=set(care);parts=[]
        def add(words):
            words=sorted(words);parts.append((words,model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))))
        add(care);seed={0,(1<<point['variables'])-1,*map(int,np.linspace(0,len(F)-1,384,dtype=np.int64))}-active
        add(seed);active.update(seed)
        lower=model.addMConstr(np.eye(d),q,'>',np.full(d,-cap,dtype=float))
        upper=model.addMConstr(-np.eye(d),q,'>',np.full(d,-cap,dtype=float))
        zeros=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)));model.setObjective(0)
        for _ in range(48):
            if deadline-time.monotonic()<.2:break
            model.Params.TimeLimit=min(3,deadline-time.monotonic());model.optimize()
            row=dict(status=int(model.Status),LP_rows=len(active),seconds=float(model.Runtime));report['iterations'].append(row)
            if model.SolCount:
                bad,margin=violations(F,q.X,bounds);row['full_cube_margin']=margin
                if not bad:report['status']='strict_cap_numeric_feasible_NOT_integer_certificate';break
                fresh=set(bad)-active
                if not fresh or len(active)+len(fresh)>8192:break
                add(fresh);active.update(fresh)
            elif model.Status==gp.GRB.INFEASIBLE:
                words=[w for ws,_ in parts for w in ws]
                matrix=np.vstack((F[words],np.eye(d,dtype=np.int8),-np.eye(d,dtype=np.int8)))
                rhs=np.concatenate((bounds[words],np.full(2*d,-cap,dtype=np.int64)))
                dual=np.concatenate([*[p.FarkasDual for _,p in parts],lower.FarkasDual,upper.FarkasDual])
                selected=list(range(len(care)))
                proof=recover_farkas_conflict(matrix,rhs,matrix,selected,dual,zeros.FarkasDual,
                    kernel_support_limit=128,kernel_feature_limit=160)
                if proof is None and d>=129:proof=recover_medium(matrix,rhs,selected,dual,zeros.FarkasDual)
                if proof is not None:
                    terms=[]
                    for i,w in zip(proof['gap_rows'],proof['gap_weights']):
                        if i<len(words):terms.append(dict(kind='native',word=words[i],weight=w))
                        else:
                            off=i-len(words);terms.append(dict(kind='coefficient_lower'if off<d else'coefficient_upper',axis=off%d,weight=w))
                    portable=dict(gap_terms=terms,zero_rows=[care[i]for i in proof['zero_rows']],
                        zero_weights=proof['zero_weights'],strict_integer_contradiction=proof['strict_integer_contradiction'])
                    report.update(exact_farkas=portable,independent_scalar_replay=replay(report['chart'],care,cap,portable),
                        status='integer_maxQ_proved_minimal_ON_THIS_PUBLISHED_ZERO_FACE',optimal_integer_maxQ_on_this_face=cap+1)
                break
            else:break
    report['seconds']=time.monotonic()-started
    return report


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable current face-floor certificates required')
    report=dict(status='current_fixed_face_floor_checks_running',source_catalog_sha256=EXPECTED,records=[],catalog_mutated=False)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for m in(43,49,59,61):
            row=certify(compile_shared_inverse_leaf(m),env);report['records'].append(row);atomic_json(output,report)
            print('CURRENT_FACE_FLOOR',m,row['status'],row.get('optimal_integer_maxQ_on_this_face'),flush=True)
    report['status']='current_fixed_face_floor_checks_finished';validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
