"""Try to certify that the published17-port prime59 face requires maxQ154."""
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
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import medium_cube
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
from compiler.medium_farkas_recovery import recover as recover_medium
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable fixed-face coefficient certificate required')
    point=compile_shared_inverse_leaf(59);cap=153
    if point['variables']!=17 or metrics(point)['maxQ']!=154:raise ValueError('published17/Q154 point required')
    _,F,_,valid=medium_cube(point);bounds=(~valid).astype(np.int8);care=point['verification']['all_zero_words'];d=F.shape[1]
    report=dict(status='coefficient_floor_unresolved_NOT_optimality',source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(point),coefficient_cap=cap,care_words=care,
        chart={k:point[k]for k in('modulus','target','variables','left_offset','right_offset','left_weights','right_weights')},
        iterations=[],exact_farkas=None,catalog_mutated=False,
        scope='ONLYthis17-portdecoderandthepublishedcompletezeroface;NOTallradices,ANYsectionsorglobalminimum.')
    started=time.monotonic();deadline=started+20;active=set(care);parts=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('fixed_face153_exact_conflict',env=env)as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        model.Params.SoftMemLimit=.75;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(d,lb=-gp.GRB.INFINITY)
        def add(words):
            words=list(words);parts.append((words,model.addMConstr(F[words].astype(float),q,'>',bounds[words].astype(float))))
        add(care)
        initial=sorted({0,(1<<point['variables'])-1,*map(int,np.linspace(0,len(F)-1,384,dtype=np.int64))}-active)
        add(initial);active.update(initial)
        lower=model.addMConstr(np.eye(d),q,'>',np.full(d,-cap,dtype=float))
        upper=model.addMConstr(-np.eye(d),q,'>',np.full(d,-cap,dtype=float))
        zeros=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)));model.setObjective(0)
        for _ in range(40):
            remaining=deadline-time.monotonic()
            if remaining<.2:break
            model.Params.TimeLimit=min(3,remaining);model.optimize()
            row=dict(LP_status=int(model.Status),LP_rows=len(active),seconds=float(model.Runtime));report['iterations'].append(row)
            if model.SolCount:
                bad,margin=violations(F,q.X,bounds);row['full_cube_margin']=margin
                if not bad:report['status']='numeric_cap153_feasible_NOT_integer_certificate';break
                fresh=sorted(set(bad)-active)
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
                if proof is None:proof=recover_medium(matrix,rhs,selected,dual,zeros.FarkasDual)
                if proof is not None:
                    terms=[]
                    for i,w in zip(proof['gap_rows'],proof['gap_weights']):
                        if i<len(words):terms.append(dict(kind='native',word=words[i],weight=w))
                        else:
                            offset=i-len(words);terms.append(dict(kind='coefficient_lower'if offset<d else'coefficient_upper',axis=offset%d,weight=w))
                    portable=dict(gap_terms=terms,zero_rows=[care[i]for i in proof['zero_rows']],
                        zero_weights=proof['zero_weights'],strict_integer_contradiction=proof['strict_integer_contradiction'])
                    report['independent_scalar_replay']=replay(report['chart'],care,cap,portable)
                    report.update(exact_farkas=portable,status='maxQ154_proved_minimal_ON_THIS_FIXED_FACE',
                        optimal_integer_maxQ_on_this_face=154,global_coefficient_minimality_proved=False)
                break
            else:break
    report['seconds']=time.monotonic()-started;validate_current_catalog();atomic_json(output,report)
    print('PRIME59_FIXED_FACE_CAP',report['status'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
