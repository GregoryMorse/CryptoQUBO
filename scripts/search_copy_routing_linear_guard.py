"""Keep a fixed routed source body; synthesize ONLY two linear offset guards.

The universal four-port COPY cell removes the sole positive3 coupler of
the current2048 source. The guard has48 coefficients rather than352 free
quadratic coefficients. This is a restricted constructive template,not a
uniform inverse compiler. All positive formulas require full integer audits.
"""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.copy_routing_qubo import copy_routing_delta
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.polish_streaming_fixed_leaf import atomic_json,score


def template(case,route_port):
    if case['modulus']!=2048 or case.get('extra_coordinates')!='first' or route_port not in ('extra','right'):
        raise ValueError('finite known2048 routing geometry required')
    old=case['unpinned_case'];n=case['width'];A,B=case['offset_one_ports'];pairs=list(combinations(range(n),2))
    axis=old['extra_source_axes'][0];x=old['active_source_axes'].index(axis)
    y=len(old['active_source_axes']) if route_port=='extra' else old['left_active']+old['right_source_axes'].index(axis)
    bad=[(ij,v) for ij,v in zip(pairs,case['seed'][n:-1]) if abs(v)>2]
    if len(bad)!=1 or bad[0][1]!=3 or x not in bad[0][0]:raise ValueError('one known positive3 source coupler required')
    t=next(i for i in bad[0][0] if i!=x)
    base=np.asarray(case['seed'],dtype=np.int64).copy();linear,delta=copy_routing_delta(x,y,t)
    for i,v in linear.items():base[i]+=v
    for ij,v in delta.items():base[n+pairs.index(ij)]+=v
    # Q+2-2AB+(A-1)U+(B-1)V. Correct-offset Q is unchanged by U,V.
    base[-1]+=1;base[n+pairs.index((A,B))]-=1
    if max(map(abs,base[n:-1]))>2:raise AssertionError('routing did not remove the bad coupler')
    T=np.zeros((len(base),2*A),dtype=np.int64)
    for i in range(A):
        for j,offset in ((i,A),(A+i,B)):
            T[i,j]-=1;T[n+pairs.index(tuple(sorted((i,offset)))),j]+=1
    _,F,b=rows(case,case['selected'])
    if np.any(F.astype(np.int64)@base) or np.any(F.astype(np.int64)@T) or np.any(b):
        raise AssertionError('template lost the complete source zero witnesses')
    return base,T,dict(x=x,y=y,t=t,offset_ports=(A,B),route_port=route_port,
        universal_COPY_relation_proved=True,additional_QUBO_variables=0)


def run(output,route_port='extra',seconds=95):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite template deadline required')
    start=time.monotonic();deadline=start+seconds;case=offset_geometry(2048,extra_coordinates='first')
    oracle=HalfCubeOracle(case);base,T,cell=template(case,route_port)
    bad,seed_audit=oracle.scan(case['seed'],exact=True)
    if bad:raise AssertionError('old exact seed invalid')
    bestq=case['seed'];best=wrap_offset(case,bestq,seed_audit)
    bad,routing_audit=oracle.scan(base,exact=True)
    if bad:raise AssertionError('universal COPY routing composition failed')
    master=set(case['selected']);master.update(w^(1<<i) for w in case['selected'] for i in range(case['width']))
    stages=[];reason='deadline';integer=False;parameters=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_COPY_body_linear_offset_guard',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            w=model.addMVar(T.shape[1],lb=-2,ub=2)
            model.addMConstr(T.astype(float),w,gp.GRB.LESS_EQUAL,(2-base).astype(float))
            model.addMConstr(T.astype(float),w,gp.GRB.GREATER_EQUAL,(-2-base).astype(float))
            def add_words(words):
                _,F,b=rows(case,words);F=F.astype(np.int64)
                model.addMConstr((F@T).astype(float),w,gp.GRB.GREATER_EQUAL,(b-F@base).astype(float))
            add_words(sorted(master));model.setObjective(0)
            while time.monotonic()<deadline:
                model.Params.TimeLimit=min(20. if integer else 3.,max(.01,deadline-time.monotonic()));model.optimize()
                stage=dict(integer=integer,numeric_status=int(model.Status),solutions=int(model.SolCount),master_rows=len(master))
                stages.append(stage)
                if not model.SolCount:reason='restricted_template_unresolved_or_numeric_negative';break
                values=np.rint(w.X).astype(np.int64) if integer else w.X.copy();point=base+T@values
                bad,audit=oracle.scan(point,exact=integer,deadline=deadline)
                if bad is None:reason='oracle_deadline';break
                if bad:
                    novel=sorted(set(bad)-master)
                    if not novel:reason='numeric_repeat';break
                    master.update(novel)
                    if len(master)>20000:reason='finite_master_guard';break
                    add_words(novel);continue
                if not integer:
                    stage['complete_real_template_feasible']=True
                    w.VType=gp.GRB.INTEGER;w.Start=np.rint(values)
                    used=model.addMVar(len(base),vtype=gp.GRB.BINARY);absolute=model.addMVar(len(base),lb=0,ub=2)
                    full=base+T.astype(float)@w
                    model.addConstr(full<=2*used);model.addConstr(full>=-2*used)
                    model.addConstr(absolute>=full);model.addConstr(absolute>=-full)
                    model.setObjective((2*len(base)+1)*used.sum()+absolute.sum(),gp.GRB.MINIMIZE)
                    model.Params.MIPFocus=1;integer=True;continue
                point=tuple(map(int,point));candidate=wrap_offset(case,point,audit)
                if score(candidate['coefficients'])<score(best['coefficients']):best,bestq=candidate,point
                parameters=tuple(map(int,values));reason='verified_Q2_linear_guard';break
    report=dict(format='cryptoqubo.offset-routed-inverse-leaf.v1',modulus=2048,
        status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'no_new_Q2_certificate',stop_reason=reason,
        extra_coordinates='first',seed_source=case['source'],seed_core_coefficients=case['seed'],best_core_coefficients=bestq,
        core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],best_certificate=best,best_score=score(best['coefficients']),
        routing_cell=cell,linear_guard_parameters=parameters,template_variables=T.shape[1],full_quadratic_coefficients=len(base),
        routed_seed_complete_integer_audit=routing_audit,stages=stages,seconds=time.monotonic()-start,
        public_catalog_mutated=False,exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);print(dict(status=report['status'],reason=reason,best=report['best_score'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--route-port',choices=('extra','right'),default='extra');p.add_argument('--seconds',type=float,default=95)
    a=p.parse_args();run(a.output,a.route_port,a.seconds)
