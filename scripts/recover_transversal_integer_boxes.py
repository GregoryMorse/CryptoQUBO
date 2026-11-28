"""Expanded small coefficient neighborhoods of a new semantic transversal.

The point is a verified numeric full-cube LP chart, NOT an integer formula.
Reoptimize L1, then search small integer boxes about a scaled interior point.
All zero equations are exact; every proposal is checkpointed before a streamed
integer whole-cube AND all-semantic-fiber audit. Narrow-box failures say
nothing about infeasibility of the fixed chart or arbitrary radix encodings.
"""
from pathlib import Path
import argparse
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds,separate,score,common_denominator_candidates,atomic_json
from scripts.search_modular_transversal_pivots import semantic_groups,optimize_lp_with_budget


def coefficient_box(point,scale,radius,cap):
    point=np.asarray(point,dtype=float)
    if (point.ndim!=1 or not 1<=len(point)<=211 or not np.all(np.isfinite(point))
            or not 1<=scale<=2 or type(radius) is not int or radius not in (0,1,2)
            or type(cap) is not int or not 1<=cap<=10000 or np.max(np.abs(point),initial=0)>10000):
        raise ValueError('finite small integer coefficient neighborhood required')
    lo=np.maximum(-cap,np.floor(scale*point).astype(np.int64)-radius)
    hi=np.minimum(cap,np.ceil(scale*point).astype(np.int64)+radius)
    if np.any(lo>hi):raise ValueError('scaled point has an empty capped coefficient neighborhood')
    return lo,hi


def normalized_point_source(data):
    """Use only full-cube-sound numeric points with an explicit zero chart."""
    if data['format']=='cryptoqubo.modular-transversal-pivots.v1':return dict(data)
    if data['format']=='cryptoqubo.transversal-expanded-integer-box.v1':
        # Reuse the retained real chart with the NEW integer incumbent. The
        # caller still independently checks the real point's entire cube.
        point=data['box_center_numeric_coefficients']
        return dict(data,best_numeric_chart=data['selected'],best_numeric_coefficients=point,
            best_numeric_bound=max(map(abs,point)))
    if data['format']!='cryptoqubo.regularized-fixed-modular-polish.v1':raise ValueError('recognized verified numeric zero-chart report required')
    points=[r for r in data['records'] if r.get('numeric_audit',{}).get('status')=='verified' and r.get('numeric_coefficients')]
    if not points:raise ValueError('a completed numeric full-cube point is required')
    point=min(points,key=lambda r:(max(map(abs,r['numeric_coefficients'])),sum(map(abs,r['numeric_coefficients']))))
    return dict(data,best_numeric_chart=data['selected_zero_words'],best_numeric_coefficients=point['numeric_coefficients'],
        best_numeric_bound=max(map(abs,point['numeric_coefficients'])))


def run(source,cache,output,*,scale=1.5,radius=1,seconds=60):
    import gurobipy as gp
    if not 5<=seconds<=120:raise ValueError('bounded integer-box recovery required')
    start=time.monotonic();deadline=start+seconds;data=normalized_point_source(json.loads(source.read_text()))
    m=data['modulus'];entry=load_modular_cache(cache)[m,1,False]
    lb,rb=tuple(entry[2]),tuple(entry[3]);n=len(lb)+len(rb);best=tuple(entry[6]);selected=tuple(data['best_numeric_chart'])
    if (n>20 or entry[7]
            or tuple(data['left_basis'])!=lb or tuple(data['right_basis'])!=rb or tuple(data['coefficients'])!=best):
        raise ValueError('the same frozen aux-free source and pivot chart are required')
    left=side_residues(lb,m);right=side_residues(rb,m);groups=semantic_groups(left,right,m)
    mask=(1<<len(lb))-1
    if (len(selected)!=len(groups) or {int(left[w&mask]) for w in selected}!=set(groups)
            or np.any(thresholds(selected,left,right,len(lb),m,1))):raise ValueError('incomplete or invalid alternate transversal')
    _,Z=features(selected,n);Z=Z.astype(np.int64);point=np.asarray(data['best_numeric_coefficients'],dtype=float)
    if np.max(np.abs(Z@point))>1e-6:raise ValueError('numeric point does not match its selected chart')
    bad,numeric=separate(point,left,right,m,1,deadline=deadline)
    if bad is None or bad:raise ValueError('prior numeric whole-cube point fails revalidation')
    bad,audit=separate(best,left,right,m,1,exact=True,deadline=deadline)
    if bad is None or bad or audit['status']!='verified':raise ValueError('original integer source fails its complete audit')
    known=set(data['valid_constraint_words']);records=[];pending=[]
    report=dict(format='cryptoqubo.transversal-expanded-integer-box.v1',source=source.as_posix(),modulus=m,target=1,
        numeric_point_source_format=data['format'],complement_consistent_source_chart=data.get('complement_consistent_source_chart'),
        variables=n,auxiliary_bits=0,left_basis=lb,right_basis=rb,selected=selected,
        baseline_score=score(best),scale=scale,radius=radius,status='running',records=records,
        pending_integer_candidates=pending,public_catalog_mutated=False,box_failure_is_NOT_chart_UNSAT=True)
    def save():
        report.update(coefficients=best,best_score=score(best),verification=audit,valid_constraint_words=sorted(known),seconds=time.monotonic()-start)
        atomic_json(output,report)
    def accept(candidate,row):
        nonlocal best,audit
        candidate=tuple(map(int,candidate))
        if np.any(Z@np.asarray(candidate)):raise ValueError('integer proposal leaves exact selected-zero lattice')
        row.update(coefficients=candidate,status='pending_exact_fullcube_audit');pending.append(row);save()
        bad,check=separate(candidate,left,right,m,1,exact=True,deadline=deadline)
        row.update(status=check['status'],audit=check)
        if bad is not None and not bad and check['status']=='verified' and check['covered_semantics']==len(groups):
            if score(candidate)<score(best):best=candidate;audit=check;row['verified_score']=score(best);save();return True,bad
        save();return False,bad
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('new_transversal_L1_refinement',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.7;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
            cap=min(score(best)[0]-1,max(1,math.ceil(data['best_numeric_bound']-1e-7)))
            q=model.addMVar(len(best),lb=-cap,ub=cap);model.addConstr(Z.astype(float)@q==0)
            absolute=model.addMVar(len(best),lb=0,ub=cap);model.addConstr(absolute>=q);model.addConstr(absolute>=-q);model.setObjective(absolute.sum())
            active=set();stop=min(deadline,time.monotonic()+min(8,seconds*.2))
            def add_real(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F=features(fresh,n);h=thresholds(fresh,left,right,len(lb),m,1)
                model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
            add_real(known)
            for iteration in range(20):
                if time.monotonic()+.1>=stop:break
                calls=optimize_lp_with_budget(model,stop,time_limit_status=gp.GRB.TIME_LIMIT,quantum=2)
                row=dict(stage='L1',iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount),lp_calls=calls);records.append(row)
                if not model.SolCount:break
                proposal=q.X.copy();bad,check=separate(proposal,left,right,m,1,deadline=stop)
                if bad is None:break
                if bad:
                    if not add_real(bad):break
                    continue
                point=proposal;row.update(numeric_coefficients=tuple(map(float,point)),numeric_fullcube_sound=True,maxQ=float(np.max(np.abs(point))));save();break
        report['box_center_numeric_coefficients']=tuple(map(float,point));save()
        # Rational recovery is cheap, but never accept a scaled large formula
        # merely to turn a numerical feasibility point into a catalog result.
        for candidate in common_denominator_candidates(point,Z,maximum=score(best)[0]-1,denominator_limit=64):
            if time.monotonic()+.1>=deadline:break
            good,_=accept(candidate,dict(stage='rational_recovery'))
            if good:report['status']='verified_improvement';save();return report
        cap=score(best)[0]-1;lo,hi=coefficient_box(point,scale,radius,cap)
        report.update(integer_lower_bounds=tuple(map(int,lo)),integer_upper_bounds=tuple(map(int,hi)),
            integer_variables=int(np.count_nonzero(lo!=hi)),maximum_domain_width=int(np.max(hi-lo)))
        with gp.Model('small_expanded_integer_coefficient_box',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(len(best),lb=lo,ub=hi,vtype=gp.GRB.INTEGER)
            model.addConstr(Z.astype(float)@q==0)
            hint=np.clip(np.rint(scale*point),lo,hi);q.Start=hint;q.VarHintVal=hint
            active=set()
            def add_integer(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);_,F=features(fresh,n);h=thresholds(fresh,left,right,len(lb),m,1)
                model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
            add_integer(known)
            for iteration in range(30):
                if time.monotonic()+.3>=deadline:break
                model.Params.TimeLimit=min(10,deadline-time.monotonic()-.2);model.optimize()
                row=dict(stage='expanded_integer_box',iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                if not model.SolCount:
                    if model.Status==gp.GRB.TIME_LIMIT:save();continue
                    break
                candidate=tuple(map(int,np.rint(q.X)));good,bad=accept(candidate,row)
                if good:report['status']='verified_improvement';save();return report
                if bad is None or not bad or not add_integer(bad):break
    report['status']='verified_source_only';save();print(dict(status=report['status'],scale=scale,radius=radius,best=score(best)),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--scale',type=float,default=1.5);p.add_argument('--radius',type=int,default=1)
    p.add_argument('--seconds',type=float,default=60);a=p.parse_args();run(a.source,a.cache,a.output,scale=a.scale,radius=a.radius,seconds=a.seconds)
