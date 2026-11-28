"""Repair a verified leaf's LP point in a small integer neighborhood.

Unlike a fresh large-range integer minimization, integer unknowns here are
small corrections to a scaled continuous solution. Continuous feasibility
and streamed cuts are retained before switching the SAME model to integers.
Only a complete integer cube/semantic audit can produce a SAT certificate.
No local failure is a radix infeasibility or an optimality proof.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds,separate,score,atomic_json


def rounded_neighborhood(values,multiplier,radius,baseline_maximum):
    values=np.asarray(values,dtype=float)
    if (values.ndim!=1 or not np.all(np.isfinite(values)) or not .5<=multiplier<=2
        or type(radius) is not int or not 1<=radius<=16):
        raise ValueError('finite vector, scale .5..2 and radius1..16 required')
    if np.max(np.abs(values*multiplier),initial=0)>10**6:
        raise ValueError('coefficient safety bound exceeded')
    center=np.rint(values*multiplier).astype(np.int64)
    cap=min(int(baseline_maximum)-1,int(np.max(np.abs(center),initial=0))+radius)
    if cap<1 or np.any(np.abs(center)>cap+radius):
        raise ValueError('neighborhood cannot improve the incumbent coefficient maximum')
    return center,cap


def repair(source,entry,output,*,multiplier=1.15,radius=8,seconds=40,control=False,maximum_total_variables=18):
    import gurobipy as gp
    if not 1<=seconds<=90 or entry[7]:raise ValueError('bounded aux=0 experiment required')
    n,k=int(source['modulus']),int(source['target'])
    L,R=tuple(entry[2]),tuple(entry[3]);width=len(L)+len(R)
    if maximum_total_variables not in (18,20):raise ValueError('explicit18 or20 variable streaming bound required')
    if width>maximum_total_variables or list(L)!=source['left_basis'] or list(R)!=source['right_basis']:
        raise ValueError('source/cache mismatch or cube exceeds explicit streaming variable bound')
    baseline=tuple(map(int,entry[6]))
    if tuple(source['coefficients'])!=baseline:raise ValueError('stale incumbent in LP report')
    attempts=[a for a in source['attempts'] if a.get('status')=='lp_feasible']
    if not attempts:raise ValueError('an audited LP point is required')
    values=attempts[-1]['continuous_coefficients']
    if len(values)!=len(baseline):raise ValueError('LP coefficient dimension mismatch')
    if control:
        # Known-positive control, not another speculative LP repair: an
        # integer center with radius0 is already a complete valid encoding.
        values=list(baseline);baseline=tuple(2*c for c in baseline)
    left,right=side_residues(L,n),side_residues(R,n)
    if set(map(int,left))!=set(range(n)) or set(map(int,right))!=set(range(n)):
        raise ValueError('complete decoded residue interfaces required')
    _,baseline_audit=separate(baseline,left,right,n,k,exact=True)
    if baseline_audit['status']!='verified':raise ValueError('incumbent failed full integer audit')
    selected={}
    for a,b,_ in entry[5]:
        semantic=(int(left[a]),int(right[b]));word=int(a)|(int(b)<<len(L))
        if semantic not in selected or (word.bit_count(),word)<(selected[semantic].bit_count(),selected[semantic]):
            selected[semantic]=word
    _,zero_matrix=features(sorted(selected.values()),width)
    if np.any(zero_matrix.astype(np.int64) @ np.asarray(baseline,dtype=np.int64)):
        raise ValueError('stored selected zero is not a zero of incumbent')
    center,cap=rounded_neighborhood(values,multiplier,radius,score(baseline)[0])
    started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.bounded-neighborhood-integral-repair.v1',status='unresolved',
        modulus=n,target=k,left_basis=L,right_basis=R,auxiliary_bits=0,control=control,
        baseline_score=score(baseline),coefficients=baseline,coefficient_scale=multiplier,
        correction_radius=radius,target_maximum=cap,baseline_verification=baseline_audit,
        maximum_total_variables=maximum_total_variables,
        integer_objective='feasibility_at_fixed_coefficient_cap',
        attempts=[],global_infeasibility_proved=False,optimality_proved=False,public_catalog_mutated=False)
    active=set();last_integer=None
    def checkpoint():
        report['seconds']=time.monotonic()-started
        report['active_words']=sorted(active)
        report['last_integer_candidate_NOT_a_certificate']=last_integer
        atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('bounded_local_integral_repair',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Method=1
            delta=model.addMVar(len(center),lb=-radius,ub=radius)
            distance=model.addVar(lb=0,ub=radius)
            model.addConstr(delta<=distance);model.addConstr(delta>=-distance)
            model.addConstr(delta+center<=cap);model.addConstr(delta+center>=-cap)
            model.addMConstr(zero_matrix.astype(float),delta,gp.GRB.EQUAL,
                -(zero_matrix.astype(np.int64) @ center).astype(float))
            model.setObjective(distance,gp.GRB.MINIMIZE)
            def add_rows(words):
                new=sorted(set(map(int,words))-active)
                if not new:return
                active.update(new);_,matrix=features(new,width)
                rhs=thresholds(new,left,right,len(L),n,k)-matrix.astype(np.int64) @ center
                model.addMConstr(matrix.astype(float),delta,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            add_rows(np.linspace(0,(1<<width)-1,min(2048,1<<width),dtype=np.uint64))
            warm=None
            for integer in (False,True):
                phase_deadline=deadline if integer else min(deadline,started+seconds*.3)
                if integer:
                    delta.VType=gp.GRB.INTEGER;distance.VType=gp.GRB.INTEGER
                    model.Params.MIPFocus=1
                    # The cap is already strictly better than the catalog.
                    # Any feasible integer point is useful; minimizing its
                    # distance wastes time before the full-cube oracle can
                    # contribute the next counterexample.
                    model.setObjective(0)
                    model.Params.SolutionLimit=1
                    if warm is not None:delta.Start=warm;distance.Start=float(np.max(np.abs(warm)))
                attempt=dict(integer=integer,rounds=0,active_rows=len(active),status='unresolved',solver_calls=[])
                report['attempts'].append(attempt)
                while time.monotonic()<phase_deadline:
                    model.Params.TimeLimit=min(10,max(.01,phase_deadline-time.monotonic()))
                    model.optimize();attempt.update(solver_status=int(model.Status),active_rows=len(active))
                    attempt['solver_calls'].append(dict(status=int(model.Status),solutions=int(model.SolCount),
                                                        seconds=float(model.Runtime)))
                    if model.Status==gp.GRB.INFEASIBLE:
                        attempt['status']='numeric_neighborhood_infeasible_NOT_radix_UNSAT';checkpoint();return report
                    if not model.SolCount:checkpoint();continue
                    correction=np.asarray(delta.X);candidate=center+(np.rint(correction).astype(np.int64) if integer else correction)
                    if integer:last_integer=tuple(map(int,candidate))
                    if integer and np.max(np.abs(correction-np.rint(correction)))>1e-5:
                        attempt['status']='nonintegral_solver_incumbent';checkpoint();return report
                    bad,audit=separate(candidate,left,right,n,k,exact=integer,deadline=phase_deadline)
                    if bad is None:break
                    if bad:
                        add_rows(bad);attempt['rounds']+=1;checkpoint();continue
                    if integer:
                        candidate=tuple(map(int,candidate))
                        if (audit['status']!='verified' or np.any(zero_matrix.astype(np.int64) @ candidate)
                            or score(candidate)[0]>cap or score(candidate)>=score(baseline)):
                            raise AssertionError('candidate did not pass exact local/semantic/improvement checks')
                        report.update(status='positive_control_verified' if control else 'sat',improved=not control,
                            coefficients=candidate,score=score(candidate),verification=audit,
                            max_abs_coefficient=score(candidate)[0],nonzero_coefficients=score(candidate)[1],
                            coefficient_l1=score(candidate)[2])
                        attempt['status']='complete_integer_audit_passed';checkpoint();return report
                    warm=correction;attempt['status']='full_cube_continuous_feasible';checkpoint();break
                checkpoint()
    checkpoint();return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--scale',type=float,default=1.15);parser.add_argument('--radius',type=int,default=8)
    parser.add_argument('--seconds',type=float,default=40);parser.add_argument('--control',action='store_true')
    parser.add_argument('--maximum-total-variables',type=int,choices=(18,20),default=18)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    source=json.loads(args.source.read_text());entries=load_modular_cache(args.cache)
    record=repair(source,entries[(source['modulus'],source['target'],False)],args.output,
        multiplier=args.scale,radius=args.radius,seconds=args.seconds,control=args.control,
        maximum_total_variables=args.maximum_total_variables)
    print({key:record.get(key) for key in ['modulus','status','baseline_score','score','target_maximum','seconds']},flush=True)
