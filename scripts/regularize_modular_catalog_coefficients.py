"""LP-first L1 regularization and binary rounding of fixed modular leaves.

Variables/radices stay fixed. Pick one already-zero representative per semantic
fiber, allowing other redundant representatives to change. Full streamed cube
inequalities gate every continuous point; exact integer cube AND all-fiber
coverage checks gate every improvement. No coefficient-optimality claim and
no promotion from numeric flags or timeout. Source is an explicit snapshot.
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


def chosen_semantic_zeros(entry,left,right):
    chosen={};lw=len(entry[2])
    for a,b,z in entry[5]:
        if z:raise ValueError('fixed product has an output word')
        semantic=(int(left[a]),int(right[b]));word=int(a)|(int(b)<<lw)
        if semantic not in chosen or (word.bit_count(),word)<(chosen[semantic].bit_count(),chosen[semantic]):chosen[semantic]=word
    return tuple(sorted(chosen.values()))


def run(cache,modulus,output,*,seconds=60,complement_chart=None):
    import gurobipy as gp
    if not 2<=modulus<=127 or not 1<=seconds<=120:raise ValueError('bounded compact coefficient probe required')
    entry=load_modular_cache(cache)[modulus,1,False];lb,rb=tuple(entry[2]),tuple(entry[3]);width=len(lb)+len(rb)
    if entry[7] or width>20:raise ValueError('fixed aux-free <=20variable leaf required')
    started=time.monotonic();deadline=started+seconds;left=side_residues(lb,modulus);right=side_residues(rb,modulus)
    if set(map(int,left))!=set(range(modulus)) or set(map(int,right))!=set(range(modulus)):raise ValueError('incomplete residue interface')
    best=tuple(entry[6]);bad,audit=separate(best,left,right,modulus,1,exact=True)
    if bad or audit['status']!='verified':raise ValueError('source integer full-cube proof failed')
    if complement_chart is None:selected=chosen_semantic_zeros(entry,left,right)
    else:
        from scripts.complement_consistent_transversals import source_complement_charts
        charts=source_complement_charts(entry,modulus)
        if type(complement_chart) is not int or not 0<=complement_chart<len(charts):raise ValueError('existing complete complement-chart index required')
        selected=charts[complement_chart]
    _,Z=features(selected,width);Z=Z.astype(np.int64)
    if len(selected)!=audit['covered_semantics']:raise ValueError('cached zero representatives omit a verified semantic fiber')
    if np.any(Z@np.asarray(best)):raise ValueError('selected source zero not actually zero')
    labels={(int(left[w&((1<<len(lb))-1)]),int(right[w>>len(lb)])) for w in selected}
    if len(labels)!=len(selected):raise ValueError('selected chart repeats a semantic fiber')
    known={w^(1<<i) for w in selected for i in range(width)}-set(selected)
    known.update(map(int,np.linspace(0,(1<<width)-1,min(512,1<<width),dtype=np.uint64)))
    records=[];report=dict(format='cryptoqubo.regularized-fixed-modular-polish.v1',modulus=modulus,target=1,
        source_snapshot=cache.as_posix(),left_basis=lb,right_basis=rb,variables=width,auxiliary_bits=0,
        baseline_score=score(best),selected_zero_words=selected,all_source_zero_representatives_NOT_required=True,
        status='running',records=records,public_catalog_mutated=False,global_coefficient_optimality_proved=False)
    report['complement_consistent_source_chart']=complement_chart
    def save():
        report.update(coefficients=best,best_score=score(best),verification=audit,valid_constraint_words=sorted(known),seconds=time.monotonic()-started)
        atomic_json(output,report)
    def integer_candidate(candidate,row):
        nonlocal best,audit
        candidate=tuple(map(int,candidate))
        if score(candidate)>=score(best) or np.any(Z@np.asarray(candidate)):return False
        row['integer_candidate']=candidate;row['integer_candidate_status']='pending';save()
        bad,exact=separate(candidate,left,right,modulus,1,exact=True,deadline=deadline)
        row['integer_audit']=exact;row['integer_candidate_status']=exact['status']
        if bad is not None and not bad and exact['status']=='verified':best=candidate;audit=exact;row['verified_score']=score(best);save();return True
        save();return False
    save();continuous_bound=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        stages=[('LP_maxQ',None)]
        index=0
        while index<len(stages):
            stage,requested=stages[index];index+=1
            if time.monotonic()+1>=deadline:break
            stop=min(deadline,time.monotonic()+seconds*(.35 if stage=='LP_maxQ' else .2))
            cap=score(best)[0] if requested is None else min(score(best)[0],requested)
            with gp.Model('regularized_fixed_leaf_'+stage,env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.7;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(len(best),lb=-cap,ub=cap);model.addConstr(Z.astype(float)@q==0);active=set()
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);_,F=features(fresh,width)
                    h=thresholds(fresh,left,right,len(lb),modulus,1)
                    model.addConstr(F.astype(float)@q>=h.astype(float));return len(fresh)
                add(known)
                if stage=='LP_maxQ':
                    radius=model.addVar(lb=0,ub=cap);model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius)
                else:
                    absolute=model.addMVar(len(best),lb=0,ub=cap);model.addConstr(absolute>=q);model.addConstr(absolute>=-q);model.setObjective(absolute.sum())
                for iteration in range(40):
                    if time.monotonic()+.1>=stop:break
                    model.Params.TimeLimit=min(3,stop-time.monotonic());model.optimize()
                    row=dict(stage=stage,cap=cap,iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                    if not model.SolCount:save();break
                    values=q.X.copy();row.update(numeric_objective=float(model.ObjVal),numeric_coefficients=tuple(map(float,values)));save()
                    bad,check=separate(values,left,right,modulus,1,deadline=deadline);row['numeric_audit']=check
                    if bad is None:save();break
                    if bad:
                        row['new_cuts']=add(bad);save()
                        if not row['new_cuts']:break
                        continue
                    if stage=='LP_maxQ':
                        continuous_bound=float(radius.X);report['numeric_continuous_bound']=continuous_bound
                        rounded=max(1,math.ceil(continuous_bound-1e-7));dyadic=1<<(rounded-1).bit_length()
                        caps=list(dict.fromkeys((rounded,dyadic,2*dyadic)))[:3]
                        stages.extend(('LP_L1',c) for c in caps)
                    for candidate in common_denominator_candidates(values,Z,maximum=max(1,score(best)[0]),denominator_limit=128):
                        if time.monotonic()+.1>=deadline:break
                        if integer_candidate(candidate,row):break
                    save();break
        # Narrow coefficient rounding boxes from the best exact incumbent.
        for divisor in (2,4,8):
            if time.monotonic()+1>=deadline:break
            source_q=np.asarray(best,dtype=np.int64);lo=np.floor_divide(source_q,divisor);hi=-np.floor_divide(-source_q,divisor);vary=np.flatnonzero(lo!=hi)
            if not len(vary):
                row=dict(stage='exact_division',divisor=divisor);records.append(row)
                integer_candidate(tuple(map(int,lo)),row);continue
            with gp.Model('binary_fixed_leaf_rounding',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.7
                model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                z=model.addMVar(len(vary),vtype=gp.GRB.BINARY);model.addConstr(Z[:,vary].astype(float)@z==(-Z@lo).astype(float));active=set()
                def add_binary(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);_,F=features(fresh,width);F=F.astype(np.int64)
                    h=thresholds(fresh,left,right,len(lb),modulus,1)
                    model.addConstr(F[:,vary].astype(float)@z>=(h-F@lo).astype(float));return len(fresh)
                add_binary(known);stop=min(deadline,time.monotonic()+max(.2,(deadline-time.monotonic())/len([d for d in (2,4,8) if d>=divisor])))
                for iteration in range(20):
                    if time.monotonic()+.1>=stop:break
                    model.Params.TimeLimit=stop-time.monotonic();model.optimize()
                    row=dict(stage='binary_round',divisor=divisor,iteration=iteration,binary_variables=len(vary),numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                    if not model.SolCount:save();break
                    candidate=lo.copy();candidate[vary]+=np.rint(z.X).astype(np.int64)
                    if np.any(Z@candidate):raise ValueError('rounding left exact zero equations')
                    if integer_candidate(tuple(map(int,candidate)),row):break
                    bad,check=separate(candidate,left,right,modulus,1,exact=True,deadline=deadline)
                    if bad is None or not bad:break
                    if not add_binary(bad):break
    report.update(status='verified_improvement' if score(best)<tuple(report['baseline_score']) else 'verified_source_only',
        semantic_fibers_covered=audit['covered_semantics'],complete_integer_cube_audit=True)
    save();print(dict(modulus=modulus,status=report['status'],before=report['baseline_score'],after=score(best),seconds=time.monotonic()-started),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--complement-chart',type=int,help='choose a complement-consistent already-zero semantic chart')
    a=p.parse_args();run(a.cache,a.modulus,a.output,seconds=a.seconds,complement_chart=a.complement_chart)
