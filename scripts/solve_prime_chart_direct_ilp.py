"""LP-first prime-chart feasibility in unrestricted physical coefficients.

Unlike a finite lattice neighborhood this permits every bounded integer
coefficient vector on the selected chart. Exact whole-cube separation and
independent publication are still required. Timeouts are not infeasibility.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import (
    atomic_json,features,side_residues,thresholds,separate,score,physical_score,
    constant_bound_multiplier)


def build_model(env,Z,F,h,cap):
    import gurobipy as gp
    model=gp.Model('direct_prime_chart_physical_coefficients',env=env)
    model.Params.Threads=1;model.Params.SoftMemLimit=3
    model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
    # An anchor zero bounds the constant without confusing it with a coupler.
    heights=Z[:,:int((np.sqrt(8*(Z.shape[1]-1)+1)-1)/2)].sum(axis=1)
    anchor=int(min(heights));multiplier=anchor*(anchor+1)//2
    bounds=np.full(Z.shape[1],cap,dtype=float);bounds[-1]=multiplier*cap
    q=model.addMVar(Z.shape[1],lb=-bounds,ub=bounds)
    maximum=model.addVar(lb=0,ub=cap)
    model.addConstr(q[:-1]<=maximum);model.addConstr(q[:-1]>=-maximum)
    model.addMConstr(sparse.csr_matrix(Z),q,gp.GRB.EQUAL,np.zeros(len(Z)))
    model.addMConstr(sparse.csr_matrix(F),q,gp.GRB.GREATER_EQUAL,np.asarray(h,dtype=float))
    model.setObjective(maximum);model.update()
    return model,q,maximum,multiplier


def validate_repair_hint(data,catalog_hash,LP_hash,p,L,R,Z):
    if(data.get('catalog_sha256')!=catalog_hash or data.get('LP_sha256')!=LP_hash
       or data.get('modulus')!=p or data.get('left_basis')!=L or data.get('right_basis')!=R):
        raise ValueError('repair hint must match the exact chart provenance')
    values=data.get('best_sampled_candidate')
    if(not isinstance(values,list)or len(values)!=Z.shape[1]or any(type(v)is not int for v in values)
       or np.any(Z.astype(np.int64)@np.asarray(values,dtype=np.int64))):
        raise ValueError('repair hint must be an integer point on every selected zero')
    return np.asarray(values,dtype=np.int64)


def repair_hint_summary(hint,F,h,source_sha256):
    deficits=h-F.astype(np.int64)@hint
    return dict(source_sha256=source_sha256,known_violations=int(np.count_nonzero(deficits>0)),
        summed_positive_deficit=int(np.maximum(deficits,0).sum()),
        physical_score=physical_score(tuple(map(int,hint))),is_NOT_a_feasible_incumbent=True)


def run(relaxation,catalog,output,cap,seconds=90,seed=None,minimize=False,repair_hint=None):
    import gurobipy as gp
    if output.exists()or not 10<=seconds<=120 or not 1<=cap<=4096:
        raise ValueError('fresh bounded direct-chart experiment required')
    began=time.monotonic();deadline=began+seconds;raw=relaxation.read_bytes();d=json.loads(raw)
    p=d['modulus'];L=d['left_basis'];R=d['right_basis'];n=len(L)+len(R)
    sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    old=load_modular_cache(catalog)[p,1,False]
    if(p not in(71,73,79)or d.get('target',1)!=1 or d.get('auxiliary_bits',0)
       or list(old[2])!=L or list(old[3])!=R or n>20):
        raise ValueError('reviewed unchanged prime radix ports required')
    selected=list(d['selected_words']);left=side_residues(L,p);right=side_residues(R,p)
    if(set(map(int,left))!=set(range(p))or set(map(int,right))!=set(range(p))
       or set(zip(map(int,left[np.asarray(selected)&((1<<len(L))-1)]),
                  map(int,right[np.asarray(selected)>>len(L)])))!={(a,pow(a,-1,p))for a in range(1,p)}):
        raise ValueError('complete selected inverse-pair coverage required')
    _,Z=features(selected,n);known=set(d['known_constraint_words'])|set(selected)
    W=sorted(known);_,F=features(W,n);h=thresholds(W,left,right,len(L),p,1)
    hint=None
    if seed is not None and repair_hint is not None:raise ValueError('choose verified seed OR unverified repair hint')
    if seed is not None:
        s=json.loads(seed.read_bytes())
        if(s.get('catalog_sha256')!=sha(catalog)or s.get('LP_sha256')!=sha(relaxation)
           or s.get('left_basis')!=L or s.get('right_basis')!=R):
            raise ValueError('exact source-bound seed required')
        hint=np.asarray(s['coefficients'],dtype=np.int64)
        if np.any(Z.astype(np.int64)@hint):raise ValueError('seed is off the chart')
        bad,audit=separate(hint,left,right,p,1,exact=True)
        if bad or audit['status']!='verified':raise ValueError('seed failed complete integer audit')
    if repair_hint is not None:
        hint=validate_repair_hint(json.loads(repair_hint.read_bytes()),sha(catalog),sha(relaxation),p,L,R,Z)
    report=dict(format='cryptoqubo.inequality-metric-prime-recovery.v1',
        status='direct_physical_LP_integer_feasibility_in_progress',
        candidate_origin='unrestricted-physical-coefficient-LP-then-ILP',
        modulus=p,left_basis=L,right_basis=R,left_offset=0,right_offset=0,
        variables=n,auxiliary_bits=0,catalog_sha256=sha(catalog),LP_sha256=sha(relaxation),
        physical_coefficient_cap=cap,no_integer_lattice_coordinate_box=True,
        minimize_physical_maximum=minimize,
        baseline_score=score(old[6]),trace=[],public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,global_optimality_NOT_claimed=True)
    if repair_hint is not None:
        report['unverified_repair_hint']=repair_hint_summary(hint,F,h,sha(repair_hint))
    def save():
        report.update(seconds=time.monotonic()-began,known_constraint_words=sorted(known));atomic_json(output,report)
    save()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        model,q,maximum,multiplier=build_model(env,Z,F,h,cap)
        with model:
            if multiplier!=constant_bound_multiplier(selected):raise ValueError('anchor bound mismatch')
            report['constant_bound_multiplier_from_exact_anchor']=multiplier
            model.Params.TimeLimit=max(.01,min(15,deadline-time.monotonic()-5));model.optimize()
            report['trace'].append(dict(integer=False,status=int(model.Status),solutions=int(model.SolCount),
                objective=float(model.ObjVal)if model.SolCount else None,runtime=float(model.Runtime)))
            save()
            if model.Status==gp.GRB.INFEASIBLE:
                report['status']='numeric_fixed_chart_cap_infeasible_NOT_exact_certificate';save();return
            point=np.asarray(q.X)if model.SolCount else None
            q.vtype=gp.GRB.INTEGER;maximum.VType=gp.GRB.INTEGER
            if repair_hint is not None:
                distance=model.addMVar(len(hint),lb=0)
                model.addConstr(distance>=q-hint);model.addConstr(distance>=hint-q)
                model.setObjective(distance.sum())
                report['integer_objective']='L1_distance_to_source_bound_near_feasible_hint'
            else:model.setObjective(maximum if minimize else 0)
            model.Params.MIPFocus=1;model.Params.Heuristics=.5
            if not minimize:model.Params.SolutionLimit=1
            model.update()
            if hint is not None:q.Start=np.clip(hint,q.LB,q.UB)
            elif point is not None:q.Start=np.clip(np.rint(point),q.LB,q.UB)
            if hint is not None:maximum.Start=min(cap,max(map(abs,hint[:-1])))
            if repair_hint is not None:q.VarHintVal=hint;q.VarHintPri=np.ones(len(hint),dtype=int)
            for iteration in range(16):
                if deadline-time.monotonic()<4:break
                model.Params.TimeLimit=max(.01,deadline-time.monotonic()-3);model.optimize()
                report['trace'].append(dict(integer=True,iteration=iteration,status=int(model.Status),
                    solutions=int(model.SolCount),runtime=float(model.Runtime),nodes=float(model.NodeCount),
                    objective_bound=float(model.ObjBound),
                    objective=float(model.ObjVal)if model.SolCount else None))
                save()
                if not model.SolCount:break
                values=np.asarray(q.X);candidate=tuple(map(int,np.rint(values)))
                report['raw_returned_integer_point']=candidate;save()
                if(np.max(np.abs(values-np.asarray(candidate)))>1e-6
                   or np.any(Z.astype(np.int64)@np.asarray(candidate))):
                    raise ValueError('returned integer point failed literal zero equations')
                bad,audit=separate(candidate,left,right,p,1,exact=True)
                if not bad and audit['status']=='verified':
                    report.update(status='integer_prime_metric_HIT_REQUIRES_independent_replay',
                        coefficients=candidate,integer_audit=audit,actual_score=score(candidate),
                        physical_actual_score=physical_score(candidate));save();break
                fresh=sorted(set(bad)-known)
                if not fresh:raise ValueError('global candidate failed without a fresh separating row')
                known.update(fresh);_,rows=features(fresh,n)
                rhs=thresholds(fresh,left,right,len(L),p,1)
                model.addMConstr(sparse.csr_matrix(rows),q,gp.GRB.GREATER_EQUAL,rhs.astype(float));model.update();save()
    if report['status']!='integer_prime_metric_HIT_REQUIRES_independent_replay':
        report['status']='bounded_direct_chart_search_unresolved_NOT_infeasibility'
    save();print(p,report['status'],report.get('actual_score'),report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('relaxation','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seed',type=Path);p.add_argument('--cap',type=int,required=True)
    p.add_argument('--repair-hint',type=Path)
    p.add_argument('--minimize',action='store_true')
    p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.relaxation,a.catalog,a.output,a.cap,a.seconds,a.seed,a.minimize,a.repair_hint)
