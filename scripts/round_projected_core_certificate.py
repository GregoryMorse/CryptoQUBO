"""Split the verified64-coefficient point by a small integer rounding box.

For q/divisor, each coefficient is restricted to its floor/ceiling. The zero
equations become a small0/1 rounding feasibility problem, not a wide integer
coefficient search. Every candidate is persisted before exact cube auditing.
Failure is only of this explicit rounding box.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_projected_six_star_core import projected_case,export_audited_core
from scripts.polish_promoted_carry_core import assembled_score,copy_objective_shift
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.shared_inverse_leaf import metrics


def run(source,known_source,output,*,divisor=2,seconds=35):
    import gurobipy as gp
    if divisor not in (2,4,8) or not 1<=seconds<=60:raise ValueError('finite dyadic rounding box required')
    start=time.monotonic();deadline=start+seconds;data=json.loads(source.read_text());known_data=json.loads(known_source.read_text())
    root=json.loads((ROOT/data['source']).read_text())
    if root['cell']!=data['source_cell'] or known_data['source_cell']!=data['source_cell']:
        raise ValueError('identical source semantics and zero chart required')
    case,_=projected_case(root);q0=tuple(data['best_core_coefficients']);checker=HalfCubeOracle(case)
    bad,audit=checker.scan(q0,exact=True)
    if bad:raise ValueError('integer source failed complete semantic cube')
    shift=copy_objective_shift(case);best=q0;known=set(known_data['valid_constraint_words']);_,Z=features(case['selected'],25);Z=Z.astype(np.int64)
    lo=np.floor_divide(np.asarray(q0,dtype=np.int64),divisor);hi=-np.floor_divide(-np.asarray(q0,dtype=np.int64),divisor)
    varying=np.flatnonzero(lo!=hi);records=[]
    report=dict(format='cryptoqubo.projected8192-rounding-box.v1',source=source.as_posix(),source_cell=data['source_cell'],
        status='running',divisor=divisor,rounding_binary_variables=len(varying),records=records,
        initial_moving_score=assembled_score(best,shift),public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        report.update(best_core_coefficients=best,best_moving_score=assembled_score(best,shift),seconds=time.monotonic()-start)
        atomic_json(output,report)
    def design(words):
        bits,F=features(words,25);bits=bits.astype(np.int64)
        x=(case['left_offset']+bits@np.asarray(case['left_weights']))%8192
        y=(case['right_offset']+bits@np.asarray(case['right_weights']))%8192
        return F.astype(np.int64),(x*y%8192!=1).astype(np.int64)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('binary_coefficient_rounding_only',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            z=model.addMVar(len(varying),vtype=gp.GRB.BINARY)
            model.addConstr(Z[:,varying].astype(float)@z==(-Z@lo).astype(float));active=set()
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return 0
                active.update(fresh);known.update(fresh);F,h=design(fresh)
                model.addConstr(F[:,varying].astype(float)@z>=(h-F@lo).astype(float));return len(fresh)
            add(known)
            for iteration in range(30):
                if time.monotonic()+2>=deadline:break
                model.Params.TimeLimit=max(.01,deadline-time.monotonic()-2);model.optimize()
                row=dict(iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                if not model.SolCount:save();break
                q=lo.copy();q[varying]+=np.rint(z.X).astype(np.int64);candidate=tuple(map(int,q))
                if np.any(Z@q):raise ValueError('binary rounding left exact zero lattice')
                row.update(coefficients=candidate,audit_status='pending');save()
                bad,exact=checker.scan(candidate,exact=True,deadline=deadline);row.update(audit=exact,audit_status=exact['status'])
                if bad is None:save();break
                if not bad:
                    best=candidate;audit=exact;save();break
                row['new_cuts']=add(bad);save()
                if not row['new_cuts']:break
    leaf,physical=export_audited_core(case,best,audit);l,r=physical['left_basis'],physical['right_basis']
    mm=metrics(dict(variables=42,coefficients=physical['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r)))
    report.update(status='verified_rounding_improvement' if assembled_score(best,shift)<tuple(report['initial_moving_score']) else 'verified_source_only',
        shared_leaf=leaf,disjoint_leaf=physical,disjoint_metrics=mm,exact_core_audit=audit)
    save();print(dict(status=report['status'],divisor=divisor,**mm),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--known-source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--divisor',type=int,default=2);p.add_argument('--seconds',type=float,default=35)
    a=p.parse_args();run(a.source,a.known_source,a.output,divisor=a.divisor,seconds=a.seconds)
