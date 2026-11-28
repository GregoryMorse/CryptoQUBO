"""Find low-height rational points before integer branch-and-bound.

At fixed actual COPY maxQ8/12/16, minimize continuous L1 to remove arbitrary
zero-lattice directions. Fully separate every LP point; accept only exact
integer rescalings after all33million semantic words and counted export.
This is a finite heuristic,not an integral-polytope or optimality theorem.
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
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.shared_inverse_leaf import metrics


def run(source,relaxation,output,*,seconds=75):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('bounded regularization required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());prior=json.loads(relaxation.read_text())
    if prior['source_cell']!=data['cell']:raise ValueError('identical source chart required')
    case,built=projected_case(data);checker=HalfCubeOracle(case);best=tuple(case['seed']);shift=copy_objective_shift(case)
    bad,audit=checker.scan(best,exact=True)
    if bad:raise ValueError('source semantic cube failed')
    _,Z=features(case['selected'],25);Z=Z.astype(np.int64);known=set(prior['valid_constraint_words']);records=[]
    report=dict(format='cryptoqubo.projected8192-L1-regularized-recovery.v1',source=source.as_posix(),
        relaxation=relaxation.as_posix(),source_cell=data['cell'],status='running',records=records,
        initial_moving_score=assembled_score(best,shift),public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        report.update(best_core_coefficients=best,best_moving_score=assembled_score(best,shift),seconds=time.monotonic()-started)
        atomic_json(output,report)
    save()
    def design(words):
        bits,F=features(words,25);bits=bits.astype(np.int64)
        x=(case['left_offset']+bits@np.asarray(case['left_weights']))%8192
        y=(case['right_offset']+bits@np.asarray(case['right_weights']))%8192
        return F,(x*y%8192!=1).astype(float)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for cap in (8,12,16):
            if time.monotonic()+3>=deadline:break
            stop=min(deadline,time.monotonic()+max(3,(deadline-time.monotonic())/len([c for c in (8,12,16) if c>=cap])))
            with gp.Model('continuous_L1_not_raw_integer_encoding',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(len(best),lb=-cap-shift,ub=cap-shift);moving=q+shift
                absolute=model.addMVar(len(best),lb=0,ub=cap)
                model.addConstr(absolute>=moving);model.addConstr(absolute>=-moving);model.setObjective(absolute.sum())
                model.addConstr(Z.astype(float)@q==0);active=set()
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);F,h=design(fresh)
                    model.addConstr(F.astype(float)@q>=h);return len(fresh)
                add(known)
                for iteration in range(30):
                    if time.monotonic()+.1>=stop:break
                    model.Params.TimeLimit=min(5,stop-time.monotonic());model.optimize()
                    row=dict(cap=cap,iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));records.append(row)
                    if not model.SolCount:save();break
                    values=q.X.copy();row.update(numeric_L1=float(model.ObjVal),numeric_coefficients=tuple(map(float,values)));save()
                    bad,check=checker.scan(values,deadline=deadline);row['numeric_audit']=check
                    if bad is None:save();break
                    if bad:
                        row['new_cuts']=add(bad);save()
                        if not row['new_cuts']:break
                        continue
                    for candidate in common_denominator_candidates(values,Z,maximum=128,denominator_limit=128):
                        if assembled_score(candidate,shift)[0]>64 or assembled_score(candidate,shift)>=assembled_score(best,shift):continue
                        row['integer_candidate']=candidate;row['integer_candidate_status']='pending';save()
                        bad,exact=checker.scan(candidate,exact=True,deadline=deadline);row['integer_audit']=exact;row['integer_candidate_status']=exact['status']
                        if bad is None:break
                        if bad:continue
                        best=tuple(candidate);audit=exact;row['verified_score']=assembled_score(best,shift);save();break
                    save();break
    leaf,physical=export_audited_core(case,best,audit);l,r=physical['left_basis'],physical['right_basis']
    mm=metrics(dict(variables=42,coefficients=physical['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r)))
    report.update(status='verified_regularized_improvement' if assembled_score(best,shift)<tuple(report['initial_moving_score']) else 'verified_source_only',
        shared_leaf=leaf,disjoint_leaf=physical,disjoint_metrics=mm,exact_core_audit=audit)
    save();print(dict(status=report['status'],**mm),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--relaxation',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=75);a=p.parse_args();run(a.source,a.relaxation,a.output,seconds=a.seconds)
