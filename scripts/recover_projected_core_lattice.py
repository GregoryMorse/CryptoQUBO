"""Recover compact integer coefficients in a checked zero-lattice basis.

Rational nullspace plus the verified incumbent generates an integral
SUBLATTICE, not a claimed saturated kernel. Hermite/LLL reduce its height;
every basis row annihilates the actual zero equations exactly. Babai and a
small basis-coordinate MIP propose candidates; complete integer semantic
cube audits, not the lattice heuristic, decide validity.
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
from scripts.probe_streaming_lattice_recovery import rational_kernel_with_incumbent
from scripts.recondition_leaf_integer_lattice import reduce_integer_rows,babai_qr_rows,babai_nearest_rows,primitive
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.shared_inverse_leaf import metrics


def run(source,relaxation,output,*,seconds=90):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite lattice recovery budget required')
    start=time.monotonic();deadline=start+seconds;data=json.loads(source.read_text());prior=json.loads(relaxation.read_text())
    if prior['source_cell']!=data['cell']:raise ValueError('identical source and fixed zero chart required')
    case,built=projected_case(data);checker=HalfCubeOracle(case);best=tuple(case['seed']);shift=copy_objective_shift(case)
    bad,audit=checker.scan(best,exact=True)
    if bad:raise ValueError('source integer semantic proof failed')
    _,Z=features(case['selected'],25);Z=Z.astype(np.int64);known=set(prior['valid_constraint_words'])
    report=dict(format='cryptoqubo.projected8192-integer-lattice-recovery.v1',source=source.as_posix(),
        relaxation=relaxation.as_posix(),source_cell=data['cell'],status='building_exact_zero_sublattice',
        initial_moving_score=assembled_score(best,shift),records=[],full_integer_kernel_NOT_claimed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        report.update(best_core_coefficients=best,best_moving_score=assembled_score(best,shift),seconds=time.monotonic()-start)
        atomic_json(output,report)
    save();basis=rational_kernel_with_incumbent(Z,best);basis,method=reduce_integer_rows(basis)
    if basis.rows>160 or max((abs(int(v)) for v in basis),default=0)>10**6:
        report['status']='finite_basis_size_or_height_guard';save();return report
    B=np.asarray(basis.tolist(),dtype=np.int64)
    if np.any(Z@B.T):raise ValueError('reduced basis fails exact zero annihilation')
    report.update(integer_basis=B.tolist(),basis_rows=len(B),basis_columns=B.shape[1],
        basis_max_entry=int(np.max(np.abs(B))),basis_reduction=method,
        every_basis_row_exactly_annihilates_all_source_zeros=True,status='lattice_candidates')
    save();qr=babai_qr_rows(basis);lp=np.asarray(prior['numeric_complete_cube_points'][-1]['coefficients'],dtype=float)
    def design(words):
        bits,F=features(words,25);bits=bits.astype(np.int64)
        x=(case['left_offset']+bits@np.asarray(case['left_weights']))%8192
        y=(case['right_offset']+bits@np.asarray(case['right_weights']))%8192
        return F.astype(np.int64),(x*y%8192!=1).astype(np.int64)
    F,h=design(sorted(known));rng=np.random.default_rng(819242);seen=set();attempts=0
    for scale in (1,2,3,4,6,8):
        for sample in range(5):
            if time.monotonic()+3>=deadline:break
            target=scale*lp+(0 if sample==0 else rng.normal(0,.25,len(lp)))
            candidate,_=babai_nearest_rows(basis,target,qr);candidate=primitive(candidate)
            if candidate in seen:continue
            seen.add(candidate);attempts+=1
            if assembled_score(candidate,shift)[0]>64:continue
            if np.any(Z@np.asarray(candidate)):raise ValueError('lattice rounding left exact zero kernel')
            if np.any(F@np.asarray(candidate)<h):continue
            bad,exact=checker.scan(candidate,exact=True,deadline=deadline)
            report['records'].append(dict(kind='Babai',scale=scale,sample=sample,audit=exact,coefficients=candidate))
            if bad is None:break
            if not bad and assembled_score(candidate,shift)<assembled_score(best,shift):best=candidate;audit=exact;save()
    report['Babai_candidates_exact_zero_checked']=attempts;save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for cap in (16,32,64):
            remaining=deadline-time.monotonic()
            if remaining<3 or assembled_score(best,shift)[0]<=cap:continue
            F,h=design(sorted(known))
            stop=min(deadline,time.monotonic()+remaining/len([c for c in (16,32,64) if c>=cap]))
            with gp.Model('small_integral_zero_basis_feasibility',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
                model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                z=model.addMVar(len(B),lb=-10000,ub=10000,vtype=gp.GRB.INTEGER);q=B.T.astype(float)@z
                model.addConstr(q+shift<=cap);model.addConstr(q+shift>=-cap)
                model.addConstr((F@B.T).astype(float)@z>=h.astype(float))
                _,coordinates=babai_nearest_rows(basis,2*lp,qr);z.Start=np.asarray(coordinates,dtype=float)
                for iteration in range(20):
                    remaining=stop-time.monotonic()
                    if remaining<.1:break
                    model.Params.TimeLimit=remaining;model.optimize()
                    row=dict(kind='basis_MIP',cap=cap,iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount));report['records'].append(row)
                    if not model.SolCount:save();break
                    candidate=tuple(map(int,np.rint(z.X).astype(np.int64)@B));row['coefficients']=candidate;row['audit_status']='pending';save()
                    if np.any(Z@np.asarray(candidate)) or assembled_score(candidate,shift)[0]>cap:raise ValueError('basis MIP integer residual failed')
                    bad,exact=checker.scan(candidate,exact=True,deadline=deadline);row['audit']=exact
                    if bad is None:save();break
                    if not bad:
                        if assembled_score(candidate,shift)<assembled_score(best,shift):best=candidate;audit=exact
                        save();break
                    fresh=sorted(set(bad)-known)
                    if not fresh:save();break
                    known.update(fresh);FF,hh=design(fresh);model.addConstr((FF@B.T).astype(float)@z>=hh.astype(float));save()
    leaf,physical=export_audited_core(case,best,audit);l,r=physical['left_basis'],physical['right_basis']
    mm=metrics(dict(variables=42,coefficients=physical['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r)))
    report.update(status='verified_lattice_improvement' if assembled_score(best,shift)<tuple(report['initial_moving_score']) else 'verified_source_only',
        shared_leaf=leaf,disjoint_leaf=physical,disjoint_metrics=mm,exact_core_audit=audit)
    save();print(dict(status=report['status'],basis_rows=len(B),**mm),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--relaxation',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args();run(a.source,a.relaxation,a.output,seconds=a.seconds)
