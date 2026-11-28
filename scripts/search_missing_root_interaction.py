"""Target a measured quadratic interaction absent from the root-cell library.

Every nonconstant integer-affine Boolean root on an antipodal full-rank chart
has spin values |S*a|=1. An inverse minor bounds all integer coefficients.
To generate a negative ij coupling, some root must have a_i*a_j<0. Complement
normalization makes a_i>=1,a_j<=-1. LP first, then a bounded integer solve;
an exact LP-box certificate excludes ALL integer-root cells with that sign,
not all nonnegative quadratic relation cells. No QUBO catalog mutation.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_port_root_master import load_case,exact_root_bounds,recover_box_farkas,replay_box_farkas
from scripts.decompose_verified_root_cells import root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,*,pair=(2,6),sign=-1,seconds=40):
    import gurobipy as gp
    if not 1<=seconds<=90:raise ValueError('finite missing-root experiment required')
    started=time.monotonic();case,_=load_case(source);S,bounds,proof=exact_root_bounds(case);n=case['width'];i,j=pair
    if not 0<=i<j<n or sign not in (-1,1):raise ValueError('ordered source coordinate pair and nonzero sign required')
    lower=[-v for v in bounds];upper=list(bounds);lower[i]=1
    if sign<0:upper[j]=-1
    else:lower[j]=1
    report=dict(format='cryptoqubo.missing-negative-root-interaction.v1',status='LP_search',case=case,
        reference_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),interaction_pair=pair,
        requested_sign=sign,
        coefficient_bound_proof=proof,spin_matrix=S.tolist(),lower=lower,upper=upper,
        all_integer_root_products_of_requested_sign_covered_up_to_output_complement=True,
        does_NOT_exclude_general_quadratic_relation_cells=True,public_catalog_mutated=False,uniform_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('negative_root_interaction',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
            a=model.addMVar(n,lb=lower,ub=upper);constraint=model.addConstr(S.astype(float)@a<=1)
            model.setObjective(0);model.Params.TimeLimit=min(5,seconds);model.optimize()
            report['LP_status']=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:
                exact=recover_box_farkas(S,np.ones(len(S),dtype=np.int64),lower,upper,constraint.FarkasDual)
                report.update(status='exact_ALL_integer_roots_cannot_generate_requested_interaction_sign' if exact else 'numeric_LP_infeasible_NOT_exact',exact_proof=exact)
                if exact:report['independent_box_replay']=replay_box_farkas(S,np.ones(len(S),dtype=np.int64),lower,upper,exact)
            elif model.SolCount:
                report['LP_point']=a.X.tolist();a.VType=gp.GRB.INTEGER
                center=model.addVar(lb=-sum(bounds),ub=sum(bounds),vtype=gp.GRB.INTEGER)
                model.addConstr(2*center+a.sum()==1)
                absolute=model.addMVar(n,lb=0);model.addConstr(absolute>=a);model.addConstr(absolute>=-a)
                model.setObjective(absolute.sum());model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize();report['integer_status']=int(model.Status)
                if model.SolCount:
                    row=tuple(map(int,np.rint(a.X)));c=int(round(center.X))
                    if (row[i]<1 or sign*row[i]*row[j]<1 or 2*c+sum(row)!=1 or
                            any(not lo<=v<=hi for v,lo,hi in zip(row,lower,upper)) or
                            np.any(np.abs(S@np.asarray(row,dtype=np.int64))!=1)):
                        raise ValueError('candidate failed complete exact Boolean-root replay')
                    polynomial=root_penalty(c,row)
                    report.update(status='exact_new_integer_root_cell',root=(c,row),coefficients=polynomial,
                        support=[k for k,v in enumerate(row) if v],pair_coefficient=row[i]*row[j],
                        whole_cube_nonnegativity_by_integer_root_lemma=True)
                else:report['status']='integer_model_infeasible_NO_external_certificate' if model.Status==gp.GRB.INFEASIBLE else 'finite_integer_search_unresolved'
            else:report['status']='LP_unresolved_NOT_infeasibility'
    save();print(dict(status=report['status'],pair=pair,support=report.get('support'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pair',type=int,nargs=2,default=(2,6));p.add_argument('--seconds',type=float,default=40)
    p.add_argument('--sign',type=int,choices=(-1,1),default=-1)
    a=p.parse_args();run(a.source,a.output,pair=tuple(a.pair),sign=a.sign,seconds=a.seconds)
