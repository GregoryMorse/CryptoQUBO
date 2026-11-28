"""Ask whether ANY integer-root cell can exclude an actual invalid alias.

Source roots satisfy |S*a|=1,2c+sum(a)=1. Up to complement, excluding w
means s(w)*a>=3. Exact inverse-minor bounds cover all integer roots, not a
support/weight guess. An exact LP-box exclusion proves this fixed chart's
root-cell architecture cannot exclude w; it does NOT exclude general QUBOs,
other charts, or uniform multiplication constructions.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_port_root_master import load_case,exact_root_bounds,recover_box_farkas,replay_box_farkas
from scripts.decompose_verified_root_cells import root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,*,word=640,seconds=40):
    import gurobipy as gp
    started=time.monotonic();case,_=load_case(source);S,bounds,proof=exact_root_bounds(case);n=case['width'];m=case['modulus']
    if type(word) is not int or not 0<=word<1<<n:raise ValueError('bounded invalid word required')
    x=(case['left_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['left_weights'])))%m;y=(case['right_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['right_weights'])))%m
    if x*y%m==1:raise ValueError('word must be an arithmetically invalid inverse alias')
    spin=np.asarray([2*(word>>i&1)-1 for i in range(n)],dtype=np.int64);A=np.vstack((S,-spin));b=np.asarray([*([1]*len(S)),-3],dtype=np.int64)
    lower=[-v for v in bounds];upper=list(bounds)
    report=dict(format='cryptoqubo.any-root-exclude-invalid-word.v1',status='searching',case=case,word=word,decoded_pair=(x,y),
        reference_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),coefficient_bound_proof=proof,
        matrix=A.tolist(),rhs=b.tolist(),lower=lower,upper=upper,
        all_integer_root_cells_vanishing_on_source_chart_covered=True,not_general_QUBO_or_other_chart_infeasibility=True,
        public_catalog_mutated=False,uniform_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('all_integer_roots_exclude_alias',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            a=model.addMVar(n,lb=lower,ub=upper);constraints=model.addConstr(A.astype(float)@a<=b.astype(float));model.setObjective(0)
            model.Params.TimeLimit=min(5,seconds);model.optimize();report['LP_status']=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:
                cert=recover_box_farkas(A,b,lower,upper,constraints.FarkasDual)
                report.update(status='exact_ALL_integer_root_cells_fail_to_exclude_invalid_word' if cert else 'numeric_LP_infeasible_NOT_exact',exact_proof=cert)
                if cert:report['independent_scalar_replay']=replay_box_farkas(A,b,lower,upper,cert)
            elif model.SolCount:
                a.VType=gp.GRB.INTEGER;c=model.addVar(lb=-sum(bounds),ub=sum(bounds),vtype=gp.GRB.INTEGER);model.addConstr(2*c+a.sum()==1)
                absolute=model.addMVar(n,lb=0);model.addConstr(absolute>=a);model.addConstr(absolute>=-a);model.setObjective(absolute.sum())
                model.Params.MIPFocus=1;model.Params.SolutionLimit=1;model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize();report['integer_status']=int(model.Status)
                if model.SolCount:
                    row=tuple(map(int,np.rint(a.X)));offset=int(round(c.X))
                    if (2*offset+sum(row)!=1 or np.any(np.abs(S@np.asarray(row,dtype=np.int64))!=1)
                            or offset+sum(v*(word>>i&1) for i,v in enumerate(row))<2):raise ValueError('integer exclusion root failed exact replay')
                    report.update(status='exact_root_excludes_invalid_alias',root=(offset,row),coefficients=root_penalty(offset,row),support=[i for i,v in enumerate(row)if v])
                else:report['status']='integer_search_unresolved_or_infeasible_NO_external_certificate'
            else:report['status']='LP_unresolved_NOT_infeasibility'
    save();print(dict(status=report['status'],word=word,support=report.get('support'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--word',type=int,default=640);p.add_argument('--seconds',type=float,default=40);a=p.parse_args();run(a.source,a.output,word=a.word,seconds=a.seconds)
