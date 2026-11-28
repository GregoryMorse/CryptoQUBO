"""Enumerate further certified Boolean-root geometries, not just the first MIP hit.

The prior root master stopped after one integer solution per pivot. Block
those exact coefficient vectors and ask a bounded solution pool for OTHER
roots inside the theoretically derived finite coefficient domain. Each result
gets scalar root, decoder and witness replay. Geometry is NOT QUBO feasibility.
Gurobi pool exhaustion is NOT an independently certified completeness proof.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_port_root_master import load_case,exact_root_bounds,master_matrix
from scripts.rechart_collective_release_states import rechart_cases
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def root_point_case(case,pivot,point,matrix,offsets,lower,upper,decode,maximum_counted):
    if (any(type(v) is not int for v in point) or len(point)!=len(lower) or
            any(not lo<=v<=hi for v,lo,hi in zip(point,lower,upper)) or
            np.any(matrix@np.asarray(point,dtype=np.int64)>offsets)):
        raise ValueError('integer root-master point failed exact finite-box replay')
    row=tuple(map(int,decode@np.asarray(point,dtype=np.int64)));constant=point[-1]
    if row[pivot]!=1 or 2*constant+sum(row)!=1:raise ValueError('root centering or pivot failed')
    if any(constant+sum(a*(w>>i&1) for i,a in enumerate(row)) not in (0,1) for w in case['selected']):
        raise ValueError('non-Boolean root on required source witnesses')
    records,_=rechart_cases(case,((constant,row),),require_retirement=True)
    result=[]
    for record in records:
        record['derivations']=[d for d in record['derivations'] if d['pivots']==(pivot,)]
        if not record['derivations'] or record['target_counted_variables']>maximum_counted:continue
        for d in record['derivations']:d['forms']=((constant,row),)
        record['independent_decoder_replay']=verify_record(case,((constant,row),),record)
        result.append(record)
    if not result:raise ValueError('master point did not realize a counted state retirement')
    return (constant,row),result


def run(reference,prior,output,*,pivot,seconds=60,limit=64):
    import gurobipy as gp
    if not 1<=seconds<=120 or not 1<=limit<=128:raise ValueError('finite pool deadline and size required')
    started=time.monotonic();case,_=load_case(reference);previous=json.loads(prior.read_text())
    if case!=previous['source_case']:raise ValueError('prior roots refer to a different teacher')
    spin,bounds,proof=exact_root_bounds(case)
    A,b,lower,upper,choices,decode,cost=master_matrix(case,spin,bounds,pivot,40,minimum_retired=1)
    blocked=set()
    for record in previous['cases']:
        for d in record['derivations']:
            for c,row in d['forms']:
                if row[pivot] in (-1,1):
                    sign=row[pivot];blocked.add(tuple(sign*a for a in row))
    report=dict(format='cryptoqubo.more-than-first-retirement-roots.v1',status='searching',
        reference=reference.as_posix(),reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        source_face_sha256=json.loads(reference.read_text()).get('source_face_sha256'),source_case=case,
        exact_bound_proof=proof,pivot=pivot,blocked_prior_root_vectors=sorted(blocked),
        cases=[],root_forms=[],maximum_counted=40,physical_auxiliaries_added=0,
        QUBO_feasibility_NOT_established=True,external_completeness_certificate=False,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('further_root_geometry_pool',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            x=model.addMVar(len(lower),lb=lower,ub=upper,vtype=gp.GRB.INTEGER)
            model.addConstr(A.astype(float)@x<=b.astype(float));model.setObjective(0)
            for row in blocked:
                indices=[i for i,(axis,value) in enumerate(choices) if value==row[axis]]
                if len(indices)==case['width']:model.addConstr(x[indices].sum()<=case['width']-1)
            model.Params.PoolSearchMode=2;model.Params.PoolSolutions=limit;model.Params.MIPFocus=1
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            report.update(solver_status=int(model.Status),pool_solutions=int(model.SolCount),solver_seconds=float(model.Runtime))
            unique={}
            for solution in range(model.SolCount):
                model.Params.SolutionNumber=solution;point=tuple(map(int,np.rint(x.Xn)))
                form,records=root_point_case(case,pivot,point,A,b,lower,upper,decode,40)
                if form[1] in blocked:raise ValueError('prior root survived its no-good row')
                report['root_forms'].append(form)
                for record in records:
                    if record['id'] not in unique:unique[record['id']]=record
                    else:unique[record['id']]['derivations'].extend(record['derivations'])
            report.update(cases=list(unique.values()),status='finite_pool_geometries_replayed_NOT_QUBOs')
    save();print(dict(status=report['status'],pivot=pivot,roots=len(report['root_forms']),new_geometries=len(report['cases']),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','prior','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--pivot',type=int,required=True);p.add_argument('--seconds',type=float,default=60);p.add_argument('--limit',type=int,default=64)
    a=p.parse_args();run(a.reference,a.prior,a.output,pivot=a.pivot,seconds=a.seconds,limit=a.limit)
