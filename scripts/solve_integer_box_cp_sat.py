"""Isolated OR-Tools frontend:integer arrays only;no original-env imports.

A returned point is checked exactly against every exported row but is NOT
a catalog certificate until the original independent full-cube audit runs.
"""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def check_delta(F,Z,lower,base,delta,radius):
    raw=np.asarray(delta)
    if not np.issubdtype(raw.dtype,np.integer):raise ValueError('literal integer delta required')
    delta=raw.astype(np.int64)
    if delta.shape!=base.shape or np.any(np.abs(delta)>radius) or np.any(Z.astype(np.int64)@delta) or np.any(F.astype(np.int64)@delta<lower):
        raise ValueError('CP-SAT point failed exact exported integer constraints')
    return tuple(map(int,base+delta))


def run(source,output,*,seconds=35,workers=2,control=False):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=workers<=4 or not 1<=seconds<=60:raise ValueError('bounded CP-SAT worker/time settings required')
    if control:
        F=np.asarray([[0,0,0,1],[1,0,0,1],[0,1,0,1],[1,1,1,1]],dtype=np.int8);Z=F[[3]]
        base=np.asarray([0,0,-1,1],dtype=np.int64);lower=np.asarray([1,1,1,0],dtype=np.int64)-F@base;radius=1;hint=np.zeros(4,dtype=np.int64)
    else:
        with np.load(source,allow_pickle=False) as f:F=f['F'];Z=f['Z'];base=f['base'];lower=f['lower'];radius=int(f['radius']);hint=f['hint']
    if (not 1<=radius<=8 or not np.issubdtype(base.dtype,np.integer) or not np.issubdtype(lower.dtype,np.integer)
            or np.max(np.abs(base),initial=0)>=1<<40 or np.max(np.abs(lower),initial=0)>=1<<45
            or F.ndim!=2 or Z.ndim!=2 or F.shape[1]!=len(base) or Z.shape[1]!=len(base)
            or len(F)>100000 or np.any((F!=0)&(F!=1)) or np.any((Z!=0)&(Z!=1))):raise ValueError('bounded exact binary-row repair box required')
    model=cp_model.CpModel();delta=[model.new_int_var(-radius,radius,f'd{j}') for j in range(len(base))]
    for row in Z:model.add(sum(delta[int(j)] for j in np.flatnonzero(row))==0)
    for row,rhs in zip(F,lower):model.add(sum(delta[int(j)] for j in np.flatnonzero(row))>=int(rhs))
    for variable,value in zip(delta,hint):model.add_hint(variable,int(value))
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=workers
    solver.parameters.random_seed=0;solver.parameters.log_search_progress=False
    status=solver.solve(model);result=dict(format='cryptoqubo.CP-SAT-interval-box.v1',status='CP_box_unresolved_NOT_global_infeasibility',
        solver_status=solver.status_name(status),ortools_version=ortools.__version__,radius=radius,coefficients_count=len(base),rows=len(F),
        source_box_sha256=None if control else hashlib.sha256(source.read_bytes()).hexdigest(),control=control,workers=workers,
        independent_full_cube_audit_required=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):
        values=[solver.value(v) for v in delta];q=check_delta(F,Z,lower,base,values,radius)
        if control and(np.any(F@np.asarray(q)<np.asarray([1,1,1,0])) or F[3]@np.asarray(q)!=0):raise ValueError('known native control failed')
        result.update(status='integer_box_point_REQUIRES_independent_full_cube_audit',integer_delta=values,coefficients=q)
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_finite_integer_box_INFEASIBLE_NOT_global'
    result['seconds']=time.monotonic()-started;output.parent.mkdir(parents=True,exist_ok=True);tmp=output.with_suffix('.json.tmp');tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(output)
    print({k:result[k] for k in ('status','solver_status','radius','rows','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=35);p.add_argument('--workers',type=int,default=2);p.add_argument('--control',action='store_true');a=p.parse_args()
    if not a.control and a.source is None:p.error('source box required')
    run(a.source,a.output,seconds=a.seconds,workers=a.workers,control=a.control)
