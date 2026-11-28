"""Isolated finite CP enumeration of a source-bound exact affine-root problem.

Only literal integer arrays are consumed; no imports from the main solver
environment. Every root is replayed with integer arithmetic before recording.
Solver-reported enumeration completion is not an independently replayed UNSAT
proof. A timeout is a partial useful root pool, never a completeness result.
"""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def run(source,output,*,seconds=40,maximum=8192,control=False,seed_roots=None):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=60 or not 1<=maximum<=16384:raise ValueError('bounded root enumeration required')
    if control:
        A=np.asarray([[1,0,0],[1,1,0],[1,0,1],[1,1,1]],dtype=np.int64);minor=np.asarray([0,1,2])
        inverse=np.asarray([[1,0,0],[-1,1,0],[-1,0,1]],dtype=np.int64);C=A@inverse;known=np.asarray([[0,1,0],[0,0,1]])
    else:
        with np.load(source,allow_pickle=False)as f:A=f['A'];inverse=f['inverse'];C=f['C'];known=f['known'];minor=f['minor_rows']
        if not np.array_equal(inverse@A[minor],np.eye(A.shape[1],dtype=np.int64)):raise ValueError('literal inverse minor failed replay')
    if(A.ndim!=2 or C.shape!=A.shape or len(A)>4096 or not 2<=A.shape[1]<=64
            or not all(np.issubdtype(a.dtype,np.integer)for a in(A,C,inverse))
            or np.max(np.abs(C),initial=0)>100000 or not np.array_equal(A@inverse,C)):
        raise ValueError('bounded exact integer affine-root arrays required')
    if np.any(C@np.asarray(known,dtype=np.int64).T<0)or np.any(C@np.asarray(known,dtype=np.int64).T>1):raise ValueError('known root was excluded')
    model=cp_model.CpModel();b=[model.new_bool_var(f'b{i}')for i in range(A.shape[1])];model.add(b[0]==0)
    for row in C:
        expression=sum(int(row[i])*b[int(i)]for i in np.flatnonzero(row));model.add(expression>=0);model.add(expression<=1)
    solutions=[];seen=set()
    if seed_roots is not None:
        previous=json.loads(seed_roots.read_text())
        if 'root_coefficients'in previous:
            if not control and previous.get('source_problem_sha256')!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('previous pool uses different root problem')
            seeds=previous['root_coefficients']
        else:
            with np.load(source,allow_pickle=False)as f:meta=json.loads(str(f['metadata']))
            if previous['source_sha256']!=meta['source_sha256']:raise ValueError('seeded root closure uses different care')
            seeds=[[c,*row]for c,row in previous['root_forms']]
            seeds.append([0]*A.shape[1])
        for coefficients in seeds:
            if len(coefficients)!=A.shape[1]or any(type(v)is not int for v in coefficients):raise ValueError('literal aligned seed root required')
            coefficients=np.asarray(coefficients,dtype=np.int64);truth=A@coefficients
            if np.any((truth!=0)&(truth!=1)):raise ValueError('seed root is not Boolean on complete care')
            if truth[0]:coefficients=-coefficients;coefficients[0]+=1;truth=1-truth
            literal=tuple(map(int,coefficients))
            if literal in seen:continue
            values=truth[minor]
            if not np.array_equal(C@values,truth):raise ValueError('seed root does not match exact minor bijection')
            seen.add(literal);solutions.append(literal)
            model.add_bool_or([variable.Not()if value else variable for variable,value in zip(b,values)])
        if len(solutions)>=maximum:raise ValueError('enumeration cap must leave space beyond preserved seeds')
    initial_count=len(solutions)
    class Collector(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            values=np.asarray([self.value(v)for v in b],dtype=np.int64);truth=C@values;coefficients=inverse@values
            if values[0]or np.any((truth!=0)&(truth!=1))or not np.array_equal(A@coefficients,truth):raise ValueError('root candidate failed exact recognition')
            literal=tuple(map(int,coefficients))
            if literal in seen:raise ValueError('duplicate affine coefficients in bijective enumeration')
            seen.add(literal);solutions.append(literal)
            if len(solutions)>=maximum:self.stop_search()
    solver=cp_model.CpSolver();solver.parameters.enumerate_all_solutions=True;solver.parameters.num_search_workers=1
    solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.random_seed=0
    status=solver.solve(model,Collector());complete=status in(cp_model.OPTIMAL,cp_model.INFEASIBLE)and len(solutions)<maximum
    if control and (not complete or set(solutions)!={(0,0,0),(0,1,0),(0,0,1)}):raise ValueError('full binary-cube root control failed')
    result=dict(format='cryptoqubo.CP-SAT-unimodular-affine-root-enumeration.v1',status='solver_reported_complete_root_enumeration_NOT_independent_UNSAT_proof'if complete else'partial_exact_root_pool_NOT_complete',
        source_problem_sha256=None if control else hashlib.sha256(source.read_bytes()).hexdigest(),solver_status=solver.status_name(status),
        ortools_version=ortools.__version__,control=control,roots_count=len(solutions),root_coefficients=solutions,initial_roots=initial_count,new_roots=len(solutions)-initial_count,
        seed_roots_sha256=None if seed_roots is None else hashlib.sha256(seed_roots.read_bytes()).hexdigest(),
        all_roots_individually_integer_replayed=True,maximum=maximum,seconds=time.monotonic()-started,
        independent_completeness_certificate=False,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:result[k]for k in('status','roots_count','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);p.add_argument('--maximum',type=int,default=8192);p.add_argument('--control',action='store_true');p.add_argument('--seed-roots',type=Path)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,maximum=a.maximum,control=a.control,seed_roots=a.seed_roots)
