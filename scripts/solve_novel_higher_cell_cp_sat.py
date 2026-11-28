"""Search only higher-carry functions outside the FULL old quadratic space."""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def run(source,output,*,seconds=40,workers=1,fix_control=False,divisor=4):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=90 or not 1<=workers<=2 or divisor not in(3,4,5):raise ValueError('bounded nonlinear-cell experiment required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows'];indices=f['dual_indices'];offsets=f['dual_offsets'];hint=f['hint_form'];meta=json.loads(str(f['metadata']))
    d=A.shape[1]
    if len(A)>4096 or d>41 or not np.array_equal(N@A[minor],np.eye(d,dtype=np.int64))or not np.array_equal(A@N,C):raise ValueError('bounded exact unimodular actual care required')
    model=cp_model.CpModel();L=[model.new_bool_var(f'L{j}')for j in range(d)];H=[model.new_bool_var(f'H{j}')for j in range(d)]
    if meta['control']and meta.get('control_divisor',4)!=divisor:raise ValueError('synthetic control uses a different divisor')
    model.add(H[0]==0);domain=cp_model.Domain.from_values([0,1,divisor,divisor+1]);Y=[]
    for i,row in enumerate(C):
        S=model.new_int_var_from_domain(domain,f'S{i}');y=model.new_bool_var(f'y{i}');Y.append(y)
        model.add(S==sum(int(row[j])*(L[int(j)]+divisor*H[int(j)])for j in np.flatnonzero(row)))
        model.add(S>=divisor).only_enforce_if(y);model.add(S<=1).only_enforce_if(y.Not())
    checks=[]
    for j in range(len(offsets)-1):
        z=model.new_bool_var(f'z{j}');terms=[Y[int(i)]for i in indices[int(offsets[j]):int(offsets[j+1])]]
        model.add_bool_xor([*terms,z.Not()]);checks.append(z)
    model.add_bool_or(checks)
    if len(hint):
        S=A@hint
        if S[0]>=divisor:hint=-hint;hint[0]+=divisor+1;S=divisor+1-S
        if np.any(~np.isin(S,[0,1,divisor,divisor+1])):raise ValueError('invalid novelty control hint')
        for j,v in enumerate(S[minor]):
            hv=int(v)>=divisor;lv=int(v)-divisor*hv
            model.add_hint(L[j],lv);model.add_hint(H[j],int(hv))
            if fix_control:model.add(L[j]==lv);model.add(H[j]==int(hv))
    elif fix_control:raise ValueError('no explicit control hint supplied')
    validation=model.validate()
    if validation:raise ValueError('invalid novelty model:'+validation)
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=workers
    solver.parameters.random_seed=994;solver.parameters.linearization_level=0;solver.parameters.cp_model_presolve=False
    status=solver.solve(model);result=dict(format='cryptoqubo.novel-higher-cell-CP-synthesis.v1',status='novel_higher_cell_search_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,solver_status=solver.status_name(status),ortools_version=ortools.__version__,
        fix_control=fix_control,divisor=divisor,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):
        values=np.asarray([solver.value(a)+divisor*solver.value(b)for a,b in zip(L,H)],dtype=np.int64);coeff=N@values;S=A@coeff;y=S//divisor
        if np.any(~np.isin(S,[0,1,divisor,divisor+1]))or not np.array_equal(C@values,S):raise ValueError('new high cell failed entire actual range')
        violations=[j for j in range(len(offsets)-1)if int(y[indices[int(offsets[j]):int(offsets[j+1])]].sum())%2]
        if not violations:raise ValueError('new high cell is not outside the old quadratic space')
        proof_row=indices[int(offsets[violations[0]]):int(offsets[violations[0]+1])]
        result.update(status='new_higher_cell_outside_old_quadratic_space_REQUIRES_independent_audit',integer_affine_form=list(map(int,coeff)),
            actual_output_values=list(map(int,y)),separating_care_rows=list(map(int,proof_row)),output_coefficient=-divisor)
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_no_novel_integer_divisor_cell_ON_THIS_CARE_NOT_general'
    if fix_control and result['status']!='new_higher_cell_outside_old_quadratic_space_REQUIRES_independent_audit':raise ValueError('explicit genuinely nonquadratic high-cell control failed')
    result.update(seconds=time.monotonic()-started,solver_statistics=solver.response_stats());output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:result.get(k)for k in('status','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);p.add_argument('--workers',type=int,default=1);p.add_argument('--fix-control',action='store_true');p.add_argument('--divisor',type=int,default=4)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,workers=a.workers,fix_control=a.fix_control,divisor=a.divisor)
