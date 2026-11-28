"""Isolated integer4-adic root lift of a verified quadratic zero-fiber mask.

Choose minor values b=L+4H in{0,1,4,5},enforce the SAME set on all care,
and match the requested odd coefficient mask. The counted output is S//4;
(S-4y)*(S-4y-1)/2 is globally nonnegative. A valid cell is not a full carry
program,and can still be functionally equivalent to an old majority cell.
"""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def validate_lift(A,C,inverse,values,mask):
    if not np.issubdtype(np.asarray(values).dtype,np.integer):raise ValueError('literal integer lift values required')
    values=np.asarray(values,dtype=np.int64);S=C@values;coeff=inverse@values
    if np.any(~np.isin(S,[0,1,4,5]))or not np.array_equal(A@coeff,S):raise ValueError('higher-bit lift failed full actual integer range')
    actual=sum((int(v)&1)<<i for i,v in enumerate(coeff[1:]))
    if actual!=mask:raise ValueError('higher-bit lift changes zero-refinement mask')
    return tuple(map(int,coeff)),S//4


def run(problem,witness,output,*,seconds=35,workers=1,fixed_form=None):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=60 or not 1<=workers<=2:raise ValueError('bounded higher-root lift required')
    saved=json.loads(witness.read_text())
    if saved['status']!='new_exact_zero_refinement_mask_NOT_real_affine_Boolean_root':raise ValueError('exact outsider zero-refinement witness required')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];inverse=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    if meta['source_sha256']!=saved['source_sha256']or not np.array_equal(inverse@A[minor],np.eye(A.shape[1],dtype=np.int64)):raise ValueError('source-bound unimodular lift required')
    mask=saved['input_parity_mask'];d=A.shape[1]
    model=cp_model.CpModel();lo=[model.new_bool_var(f'L{j}')for j in range(d)];hi=[model.new_bool_var(f'H{j}')for j in range(d)];model.add(hi[0]==0)
    domain=cp_model.Domain.from_values([0,1,4,5])
    for i,row in enumerate(C):
        value=model.new_int_var_from_domain(domain,f'S{i}')
        model.add(value==sum(int(row[j])*(lo[int(j)]+4*hi[int(j)])for j in np.flatnonzero(row)))
    for i,row in enumerate(inverse[1:]):
        terms=[lo[j]for j,v in enumerate(row)if int(v)&1]
        model.add_bool_xor(terms if mask>>i&1 else[*terms,True])
    if fixed_form is not None:
        given=json.loads(fixed_form.read_text());coeff=given['integer_affine_form']
        if any(type(v)is not int for v in coeff):raise ValueError('literal control form required')
        coeff=np.asarray(coeff,dtype=np.int64);S=A@coeff
        if S[0]>=4:coeff=-coeff;coeff[0]+=5;S=5-S
        values=S[minor]
        validate_lift(A,C,inverse,values,mask)
        for j,v in enumerate(values):model.add(lo[j]==int(v)&1);model.add(hi[j]==int(v)>>2)
    validation=model.validate()
    if validation:raise ValueError('invalid higher-lift model:'+validation)
    solver=cp_model.CpSolver();solver.parameters.num_search_workers=workers;solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started))
    solver.parameters.cp_model_presolve=True;solver.parameters.random_seed=991
    status=solver.solve(model);result=dict(format='cryptoqubo.integer-high-bit-affine-root-lift.v1',status='higher_root_lift_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),zero_witness_sha256=hashlib.sha256(witness.read_bytes()).hexdigest(),
        solver_status=solver.status_name(status),input_parity_mask=mask,output_coefficient=-4,control=fixed_form is not None,
        ortools_version=ortools.__version__,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):
        values=np.asarray([solver.value(a)+4*solver.value(b)for a,b in zip(lo,hi)],dtype=np.int64);coeff,y=validate_lift(A,C,inverse,values,mask)
        fit=inverse@y[minor]
        result.update(status='higher_carry_cell_verified_on_parent_REQUIRES_carry_program',integer_affine_form=coeff,
            actual_output_values=y.tolist(),output_is_real_affine_Boolean_root=bool(np.array_equal(A@fit,y)),
            all_complete_care_values_in_0_1_4_5=True,global_nonnegativity_identity='integer t=S-4y;penalty=t*(t-1)/2',
            function_or_technology_novelty_NOT_claimed=True)
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_no_integer4lift_for_THIS_mask_NOT_global'
    if fixed_form is not None and result['status']!='higher_carry_cell_verified_on_parent_REQUIRES_carry_program':raise ValueError('known explicit higher-lift control failed')
    result['seconds']=time.monotonic()-started;output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:result.get(k)for k in('status','input_parity_mask','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('problem','witness','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--fixed-form',type=Path);p.add_argument('--seconds',type=float,default=35);p.add_argument('--workers',type=int,default=1)
    a=p.parse_args();run(a.problem,a.witness,a.output,seconds=a.seconds,workers=a.workers,fixed_form=a.fixed_form)
