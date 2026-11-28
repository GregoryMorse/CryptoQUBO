"""All-phase,all-retained joint two-output adjacent-root count primitive.

S is ANY integer-affine count in0..7on the complete actual care. Its outputs
u=bit1(S),v=bit2(S)are both charged and jointly encode the carry parity.
No assumption that either output alone is quadratic in the parent inputs.
"""
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def run(source,output,*,seconds=45,workers=1,fixed_control=False):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=150 or not 1<=workers<=2:raise ValueError('bounded coupled retained-count solve required')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    A=a['A'];M=a['inverse_numerator'];D=int(a['denominator']);C=a['C_numerator'];d=len(M);retained=meta['retained_teacher_indices']
    if int(meta['removed_mask']).bit_count()<3:raise ValueError('two outputs must replace3+old states')
    model=cp_model.CpModel();bits=[[model.new_bool_var(f'b{j}_{k}')for k in range(3)]for j in range(d)];b=[sum((1<<k)*bits[j][k]for k in range(3))for j in range(d)]
    model.add(bits[0][2]==0) # S->7-S complements both outputs,hence preserves XOR.
    low=[-(7*sum(-int(v)for v in row if v<0)//D)for row in M];high=[7*sum(int(v)for v in row if v>0)//D for row in M]
    coeff=[model.new_int_var(low[j],high[j],f'c{j}')for j in range(d)]
    for j,row in enumerate(M):model.add(sum(int(row[k])*b[k]for k in np.flatnonzero(row))==D*coeff[j])
    phase=[model.new_bool_var(f'phase{j}')for j in range(A.shape[1])]
    old=a['old'];target=a['carry'].copy()
    if retained:target^=np.bitwise_xor.reduce(old[:,retained],axis=1)
    for i,row in enumerate(C):
        lo=model.new_bool_var(f'r{i}');u=model.new_bool_var(f'u{i}');v=model.new_bool_var(f'v{i}')
        model.add(sum(int(row[k])*b[k]for k in np.flatnonzero(row))==D*(lo+2*u+4*v))
        terms=[u,v,*(phase[j]for j in np.flatnonzero(A[i]))]
        model.add_bool_xor(terms if int(target[i])else[*terms,True])
    if fixed_control:
        if not meta['control']or A.shape[1]!=4:raise ValueError('forced full-range control only')
        full=np.zeros(a['Bfull'].shape[1],dtype=np.int64);full[:4]=[0,4,2,1];values=(a['Bfull']@full)[a['count_minor']]
        for j,value in enumerate(values):
            for k in range(3):model.add(bits[j][k]==(int(value)>>k&1))
        for v in phase:model.add(v==0)
    error=model.validate()
    if error:raise ValueError(error)
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=workers
    solver.parameters.cp_model_presolve=True;solver.parameters.linearization_level=0;solver.parameters.random_seed=1052
    status=solver.solve(model);result=dict(format='cryptoqubo.joint-all-phase-retained-counter-CP.v1',status='joint_retained_counter_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,solver_status=solver.status_name(status),ortools_version=ortools.__version__,
        new_count_cells=1,new_output_states=2,all_physical_affine_phases_allowed=True,fixed_control=fixed_control,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.FEASIBLE,cp_model.OPTIMAL):
        form=np.zeros(a['Bfull'].shape[1],dtype=np.int64);form[a['active_columns']]=[solver.value(v)for v in coeff];S=a['Bfull']@form
        if np.any((S<0)|(S>7)):raise ValueError('coupled count leaves exact full care0..7')
        u=(S//2)%2;v=S//4;parity=u^v
        if retained:parity^=np.bitwise_xor.reduce(old[:,retained],axis=1)
        residual=parity^a['carry'];phi=a['parent_inverse']@residual[a['parent_minor']]%2
        if not np.array_equal(A@phi%2,residual):raise ValueError('coupled count loses exact full carry')
        if fixed_control and set(map(int,S))!=set(range(8)):raise ValueError('fixed counter control did not exercise every count0..7')
        result.update(status='exact_joint_retained_counter_REQUIRES_native_composition',new_joint_count=list(map(int,form)),physical_affine_phase=list(map(int,phi)),
            outputs=len(retained)+2,all_actual_care_ranges_and_carry_parity_verified=True,both_new_states_counted=True)
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_retained_counter_UNSAT_NOT_independently_certified'
    result.update(seconds=time.monotonic()-started,solver_statistics=solver.response_stats());output.parent.mkdir(parents=True,exist_ok=True);tmp=output.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(output)
    if fixed_control and result['status']!='exact_joint_retained_counter_REQUIRES_native_composition':raise ValueError('fixed full-range counter control failed')
    print({k:result.get(k)for k in('status','outputs','solver_status','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--workers',type=int,default=1);p.add_argument('--fixed-control',action='store_true')
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,workers=a.workers,fixed_control=a.fixed_control)
