"""Dependency-isolated exact all-phase retained-count CP-SAT worker."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,time
import numpy as np


def run(source,output,*,seconds=60,workers=1,outputs=1):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=150 or not 1<=workers<=2 or not 1<=outputs<=3:raise ValueError('bounded exact retained-count solve required')
    with np.load(source,allow_pickle=False)as f:arrays={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    A=arrays['A'];M=arrays['inverse_numerator'];D=int(arrays['denominator']);C=arrays['C_numerator'];low=arrays['coefficient_low'];high=arrays['coefficient_high'];kept=list(map(int,arrays['retained_coefficient_axes']))
    d=len(M);n=d-1;pairs=list(combinations(range(n),2));quad=arrays['quadratic'];linear=arrays['linear'];target=arrays['target'];dim=meta['quadratic_dimension']
    if not np.array_equal(M@arrays['Bfull'][:,arrays['active_columns']][arrays['count_minor']],D*np.eye(d,dtype=np.int64)):raise ValueError('exact minor changed')
    if outputs>=int(meta['removed_mask']).bit_count():raise ValueError('joint primitive budget must strictly save states')
    model=cp_model.CpModel();coefficients=[];parities=[];highs=[];products=[]
    for out in range(outputs):
        lo=[model.new_bool_var(f'L{out}_{j}')for j in range(d)];hi=[model.new_bool_var(f'H{out}_{j}')for j in range(d)];b=[lo[j]+2*hi[j]for j in range(d)]
        coeff=[model.new_int_var(int(low[j]),int(high[j]),f'c{out}_{j}')for j in range(d)];coefficients.append(coeff)
        for j,row in enumerate(M):model.add(sum(int(row[k])*b[k]for k in np.flatnonzero(row))==D*coeff[j])
        for row in C:
            value=sum(int(row[k])*b[k]for k in np.flatnonzero(row));model.add(value>=0);model.add(value<=3*D)
        odd=[model.new_bool_var(f'a{out}_{j}')for j in range(n)];gamma={j:model.new_bool_var(f'g{out}_{j}')for j in kept};parities.append(odd);highs.append(gamma)
        wrap0=model.new_int_var(int(low[0]//2)-1,int(high[0]//2)+1,f'z{out}_0');model.add(coeff[0]==2*wrap0)
        for j in range(1,d):
            if j in gamma:
                wrap=model.new_int_var(int((low[j]-3)//4)-1,int(high[j]//4)+1,f'z{out}_{j}');model.add(coeff[j]==odd[j-1]+2*gamma[j]+4*wrap)
            else:
                wrap=model.new_int_var(int((low[j]-1)//2)-1,int(high[j]//2)+1,f'z{out}_{j}');model.add(coeff[j]==odd[j-1]+2*wrap)
        prods=[];products.append(prods)
        for at,(i,j)in enumerate(pairs):
            v=model.new_bool_var(f'p{out}_{at}');prods.append(v);model.add_bool_and([odd[i],odd[j]]).only_enforce_if(v);model.add_bool_or([odd[i].Not(),odd[j].Not(),v])
    for out in range(outputs-1):model.add(sum((1<<j)*parities[out][j]for j in range(n))<=sum((1<<j)*parities[out+1][j]for j in range(n)))
    for bit in range(dim):
        terms=[products[out][j]for out in range(outputs)for j,row in enumerate(quad)if int(row[bit//64])>>(bit%64)&1]
        terms.extend(highs[out][j]for out in range(outputs)for at,j in enumerate(kept)if int(linear[at,bit//64])>>(bit%64)&1)
        rhs=int(target[bit//64])>>(bit%64)&1;model.add_bool_xor(terms if rhs else[*terms,True])
    validation=model.validate()
    if validation:raise ValueError(validation)
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=workers
    solver.parameters.random_seed=1049;solver.parameters.linearization_level=0;solver.parameters.cp_model_presolve=True
    status=solver.solve(model);result=dict(format='cryptoqubo.joint-all-phase-retained-count-CP.v1',status='joint_retained_count_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,solver_status=solver.status_name(status),
        new_count_cells=outputs,
        ortools_version=ortools.__version__,all_physical_affine_phases_allowed=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):
        c=np.asarray([[solver.value(v)for v in coeff]for coeff in coefficients],dtype=np.int64);form=np.zeros((outputs,arrays['Bfull'].shape[1]),dtype=np.int64);form[:,arrays['active_columns']]=c;S=arrays['Bfull']@form.T
        if np.any((S<0)|(S>3)):raise ValueError('joint CP candidate range fails exact full care')
        old=arrays['old'];retained=meta['retained_teacher_indices'];parity=np.bitwise_xor.reduce(old[:,retained],axis=1)if retained else np.zeros(len(A),dtype=np.int64)
        residual=parity^np.bitwise_xor.reduce(S//2,axis=1)^arrays['carry'];phase=arrays['parent_inverse']@residual[arrays['parent_minor']]%2
        if not np.array_equal(A@phase%2,residual):raise ValueError('joint CP candidate fails exact physical-affine phase')
        result.update(status='exact_joint_retained_count_REQUIRES_native_composition',new_joint_counts=[list(map(int,row))for row in form],physical_affine_phase=list(map(int,phase)),outputs=len(retained)+outputs,
            all_actual_care_ranges_and_carry_parity_verified=True)
        if outputs==1:result['new_joint_count']=list(map(int,form[0]))
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_retained_count_UNSAT_NOT_independently_certified'
    result.update(seconds=time.monotonic()-started,solver_statistics=solver.response_stats());output.parent.mkdir(parents=True,exist_ok=True);tmp=output.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(output)
    if meta['control']and result['status']!='exact_joint_retained_count_REQUIRES_native_composition':raise ValueError('known AND count control failed')
    print({k:result.get(k)for k in('status','outputs','solver_status','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--workers',type=int,default=1);p.add_argument('--outputs',type=int,default=1);a=p.parse_args();run(a.source,a.output,seconds=a.seconds,workers=a.workers,outputs=a.outputs)
