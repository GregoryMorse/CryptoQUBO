"""Price one unrestricted affine0..3cell beyond a complete AND/Maj maximum.

No sum-of-three-Boolean-roots restriction:the34minor values are L+2H,
every actual care row must have0<=C*b<=3,and the quotient function's exact
quadratic capacity must beat the exhaustively priced root-gate maximum.
This searches a genuinely larger scalar alphabet,not a new full leaf yet.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,time
import numpy as np


def basis_of(values):
    basis={}
    for v in values:
        while v:
            p=v.bit_length()-1
            if p not in basis:basis[p]=v;break
            v^=basis[p]
    return basis


def reduce_by(value,basis):
    for p in sorted(basis,reverse=True):
        if value>>p&1:value^=basis[p]
    return value


def bit_column(values):return int.from_bytes(np.packbits(np.asarray(values,dtype=np.uint8),bitorder='little').tobytes(),'little')


def run(problem,capacity,pricing,output,*,seconds=55,control=False):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 3<=seconds<=90:raise ValueError('bounded one-cell pricing required')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows'];quadratic=f['quadratic'];dimension=int(f['dimension']);meta=json.loads(str(f['metadata']))
    d=A.shape[1];n=d-1;pairs=list(combinations(range(n),2))
    if control:
        if not meta['control']or n!=3:raise ValueError('known three-AND control problem required')
        rows=list(range(3));weights=[1,1,1];old_max=1;D=1;cap_meta=dict(control=True)
    else:
        cap=json.loads(capacity.read_text());prior=json.loads(pricing.read_text());cap_meta=cap['source_metadata']
        if (meta['control']or cap['status']!='exact_nonnegative_capacity_certificate_verified_FOR_THIS_BANK'
                or not prior['pricing_scan_complete']or prior['capacity_sha256']!=hashlib.sha256(capacity.read_bytes()).hexdigest()
                or meta['root_problem_sha256']!=cap_meta['problem_sha256']or meta['source_sha256']!=cap_meta['source_sha256']):
            raise ValueError('bound complete root pricing and actual joint care required')
        rows=cap['capacity_rows'];weights=cap['capacity_weights'];old_max=prior['maximum_priced_numerator'];D=cap['capacity_denominator']
    if not np.array_equal(N@A[minor],np.eye(d,dtype=np.int64))or not np.array_equal(A@N,C):raise ValueError('exact integer-invertible minor required')
    columns=[bit_column(A[:,j])for j in range(d)];affine=basis_of(columns)
    raw=[reduce_by(columns[i+1]&columns[j+1],affine)for i,j in pairs];qb=basis_of(raw);pivots=sorted(qb)
    project=lambda value:sum((value>>p&1)<<j for j,p in enumerate(pivots))
    if dimension!=len(pivots):raise ValueError('fresh quadratic quotient dimension differs')
    for v,packed in zip(raw,quadratic):
        if project(v)!=int.from_bytes(packed.tobytes(),'little'):raise ValueError('exported cell geometry differs from fresh actual truth')
    model=cp_model.CpModel();lo=[model.new_bool_var(f'L{j}')for j in range(d)];hi=[model.new_bool_var(f'H{j}')for j in range(d)];model.add(hi[0]==0)
    for row in C:
        S=sum(int(row[j])*(lo[int(j)]+2*hi[int(j)])for j in np.flatnonzero(row));model.add(S>=0);model.add(S<=3)
    odd=[model.new_bool_var(f'a{j}')for j in range(n)]
    for i,row in enumerate(N[1:]):model.add_bool_xor([*(lo[j]for j,v in enumerate(row)if int(v)&1),odd[i].Not()])
    products=[model.new_bool_var(f'p{j}')for j in range(len(pairs))]
    for out,(i,j)in zip(products,pairs):
        model.add_bool_and([odd[i],odd[j]]).only_enforce_if(out);model.add_bool_or([odd[i].Not(),odd[j].Not(),out])
    bits=[]
    for bit in rows:
        v=model.new_bool_var(f'q{bit}');model.add_bool_xor([*(products[j]for j,column in enumerate(quadratic)if int(column[bit//64])>>(bit%64)&1),v.Not()]);bits.append(v)
    score=sum(int(w)*v for w,v in zip(weights,bits));model.add(score>=int(old_max)+1)
    if control:
        form=np.asarray([0,1,1,1]);given=(A@form)[minor]
        for j,v in enumerate(given):model.add_hint(lo[j],int(v)&1);model.add_hint(hi[j],int(v)>>1)
    error=model.validate()
    if error:raise ValueError(error)
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=2
    solver.parameters.linearization_level=0;solver.parameters.cp_model_presolve=False;solver.parameters.random_seed=1026
    status=solver.solve(model);result=dict(format='cryptoqubo.general-affine-count-capacity-pricing.v1',status='general_scalar_pricing_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),source_metadata=meta,control=control,
        solver_status=solver.status_name(status),ortools_version=ortools.__version__,complete_root_gate_maximum_numerator=old_max,
        denominator=D,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if status in(cp_model.FEASIBLE,cp_model.OPTIMAL):
        values=np.asarray([solver.value(a)+2*solver.value(b)for a,b in zip(lo,hi)],dtype=np.int64);form=N@values;S=A@form
        if np.any((S<0)|(S>3)):raise ValueError('general scalar leaves actual complete care0..3')
        q=reduce_by(bit_column(S//2),affine)
        if reduce_by(q,qb):raise ValueError('general scalar is outside the actual quadratic function space')
        code=project(q);measured=sum(int(w)*(code>>bit&1)for bit,w in zip(rows,weights))
        if measured<=old_max or measured!=solver.value(score):raise ValueError('claimed beyond-root pricing is not a whole-care exact improvement')
        result.update(status='new_one_state_affine_count_function_beyond_complete_root_gate_pricing_REQUIRES_composition',
            integer_affine_form=list(map(int,form)),quadratic_care_class=[(code>>(64*j))&((1<<64)-1)for j in range((dimension+63)//64)],
            exact_capacity_numerator=measured,global_nonnegativity_by_integer_adjacent_root_identity=True)
    elif status==cp_model.INFEASIBLE:result['status']='solver_reported_no_general_scalar_beats_this_capacity_root_max_NOT_general_impossibility'
    if control and result['status']!='new_one_state_affine_count_function_beyond_complete_root_gate_pricing_REQUIRES_composition':raise ValueError('known majority pricing control failed')
    result.update(seconds=time.monotonic()-started,solver_statistics=solver.response_stats());output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:result.get(k)for k in('status','exact_capacity_numerator','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--problem',type=Path,required=True);p.add_argument('--capacity',type=Path);p.add_argument('--pricing',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=55);p.add_argument('--control',action='store_true')
    a=p.parse_args();run(a.problem,a.capacity,a.pricing,a.output,seconds=a.seconds,control=a.control)
