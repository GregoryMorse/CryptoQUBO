"""Find a new adjacent-root cell in the FULL existing-output coordinates.

Given a complete actual carry teacher, seek an INTEGER affine form t with
0<=t<=1 on every teacher row and output coefficient <=-2 for its final bit.
Then t(t-1)/2 is nonnegative on the entire Boolean cube, zero on the
teacher, and strictly positive when only that output is flipped. Other
already-counted outputs may appear in t; no old-input root list is assumed
complete. This can extend the positive technology alphabet collectively.

LP first without coefficient bounds. Only exact Farkas cancellations or
integer full-care primal checks count as results. A bounded integer search
failure is not unrestricted infeasibility and a root is not yet a leaf.
"""
from pathlib import Path
from fractions import Fraction
import math
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def verify_root(matrix,coefficients,output_column):
    if any(type(v)is not int for v in coefficients)or len(coefficients)!=matrix.shape[1]:raise ValueError('complete exact integer affine form required')
    if not 1<=output_column<len(coefficients)or coefficients[output_column]>-2:raise ValueError('negative output coefficient of magnitude at least2 required')
    if sum(map(abs,coefficients))>=2**50:raise ValueError('finite exact integer envelope exceeded')
    values=matrix@np.asarray(coefficients,dtype=np.int64)
    if not np.isin(values,(0,1)).all():raise ValueError('affine form must be Boolean on every actual teacher row')
    other=values+(1-2*matrix[:,output_column])*coefficients[output_column]
    if np.isin(other,(0,1)).any():raise ValueError('wrong last-output bit was not excluded')
    return dict(complete_teacher_rows_checked=len(matrix),all_teacher_adjacent_root_values_zero_or_one=True,
        every_single_last_bit_flip_has_strict_positive_penalty=True,
        global_nonnegativity_follows_from_integer_adjacent_root_identity=True)


def verify_dual(matrix,output_column,certificate):
    lo=certificate['lower_weights'];hi=certificate['upper_weights'];b=certificate['output_bound_weight']
    if type(b)is not int or b<0 or any(type(a)is not int or a>0 for _,a in lo)or any(type(a)is not int or a<0 for _,a in hi):
        raise ValueError('exact Farkas signs required')
    total=[0]*matrix.shape[1];total[output_column]=b
    for rows in(lo,hi):
        if len({i for i,_ in rows})!=len(rows):raise ValueError('distinct actual row indices required')
        for i,a in rows:
            if type(i)is not int or not 0<=i<len(matrix):raise ValueError('actual teacher row required')
            for j,v in enumerate(matrix[i]):total[j]+=a*int(v)
    rhs=sum(a for _,a in hi)-2*b
    if any(total)or rhs>=0 or rhs!=certificate['negative_rhs']:raise ValueError('exact affine Farkas cancellation with negative RHS required')
    return dict(all_affine_coefficients_cancel_with_Python_integers=True,negative_rhs=rhs,
        no_single_integer_adjacent_root_with_separating_last_output=True,
        other_cells_or_general_QUBO_infeasibility_NOT_claimed=True)


def recover_dual(matrix,last,L,H,B):
    def check(lo,hi,b):
        cert=dict(lower_weights=[(i,int(a))for i,a in enumerate(lo)if a],upper_weights=[(i,int(a))for i,a in enumerate(hi)if a],
            output_bound_weight=int(b),negative_rhs=sum(map(int,hi))-2*int(b))
        try:return cert,verify_dual(matrix,last,cert)
        except ValueError:return None
    for D in range(1,1025):
        found=check(np.rint(D*L).astype(np.int64),np.rint(D*H).astype(np.int64),round(D*B))
        if found:return found
    # Mixed rational denominators need their LCM,not just more blind scales.
    left=np.flatnonzero(np.abs(L)>1e-10);right=np.flatnonzero(np.abs(H)>1e-10)
    values=[*(float(L[i])for i in left),*(float(H[i])for i in right),float(B)]
    for limit in(128,1024,10000,100000,1000000):
        rational=[Fraction(v).limit_denominator(limit)for v in values];D=math.lcm(*(v.denominator for v in rational))
        if D.bit_length()>512:continue
        nums=[int(v*D)for v in rational];lo=[0]*len(L);hi=[0]*len(H)
        for i,a in zip(left,nums):lo[int(i)]=a
        for i,a in zip(right,nums[len(left):]):hi[int(i)]=a
        found=check(lo,hi,nums[-1])
        if found:return found
    return None


def run(source,index,output,*,seconds=20,maximum_coefficient=8):
    import gurobipy as gp
    started=time.monotonic();data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index)
    width=data['inputs']+data['outputs'];words=sorted(teacher)
    A=np.asarray([[1,*(w>>i&1 for i in range(width))]for w in words],dtype=np.int64);last=width
    report=dict(format='cryptoqubo.full-teacher-adjacent-root-synthesis.v1',status='unresolved',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,width=width,
        actual_teacher_rows=len(words),final_output_axis=width-1,other_existing_outputs_reused=data['outputs']-1,
        unbounded_LP_before_integer_search=True,integer_coefficient_search_cap=maximum_coefficient,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('integer_adjacent_root_full_teacher',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=1.2;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.NumericFocus=2
            model.Params.InfUnbdInfo=1;model.Params.DualReductions=0;model.Params.TimeLimit=min(6,seconds)
            v=model.addMVar(width+1,lb=-gp.GRB.INFINITY)
            low=model.addConstr(A.astype(float)@v>=0);high=model.addConstr(A.astype(float)@v<=1)
            bound=model.addConstr(v[last]<=-2);model.setObjective(0);model.optimize();report['LP_status']=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:
                L=np.asarray(low.FarkasDual);H=np.asarray(high.FarkasDual);B=float(bound.FarkasDual)
                recovered=recover_dual(A,last,L,H,B)
                if recovered:
                    cert,check=recovered
                    report.update(status='exact_no_single_separating_adjacent_root_for_this_teacher',certificate=cert,independent_replay=check)
                else:report.update(status='numeric_LP_infeasible_NOT_exact',numeric_Farkas_lower=[(int(i),float(L[i]))for i in np.flatnonzero(L)],
                    numeric_Farkas_upper=[(int(i),float(H[i]))for i in np.flatnonzero(H)],numeric_Farkas_output_bound=B)
            elif model.SolCount:
                radius=model.addVar(lb=0,ub=maximum_coefficient);model.addConstr(v<=radius);model.addConstr(v>=-radius)
                model.setObjective(radius);model.Params.TimeLimit=min(4,max(1,seconds-(time.monotonic()-started)));model.optimize()
                if model.SolCount:
                    report['numeric_affine_coefficient_radius']=float(radius.X)
                    proposed=list(map(int,np.rint(v.X)))
                    try:check=verify_root(A,proposed,last)
                    except ValueError:check=None
                    if check is not None:report.update(status='verified_new_global_adjacent_root_REQUIRES_composition',affine_coefficients=proposed,independent_replay=check)
                if report['status']=='unresolved'and seconds-(time.monotonic()-started)>1:
                    v.VType=gp.GRB.INTEGER;v.LB=-maximum_coefficient;v.UB=maximum_coefficient
                    model.Params.TimeLimit=max(1,seconds-(time.monotonic()-started));model.Params.SolutionLimit=1;model.Params.MIPFocus=1
                    model.optimize();report['integer_status']=int(model.Status)
                    if model.SolCount:
                        proposed=list(map(int,np.rint(v.X)));check=verify_root(A,proposed,last)
                        report.update(status='verified_new_global_adjacent_root_REQUIRES_composition',affine_coefficients=proposed,independent_replay=check)
                    else:report['status']='bounded_integer_no_root_found_NOT_unrestricted_infeasibility'
            else:report['status']='LP_no_incumbent_NOT_infeasibility'
    if 'affine_coefficients'in report:
        coeff=report['affine_coefficients'];q=adjacent_root_penalty(coeff[0],coeff[1:])
        report['root_term']=dict(constant=coeff[0],coefficients=coeff[1:])
        report['root_polynomial']=dict(coefficients=q,maxQ=max(map(abs,q)),NNZ=sum(bool(a)for a in q),L1=sum(map(abs,q)))
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report.get(k)for k in('status','case_index','numeric_affine_coefficient_radius','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    which=p.add_mutually_exclusive_group(required=True);which.add_argument('--case-index',type=int);which.add_argument('--case-indices')
    p.add_argument('--output',type=Path);p.add_argument('--output-directory',type=Path);p.add_argument('--batch-seconds',type=float,default=90)
    p.add_argument('--seconds',type=float,default=20);p.add_argument('--maximum-coefficient',type=int,default=8)
    a=p.parse_args()
    if not 5<=a.seconds<=40 or not 2<=a.maximum_coefficient<=16:raise ValueError('bounded useful-root probe required')
    if a.case_index is not None:
        if a.output is None:raise ValueError('single case output path required')
        run(a.source,a.case_index,a.output,seconds=a.seconds,maximum_coefficient=a.maximum_coefficient)
    else:
        indices=tuple(map(int,a.case_indices.split(',')))
        if a.output is None or a.output_directory is None or len(set(indices))!=len(indices)or not 1<=len(indices)<=32 or not 10<=a.batch_seconds<=120:
            raise ValueError('distinct bounded1..32case batch, output summary and directory required')
        deadline=time.monotonic()+a.batch_seconds;done=[]
        for index in indices:
            remaining=deadline-time.monotonic()
            if remaining<5:break
            record=run(a.source,index,a.output_directory/f'root{index}.json',seconds=min(a.seconds,remaining),maximum_coefficient=a.maximum_coefficient)
            done.append(dict(case_index=index,status=record['status']))
        atomic_json(a.output,dict(format='cryptoqubo.bounded-full-teacher-root-batch.v1',
            status='complete'if len(done)==len(indices)else'batch_deadline_NOT_infeasibility',
            source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),completed=done,unstarted=list(indices[len(done):])))
