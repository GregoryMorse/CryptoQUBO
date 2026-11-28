"""Price arbitrary integer-affine adjacent-root atoms for a final carry bit.

Each atom has t=c+a*x-y and t in{0,1} on ALL selected teacher rows. It
rejects the wrong y exactly on rows with t=y. Unlike a single |-2| root,
several |-1| roots can collectively enforce the output. Find coverage by
LP first in the FULL existing-state coordinates, integer search only if
the LP permits it. Exact zero-coverage duals exclude this entire atom
family on the remaining rows, not general quadratic separators.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def verify_cover_root(A,a,last):
    if len(a)!=A.shape[1]or any(type(v)is not int for v in a)or a[last]!=-1:raise ValueError('literal integer affine root with output coefficient-1 required')
    if sum(map(abs,a))>=2**50:raise ValueError('finite integer envelope exceeded')
    values=A@np.asarray(a,dtype=np.int64)
    if not np.isin(values,(0,1)).all():raise ValueError('root not Boolean on full actual teacher')
    y=A[:,last];cover=values==y;wrong=values+2*y-1
    if not np.array_equal(cover,(wrong<0)|(wrong>1)):raise ValueError('wrong-bit coverage identity failed')
    return np.flatnonzero(cover).tolist()


def verify_no_cover(A,last,holes,certificate):
    D=certificate['scale'];lo=certificate['lower_weights'];hi=certificate['upper_weights'];mu=certificate['output_equality_weight']
    if type(D)is not int or D<=0 or type(mu)is not int or any(type(a)is not int or a>0 for _,a in lo)or any(type(a)is not int or a<0 for _,a in hi):
        raise ValueError('exact maximum-coverage dual signs required')
    w=np.zeros(len(A),dtype=np.int64);w[holes]=2*A[holes,last]-1;obj=A.T@w;constant=sum(1-int(A[i,last])for i in holes)
    total=[-D*int(v)for v in obj];total[last]+=mu
    for rows in(lo,hi):
        if len({i for i,_ in rows})!=len(rows):raise ValueError('distinct actual row indices required')
        for i,a in rows:
            if type(i)is not int or not 0<=i<len(A):raise ValueError('actual teacher row required')
            for j,v in enumerate(A[i]):total[j]+=a*int(v)
    rhs=sum(a for _,a in hi)-mu+D*constant
    if any(total)or rhs>=D or rhs!=certificate['coverage_upper_numerator']:raise ValueError('exact all-coefficient cancellation and coverage upper bound below1 required')
    return dict(all_affine_coefficients_cancel_with_Python_integers=True,upper_numerator=rhs,denominator=D,
        no_integer_affine_adjacent_root_of_this_coefficient1_family_covers_a_remaining_row=True,
        general_QUBO_infeasibility_NOT_claimed=True)


def run(source,index,output,*,seconds=70,maximum_coefficient=8):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index)
    width=data['inputs']+data['outputs'];words=sorted(teacher);last=width
    A=np.asarray([[1,*(w>>i&1 for i in range(width))]for w in words],dtype=np.int64)
    holes=set(range(len(A)));roots=[];trace=[]
    report=dict(format='cryptoqubo.full-teacher-integer-adjacent-root-cover.v1',status='unresolved',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,width=width,teacher_words=words,
        input_axes=data['inputs'],outputs=data['outputs'],integer_coefficient_search_cap=maximum_coefficient,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        report.update(roots=roots,trace=trace,covered_care_rows=len(A)-len(holes),total_care_rows=len(A),remaining_care_indices=sorted(holes),seconds=time.monotonic()-started)
        atomic_json(output,report)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for iteration in range(16):
            if not holes:report['status']='verified_complete_global_adjacent_root_cover_REQUIRES_retained_cells_and_export';break
            remaining=deadline-time.monotonic()
            if remaining<2:report['status']='root_cover_deadline_NOT_infeasibility';break
            indices=sorted(holes);w=np.zeros(len(A),dtype=np.int64);w[indices]=2*A[indices,last]-1
            obj=A.T@w;constant=sum(1-int(A[i,last])for i in indices)
            row=dict(iteration=iteration,remaining=len(holes));trace.append(row)
            with gp.Model('arbitrary_adjacent_root_cover_pricing',env=env)as model:
                model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=1.2;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.NumericFocus=2
                model.Params.TimeLimit=max(1,min(8,remaining/2))
                v=model.addMVar(width+1,lb=-gp.GRB.INFINITY);low=model.addConstr(A.astype(float)@v>=0);high=model.addConstr(A.astype(float)@v<=1)
                equal=model.addConstr(v[last]==-1);model.setObjective(obj.astype(float)@v+constant,gp.GRB.MAXIMIZE);model.optimize()
                row['LP_status']=int(model.Status)
                if not model.SolCount:report['status']='LP_no_incumbent_NOT_infeasibility';save();break
                row['numeric_new_cover_upper_bound']=float(model.ObjVal)
                if model.Status==gp.GRB.OPTIMAL and model.ObjVal<1-1e-7:
                    L=np.asarray(low.Pi);H=np.asarray(high.Pi);M=float(equal.Pi)
                    for D in range(1,2049):
                        lo=np.rint(D*L).astype(np.int64);hi=np.rint(D*H).astype(np.int64);mu=round(D*M)
                        cert=dict(scale=D,lower_weights=[(i,int(a))for i,a in enumerate(lo)if a],upper_weights=[(i,int(a))for i,a in enumerate(hi)if a],
                            output_equality_weight=mu,coverage_upper_numerator=int(np.sum(hi)-mu+D*constant))
                        try:checked=verify_no_cover(A,last,indices,cert)
                        except ValueError:continue
                        report.update(status='exact_full_adjacent_root_cover_family_stalls_on_remaining_rows',certificate=cert,independent_replay=checked);break
                    if report['status']=='unresolved':report['status']='numeric_zero_cover_upper_NOT_exact'
                    save();break
                point=list(map(int,np.rint(v.X)));cover=[]
                try:cover=verify_cover_root(A,point,last)
                except ValueError:pass
                if not holes.intersection(cover):
                    remaining=deadline-time.monotonic()
                    if remaining<2:report['status']='integer_step_deadline_NOT_infeasibility';save();break
                    v.VType=gp.GRB.INTEGER;v.LB=-maximum_coefficient;v.UB=maximum_coefficient
                    model.addConstr(obj.astype(float)@v+constant>=1);model.Params.TimeLimit=max(1,min(12,remaining));model.Params.SolutionLimit=1;model.Params.MIPFocus=1
                    model.optimize();row['integer_status']=int(model.Status)
                    if not model.SolCount:report['status']='bounded_integer_root_pricing_no_incumbent_NOT_unrestricted_infeasibility';save();break
                    point=list(map(int,np.rint(v.X)));cover=verify_cover_root(A,point,last)
                new=holes.intersection(cover)
                if not new:raise ValueError('reported root gives no new exact coverage')
                q=adjacent_root_penalty(point[0],point[1:]);roots.append(dict(affine_coefficients=point,covered_care_indices=cover,
                    new_rows=len(new),root_maxQ=max(map(abs,q)),root_NNZ=sum(bool(a)for a in q)))
                holes.difference_update(new);row['new_rows']=len(new);save()
    if not holes:report['status']='verified_complete_global_adjacent_root_cover_REQUIRES_retained_cells_and_export'
    save();print({k:report[k]for k in('status','case_index','covered_care_rows','total_care_rows','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--case-index',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=70)
    p.add_argument('--maximum-coefficient',type=int,default=8);a=p.parse_args()
    if not 5<=a.seconds<=120 or not 2<=a.maximum_coefficient<=16:raise ValueError('bounded root-cover probe required')
    run(a.source,a.case_index,a.output,seconds=a.seconds,maximum_coefficient=a.maximum_coefficient)
