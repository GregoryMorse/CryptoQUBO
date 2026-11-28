"""Synthesize a globally nonnegative MULTI-OUTPUT relation,not a gate DAG.

Price integer-affine adjacent-root atoms against actual wrong-parity words.
For a fixed teacher every atom is Boolean on all teacher rows. If a wrong
word cannot have t<=-1, an exact Farkas proof excludes this atom cone there:
the complementary form1-t covers the other possibility t>=2. This is NOT
general QUBO infeasibility. Bounded integer failures remain unresolved.
All output couplings are allowed; no six outputs or output order are fixed.
"""
from pathlib import Path
from fractions import Fraction
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import atomic_json


def affine_row(word,width):return np.asarray([1,*(word>>i&1 for i in range(width))],dtype=np.int64)


def verify_atom(A,bad,coefficients):
    if len(coefficients)!=A.shape[1]or any(type(v)is not int for v in coefficients)or sum(map(abs,coefficients))>=2**50:
        raise ValueError('complete bounded exact integer affine root required')
    values=A@np.asarray(coefficients,dtype=np.int64);outside=sum(int(a)*int(b)for a,b in zip(bad,coefficients))
    if not np.isin(values,(0,1)).all()or outside> -1:raise ValueError('full teacher and actual wrong-word root inequalities failed')
    return dict(teacher_rows=len(A),integer_wrong_root_value=outside,all_teacher_root_values_zero_or_one=True)


def verify_no_atom(A,bad,certificate):
    lo=certificate['lower_weights'];hi=certificate['upper_weights'];b=certificate['wrong_bound_weight']
    if type(b)is not int or b<0 or any(type(a)is not int or a>0 for _,a in lo)or any(type(a)is not int or a<0 for _,a in hi):
        raise ValueError('exact affine Farkas signs required')
    total=[b*int(v)for v in bad]
    for rows in(lo,hi):
        if len({i for i,_ in rows})!=len(rows):raise ValueError('distinct actual teacher indices required')
        for i,a in rows:
            if type(i)is not int or not 0<=i<len(A):raise ValueError('actual teacher row required')
            for j,v in enumerate(A[i]):total[j]+=a*int(v)
    rhs=sum(a for _,a in hi)-b
    if any(total)or rhs>=0 or rhs!=certificate['negative_rhs']:raise ValueError('all affine moments must cancel with a negative RHS')
    return dict(all_coefficients_cancel_with_Python_integers=True,negative_rhs=rhs,
        arbitrary_integer_adjacent_root_cone_cannot_exclude_this_wrong_word=True,general_QUBO_infeasibility_NOT_claimed=True)


def recover_ray(A,bad,L,H,B):
    left=np.flatnonzero(np.abs(L)>1e-10);right=np.flatnonzero(np.abs(H)>1e-10)
    numbers=[*(float(L[i])for i in left),*(float(H[i])for i in right),float(B)]
    candidates=([round(v*D)for v in numbers]for D in range(1,129))
    extra=[]
    for limit in(128,1024,10000,100000,1000000):
        rational=[Fraction(v).limit_denominator(limit)for v in numbers];D=math.lcm(*(v.denominator for v in rational))
        if D.bit_length()<=512:extra.append([int(v*D)for v in rational])
    for nums in __import__('itertools').chain(candidates,extra):
        lo=[(int(i),a)for i,a in zip(left,nums)if a];hi=[(int(i),a)for i,a in zip(right,nums[len(left):])if a];b=nums[-1]
        cert=dict(lower_weights=lo,upper_weights=hi,wrong_bound_weight=b,negative_rhs=sum(a for _,a in hi)-b)
        try:return cert,verify_no_atom(A,bad,cert)
        except ValueError:continue
    return None


def run(source,index,output,*,seconds=35,maximum_coefficient=8,maximum_roots=16):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index)
    oracle=CareOutputOracle(data,index);width=oracle.width;words=sorted(teacher)
    A=np.asarray([affine_row(w,width)for w in words],dtype=np.int64)
    q=[0]*oracle.nf;atoms=[];trace=[];report=dict(format='cryptoqubo.multioutput-global-integer-root-cell.v1',status='searching',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,inputs=data['inputs'],outputs=data['outputs'],
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        no_output_DAG_or_fixed_six_gate_assumption=True,integer_affine_coefficient_search_cap=maximum_coefficient,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    for term in record.get('seed_integer_root_terms',()):
        a=[term['constant'],*term['coefficients']]
        if any(type(v)is not int for v in a)or not np.isin(A@np.asarray(a,dtype=np.int64),(0,1)).all():raise ValueError('seed root fails complete teacher audit')
        atoms.append(dict(affine_coefficients=a,origin='explicit_verified_seed'))
        q=[x+y for x,y in zip(q,adjacent_root_penalty(a[0],a[1:]))]
    def save():
        report.update(roots=atoms,trace=trace,seconds=time.monotonic()-started);atomic_json(output,report)
    save();preferred=tuple(record.get('wrong_probe_words',()))
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for iteration in range(maximum_roots+1):
            energy=oracle.energies(q,integer=True);wrong=(oracle.rhs==1)&(energy==0);count=int(np.sum(wrong))
            if np.any(energy<0):raise ValueError('sum of integer adjacent-root penalties became negative')
            if not count:
                if any(energy[i,code]for i,code in enumerate(record['output_codes'])):raise ValueError('teacher zero lost')
                report.update(status='verified_global_multioutput_root_cell_REQUIRES_parent_and_leaf_export',
                    uncovered_wrong_words=0,
                    integer_cell=dict(coefficients=q,maxQ=max(map(abs,q)),NNZ=sum(bool(v)for v in q),L1=sum(map(abs,q))),
                    full_care_output_assignments_checked=int(energy.size),all_wrong_parity_codes_strictly_positive=True,
                    global_nonnegativity_proved_by_integer_root_sum=True)
                break
            report['uncovered_wrong_words']=count
            if iteration==maximum_roots or deadline-time.monotonic()<2:report['status']='bounded_root_count_or_deadline_NOT_infeasibility';break
            locations={w:i for i,w in enumerate(oracle.words)};bad_word=None
            for w in preferred:
                old=w&((1<<data['inputs'])-1);code=w>>data['inputs']
                if old not in locations or not 0<=code<1<<data['outputs']or not oracle.rhs[locations[old],code]:raise ValueError('probe must be an actual wrong-parity care word')
                if energy[locations[old],code]==0:bad_word=w;break
            if bad_word is None:
                i,j=np.argwhere(wrong)[0];bad_word=oracle.words[int(i)]+(int(j)<<data['inputs'])
            bad=affine_row(bad_word,width);row=dict(iteration=iteration,uncovered=count,wrong_word=bad_word);trace.append(row)
            with gp.Model('multioutput_affine_root_pricing',env=env)as model:
                model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=1.2;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.NumericFocus=2
                model.Params.InfUnbdInfo=1;model.Params.DualReductions=0;model.Params.TimeLimit=max(1,min(5,(deadline-time.monotonic())/3))
                v=model.addMVar(width+1,lb=-gp.GRB.INFINITY);low=model.addConstr(A.astype(float)@v>=0);high=model.addConstr(A.astype(float)@v<=1)
                bound=model.addConstr(bad.astype(float)@v<=-1);model.setObjective(0);model.optimize();row['LP_status']=int(model.Status)
                if model.Status==gp.GRB.INFEASIBLE:
                    found=recover_ray(A,bad,np.asarray(low.FarkasDual),np.asarray(high.FarkasDual),float(bound.FarkasDual))
                    if found:
                        cert,check=found;report.update(status='exact_no_adjacent_root_cone_for_this_multioutput_teacher',
                            wrong_word=bad_word,certificate=cert,independent_replay=check)
                    else:report['status']='numeric_root_pricing_infeasible_NOT_exact'
                    break
                if not model.SolCount:report['status']='LP_no_incumbent_NOT_infeasibility';break
                radius=model.addVar(lb=0,ub=maximum_coefficient);model.addConstr(v<=radius);model.addConstr(v>=-radius);model.setObjective(radius)
                model.Params.TimeLimit=max(1,min(3,(deadline-time.monotonic())/3));model.optimize();candidate=None
                if model.SolCount:
                    proposed=list(map(int,np.rint(v.X)))
                    try:verify_atom(A,bad,proposed);candidate=proposed
                    except ValueError:pass
                if candidate is None:
                    if deadline-time.monotonic()<2:report['status']='integer_pricing_deadline_NOT_infeasibility';break
                    v.VType=gp.GRB.INTEGER;v.LB=-maximum_coefficient;v.UB=maximum_coefficient
                    model.Params.TimeLimit=max(1,min(8,deadline-time.monotonic()));model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.optimize()
                    row['integer_status']=int(model.Status)
                    if not model.SolCount:report['status']='bounded_integer_pricing_no_incumbent_NOT_unrestricted_infeasibility';break
                    candidate=list(map(int,np.rint(v.X)));verify_atom(A,bad,candidate)
                atoms.append(dict(affine_coefficients=candidate,wrong_word=bad_word,origin='LP_then_exact_integer_pricing'))
                term=adjacent_root_penalty(candidate[0],candidate[1:]);q=[x+y for x,y in zip(q,term)];save()
    save();print({k:report.get(k)for k in('status','case_index','uncovered_wrong_words','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--case-index',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=35);p.add_argument('--maximum-roots',type=int,default=16)
    p.add_argument('--maximum-coefficient',type=int,default=8);a=p.parse_args()
    if not 5<=a.seconds<=120 or not 1<=a.maximum_roots<=32 or not 2<=a.maximum_coefficient<=16:raise ValueError('bounded relation-cell probe required')
    run(a.source,a.case_index,a.output,seconds=a.seconds,maximum_coefficient=a.maximum_coefficient,maximum_roots=a.maximum_roots)
