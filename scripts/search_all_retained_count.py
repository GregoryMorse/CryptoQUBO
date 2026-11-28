"""LP-first count resynthesis using ALL retained nonlinear carry states.

Raw/canonical phase probes are a portfolio,not all-phase infeasibility. Exact
integer interval dependencies are exported so a subsequent SAT phase master
can reuse them without accepting numerical infeasibility as a certificate.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def published_teacher_forms(known,columns):
    out=[]
    for cell in known.get('cells',[]):
        if cell['kind']=='integer_count_0_to_3':pieces=[cell['form']]
        elif cell['kind']in('and','majority'):pieces=cell['forms']
        else:raise ValueError('published teacher is not an independent adjacent-count graph')
        if any(len(row)!=columns-1 or any(type(v)is not int for v in(c,*row))for c,row in pieces):raise ValueError('published teacher input alignment differs')
        out.append([sum(c for c,_ in pieces),*(sum(row[j]for _,row in pieces)for j in range(columns-1))])
    if not out:raise ValueError('published teacher count forms missing;no silent technology-chart substitution')
    return np.asarray(out,dtype=np.int64)


def load_case(source,problem,carry,technology,seed_report,*,teacher='published'):
    data=json.loads(source.read_text());saved=json.loads(seed_report.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    with np.load(technology,allow_pickle=False)as f:forms=f['scalar_forms'];bm=json.loads(str(f['metadata']))
    if(meta['source_sha256']!=sha(source)or bm['source_sha256']!=sha(source)or bm['problem_sha256']!=sha(problem)
            or bm['carry_sha256']!=sha(carry)or saved['technology_bank_sha256']!=sha(technology)
            or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):raise ValueError('actual care,teacher,and technology hashes differ')
    seed=saved['known_seed_indices']
    if data.get('control'):
        forms=forms[seed];selection='synthetic_control'
    elif teacher=='published'or teacher.startswith('hybrid:'):
        technology_forms=forms[seed].copy()
        forms=published_teacher_forms(json.loads(carry.read_text()),A.shape[1]);selection='published_exact_count_outputs'
        if len(forms)!=len(seed):raise ValueError('published teacher output count differs from source control')
        if teacher.startswith('hybrid:'):
            mask=int(teacher.split(':',1)[1])
            if not 0<=mask<1<<len(seed):raise ValueError('bounded explicit teacher mixture required')
            for j in range(len(seed)):
                if mask>>j&1:forms[j]=technology_forms[j]
            selection=f'hybrid_published_technology:{mask}'
    elif teacher=='technology':forms=forms[seed];selection='phase_equivalent_technology_count_outputs'
    else:raise ValueError('explicit published or technology teacher selection required')
    data=dict(data,retained_teacher=selection,retained_teacher_forms_sha256=__import__('hashlib').sha256(json.dumps(forms.tolist(),separators=(',',':')).encode()).hexdigest())
    S=A@forms.T
    if np.any((S<0)|(S>3)):raise ValueError('teacher count range failed')
    old=S//2;bits=np.asarray(data['carry_bits'],dtype=np.int64);r=np.bitwise_xor.reduce(old,axis=1)^bits
    if not np.array_equal(A@(N@r[minor]%2)%2,r):raise ValueError('teacher lost complete actual carry')
    return data,A,N,minor,forms,old,bits


def design(A,old,mask):
    if not 0<mask<1<<old.shape[1]:raise ValueError('literal nonempty removed-state mask required')
    retained=[j for j in range(old.shape[1])if not(mask>>j&1)]
    return np.column_stack([A,old[:,retained]]),retained


def replay_interval_cut(B,cut,truth=None):
    rows=cut['rows'];weights=cut['weights']
    if(len(rows)!=len(weights)or len(set(rows))!=len(rows)or not rows
            or any(type(i)is not int or not 0<=i<len(B)for i in rows)
            or any(type(w)is not int or w==0 for w in weights)):
        raise ValueError('literal nonzero integer interval dependency required')
    if any(sum(w*int(B[i,j])for i,w in zip(rows,weights))for j in range(B.shape[1])):
        raise ValueError('interval dependency does not annihilate all count coefficients')
    negative=sum(-w for w in weights if w<0)
    if negative!=cut['negative_weight_sum']:raise ValueError('interval capacity bound differs')
    if truth is not None and 2*sum(w*int(truth[i])for i,w in zip(rows,weights))<=negative:
        raise ValueError('interval cut does not reject this label assignment')
    return True


def recover_interval_cut(B,truth,lower_dual,upper_dual):
    # Both model blocks are GE:B*c>=2v and -B*c>=-2v-1.
    ray=np.r_[np.asarray(lower_dual,dtype=float),np.asarray(upper_dual,dtype=float)]
    support=np.flatnonzero(np.abs(ray)>1e-9)
    if not 1<=len(support)<=225:return None
    M=np.vstack([B,-B])[support];rhs=np.r_[2*truth,-2*truth-1][support];values=ray[support]
    from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas,reconstruct_circuit_farkas
    norm=float(np.max(np.abs(values)));proof=None
    for scale in(*range(1,65),256,1024,65536):
        weights=tuple(map(int,np.rint(values/norm*scale)))
        if verify_integer_farkas(M,rhs,len(M),weights):proof=dict(weights=[[i,w]for i,w in enumerate(weights)if w]);break
    if proof is None:proof=reconstruct_circuit_farkas(M,rhs,len(M),values)
    if proof is None:return None
    w={}
    for at,weight in proof['weights']:
        row=int(support[at]);index=row%len(B);w[index]=w.get(index,0)+(weight if row>=len(B)else-weight)
    w={i:v for i,v in w.items()if v};divisor=gcd(*w.values())
    if not divisor:return None
    items=sorted((i,v//divisor)for i,v in w.items());cut=dict(rows=[i for i,_ in items],weights=[v for _,v in items],
        negative_weight_sum=sum(-v for _,v in items if v<0),exact_null_dependency=True,
        interpretation='For ANY real count form with2v<=B*c<=2v+1,2*sum(w_i*v_i)<=sum(-w_i for negativew_i).')
    replay_interval_cut(B,cut,truth);return cut


def integer_bounds(B):
    # A mod2-independent minor is also nonsingular over Q. Exact inverse gives
    # bounds on ALL integer coefficients of ANY count whose care range is0..3.
    import sympy as sp
    basis={};rows=[]
    for i,row in enumerate(B):
        value=sum((int(v)&1)<<j for j,v in enumerate(row))
        while value:
            p=value.bit_length()-1
            if p not in basis:basis[p]=value;rows.append(i);break
            value^=basis[p]
        if len(rows)==B.shape[1]:break
    if len(rows)!=B.shape[1]:raise ValueError('all-retained design lacks reviewed full GF2 rank')
    inverse=sp.Matrix(B[rows].tolist()).inv(method='DM')
    low=[int(sp.ceiling(3*sum(v for v in row if v<0)))for row in inverse.tolist()]
    high=[int(sp.floor(3*sum(v for v in row if v>0)))for row in inverse.tolist()]
    return np.asarray(low,dtype=np.int64),np.asarray(high,dtype=np.int64)


def verify_joint_reuse(A,N,minor,carry_bits,forms,mask,form):
    old=(A@forms.T)//2;B,retained=design(A,old,mask);form=np.asarray(form,dtype=np.int64)
    if len(form)!=B.shape[1]:raise ValueError('joint count form has wrong width')
    S=B@form
    if np.any((S<0)|(S>3)):raise ValueError('joint count leaves actual care0..3')
    outputs=[old[:,j]for j in retained]+[S//2]
    if len(outputs)>=old.shape[1]:raise ValueError('joint count does not save states')
    residual=np.bitwise_xor.reduce(np.asarray(outputs,dtype=np.int64),axis=0)^carry_bits;phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('joint count lost the complete actual carry')
    inputs=A.shape[1]-1;width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);terms=[]
    for at,j in enumerate(retained):terms.append((int(forms[j,0]),list(map(int,forms[j,1:])),[(at,-2)]))
    terms.append((int(form[0]),list(map(int,form[1:A.shape[1]])),[(j,int(v))for j,v in enumerate(form[A.shape[1]:])if v]+[(len(retained),-2)]))
    equations=[]
    for c,row,axes in terms:
        full=[*row,*([0]*len(outputs))]
        for axis,v in axes:full[inputs+axis]+=v
        q=[a+b for a,b in zip(q,adjacent_root_penalty(c,full))];equations.append(dict(constant=c,input_coefficients=row,output_terms=axes))
    return dict(outputs=len(outputs),retained_teacher_indices=retained,removed_mask=mask,new_joint_count=list(map(int,form)),
        physical_affine_phase=list(map(int,phase)),integer_equation_terms=equations,integer_cell=dict(coefficients=q),
        all_actual_care_ranges_and_carry_parity_verified=True,global_nonnegativity_by_integer_adjacent_root_identities=True,
        all_retained_states_counted_once=True)


def try_integer(model,coeff,B,target,*,seconds):
    import gurobipy as gp
    raw=coeff.X;candidate=np.rint(raw).astype(np.int64)
    if np.all((B@candidate>=2*target)&(B@candidate<=2*target+1)):return candidate,dict(direct_exact_integer_point=True)
    low,high=integer_bounds(B);coeff.LB=low;coeff.UB=high;coeff.VType=gp.GRB.INTEGER;coeff.Start=np.clip(candidate,low,high)
    model.Params.TimeLimit=seconds;model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.optimize()
    report=dict(integer_solver_status=int(model.Status),integer_solutions=int(model.SolCount),exact_derived_coefficient_bounds=True)
    result=None
    if model.SolCount:
        candidate=np.rint(coeff.X).astype(np.int64)
        if np.any((B@candidate<2*target)|(B@candidate>2*target+1)):raise ValueError('integer candidate failed exact full-care labels')
        result=candidate
    coeff.VType=gp.GRB.CONTINUOUS;coeff.LB=-gp.GRB.INFINITY;coeff.UB=gp.GRB.INFINITY;model.Params.SolutionLimit=2000000000
    return result,report


def run(source,problem,carry,technology,seed_report,output,*,seconds=110,maximum_removed=8,teacher='published'):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds;data,A,N,minor,forms,old,carry_bits=load_case(source,problem,carry,technology,seed_report,teacher=teacher)
    if not 10<=seconds<=180 or not 2<=maximum_removed<=old.shape[1]:raise ValueError('bounded all-retained portfolio required')
    result=dict(format='cryptoqubo.all-retained-count-portfolio.v1',status='all_retained_portfolio_unresolved_NOT_infeasibility',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(technology),
        retained_teacher=data['retained_teacher'],retained_teacher_forms_sha256=data['retained_teacher_forms_sha256'],
        queries=[],all_affine_phases_NOT_searched=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    complete=True;gain=None
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for removed in range(2,maximum_removed+1):
            for indices in combinations(range(old.shape[1]),removed):
                if time.monotonic()>=deadline:complete=False;break
                mask=sum(1<<j for j in indices);B,retained=design(A,old,mask);v=np.bitwise_xor.reduce(old[:,indices],axis=1)
                with gp.Model('all_retained_count',env=env)as model:
                    model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.Method=1
                    model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                    coeff=model.addMVar(B.shape[1],lb=-gp.GRB.INFINITY);lower=model.addConstr(B.astype(float)@coeff>=0);upper=model.addConstr(-B.astype(float)@coeff>=-1);model.setObjective(0)
                    for kind,target in [('raw',v),('canonical',v^(A@(N@v[minor]%2)%2))]:
                        if time.monotonic()>=deadline:complete=False;break
                        lower.RHS=2*target;upper.RHS=-2*target-1;model.Params.TimeLimit=min(1,max(.01,deadline-time.monotonic()));model.optimize()
                        record=dict(removed_mask=mask,phase_kind=kind,retained_states=len(retained),LP_status=int(model.Status))
                        if model.Status==gp.GRB.INFEASIBLE:
                            cut=recover_interval_cut(B,target,lower.FarkasDual,upper.FarkasDual)
                            record['exact_interval_cut']=cut;record['numerical_infeasibility_NOT_exact_proof']=cut is None
                        elif model.SolCount:
                            form,info=try_integer(model,coeff,B,target,seconds=min(.75,max(.01,deadline-time.monotonic())));record.update(info)
                            if form is not None:gain=verify_joint_reuse(A,N,minor,carry_bits,forms,mask,form);gain['target_phase_kind']=kind
                        result['queries'].append(record)
                        if gain is not None:break
                result['seconds']=time.monotonic()-started;atomic_json(output,result)
                if gain is not None or not complete:break
            if gain is not None or not complete:break
    if gain is not None:result.update(status='verified_all_retained_count_REQUIRES_native_composition',**gain)
    elif complete:result['status']='complete_raw_canonical_all_retained_portfolio_NOT_all_phase_infeasibility'
    result.update(complete_selected_targets=complete and gain is None,seconds=time.monotonic()-started);atomic_json(output,result)
    print(dict(status=result['status'],queries=len(result['queries']),exact_cuts=sum(bool(q.get('exact_interval_cut'))for q in result['queries']),outputs=result.get('outputs'),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','technology','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--maximum-removed',type=int,default=8);p.add_argument('--teacher',default='published')
    a=p.parse_args();run(a.source,a.problem,a.carry,a.technology,a.seed_report,a.output,seconds=a.seconds,maximum_removed=a.maximum_removed,teacher=a.teacher)
