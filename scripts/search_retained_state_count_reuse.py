"""LP-first general affine-count resynthesis using a retained nonlinear state.

Unlike Maj(u,a,b),the new count is ANY integer-affine form in parent inputs
and one already-retained carry output u. Exact minor coordinates bound the
search without guessing coefficient heights. Test real feasibility first,
then integer feasibility; every positive is checked on all actual care rows.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def extend_unimodular_minor(A,N,minor,u):
    C=A@N;residual=u-C@u[minor];choices=np.flatnonzero(np.abs(residual)==1)
    if not len(choices):return None
    at=int(choices[0]);last=np.asarray([*(-C[at]),1],dtype=np.int64)*int(residual[at])
    M=np.column_stack([N,np.zeros(len(N),dtype=np.int64)])-(N@u[minor])[:,None]*last
    M=np.vstack([M,last]);B=np.column_stack([A,u]);rows=[*map(int,minor),at];H=B@M
    if not np.array_equal(M@B[rows],np.eye(len(M),dtype=np.int64))or not np.array_equal(H[rows],np.eye(len(M),dtype=np.int64)):
        raise ValueError('extended integer minor failed its exact inverse')
    return B,M,H,rows


def verify_reuse(A,N,minor,carry_bits,forms,seed,retained_index,removed,form):
    if retained_index in removed or not set(removed)<=set(seed):raise ValueError('first state must actually be retained')
    old=[i for i in seed if i not in removed];outputs=[];equations=[];inputs=A.shape[1]-1
    for index in old:
        S=A@forms[index]
        if np.any((S<0)|(S>3)):raise ValueError('retained source count range failed')
        axis=len(outputs);outputs.append(S//2);equations.append((int(forms[index,0]),list(map(int,forms[index,1:])),[(axis,-2)]))
    u_axis=old.index(retained_index);form=np.asarray(form,dtype=np.int64)
    if len(form)!=A.shape[1]+1:raise ValueError('extended affine count alignment differs')
    S=A@form[:-1]+int(form[-1])*outputs[u_axis]
    if np.any((S<0)|(S>3)):raise ValueError('new general affine count leaves care0..3')
    v_axis=len(outputs);outputs.append(S//2)
    equations.append((int(form[0]),list(map(int,form[1:-1])),[(u_axis,int(form[-1])),(v_axis,-2)]))
    if len(outputs)>=len(seed):raise ValueError('count reuse does not save states')
    residual=np.bitwise_xor.reduce(np.asarray(outputs,dtype=np.int64),axis=0)^carry_bits
    phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('general count reuse lost the complete arithmetic carry')
    width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);terms=[]
    for c,row,axes in equations:
        full=[*row,*([0]*len(outputs))]
        for axis,value in axes:full[inputs+axis]+=value
        q=[a+b for a,b in zip(q,adjacent_root_penalty(c,full))]
        terms.append(dict(constant=c,input_coefficients=row,output_terms=axes))
    return dict(outputs=len(outputs),physical_affine_phase=list(map(int,phase)),integer_equation_terms=terms,
        integer_cell=dict(coefficients=q),all_actual_care_ranges_and_carry_parity_verified=True,
        globally_nonnegative_by_integer_adjacent_root_identities=True,
        retained_state=retained_index,removed_states=list(removed),new_extended_count=list(map(int,form)))


def run(source,problem,carry,bank_path,seed_report,output,*,seconds=110,maximum_removed=2):
    import gurobipy as gp
    if not 10<=seconds<=180 or maximum_removed not in(2,3,4):raise ValueError('bounded reuse LP/ILP portfolio required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());saved=json.loads(seed_report.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    with np.load(bank_path,allow_pickle=False)as f:forms=f['scalar_forms'];bm=json.loads(str(f['metadata']))
    if(meta['source_sha256']!=sha(source)or bm['source_sha256']!=sha(source)or bm['problem_sha256']!=sha(problem)
            or bm['carry_sha256']!=sha(carry)or saved['technology_bank_sha256']!=sha(bank_path)
            or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):raise ValueError('matching actual teacher/technology care required')
    seed=saved['known_seed_indices'];S=A@forms[seed].T
    if np.any((S<0)|(S>3)):raise ValueError('known teacher count range failed')
    old=S//2;carry_bits=np.asarray(data['carry_bits'],dtype=np.int64);canonical=lambda v:v^((A@(N@v[minor]%2))%2)
    if np.any(canonical(np.bitwise_xor.reduce(old,axis=1)^carry_bits)):raise ValueError('source eight-state teacher is not actual carry')
    result=dict(format='cryptoqubo.retained-state-affine-count-reuse.v1',status='retained_count_reuse_unresolved_NOT_infeasibility',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(bank_path),
        maximum_removed=maximum_removed,LP_queries=0,LP_reported_infeasible=0,LP_feasible=0,integer_queries=0,integer_timeouts=0,
        skipped_nonunimodular_retained_states=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
        phase_scope='Raw target and canonical physical-affine quotient representative only;not all possible affine phases.')
    complete=True;gain=None
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for at,g in enumerate(seed):
            if time.monotonic()>=deadline:complete=False;break
            extended=extend_unimodular_minor(A,N,minor,old[:,at])
            if extended is None:result['skipped_nonunimodular_retained_states'].append(g);continue
            B,M,H,rows=extended
            with gp.Model('retained_nonlinear_state_count',env=env)as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Method=1
                values=model.addMVar(H.shape[1],lb=0,ub=3)
                low=model.addConstr(H.astype(float)@values>=0);high=model.addConstr(H.astype(float)@values<=1)
                model.setObjective(0);model.update()
                for removed_count in range(2,maximum_removed+1):
                    for indices in combinations([i for i in range(len(seed))if i!=at],removed_count):
                        v=np.bitwise_xor.reduce(old[:,indices],axis=1)
                        for phase_kind,target in [('raw',v),('canonical',canonical(v))]:
                            if time.monotonic()>=deadline:complete=False;break
                            values.VType=gp.GRB.CONTINUOUS;low.RHS=2*target;high.RHS=2*target+1
                            model.Params.TimeLimit=min(1,max(.01,deadline-time.monotonic()));model.Params.SolutionLimit=2000000000;model.optimize()
                            result['LP_queries']+=1
                            if model.Status==gp.GRB.INFEASIBLE:result['LP_reported_infeasible']+=1;continue
                            if not model.SolCount:continue
                            result['LP_feasible']+=1;x=values.X;rounded=np.rint(x).astype(np.int64)
                            integral=np.max(np.abs(x-rounded))<1e-7 and np.all((H@rounded>=2*target)&(H@rounded<=2*target+1))
                            if not integral:
                                values.VType=gp.GRB.INTEGER;values.Start=rounded
                                model.Params.TimeLimit=min(.75,max(.01,deadline-time.monotonic()));model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.optimize();result['integer_queries']+=1
                                if not model.SolCount:
                                    result['integer_timeouts']+=int(model.Status==gp.GRB.TIME_LIMIT);continue
                                rounded=np.rint(values.X).astype(np.int64)
                            form=M@rounded
                            if not np.array_equal((B@form)//2,target)or np.any((B@form<0)|(B@form>3)):raise ValueError('integer solver candidate fails exact full-care labels')
                            removed=[seed[i]for i in indices]
                            gain=verify_reuse(A,N,minor,carry_bits,forms,seed,g,removed,form)
                            gain['target_phase_kind']=phase_kind;break
                        if gain is not None or not complete:break
                    if gain is not None or not complete:break
            atomic_json(output,dict(result,seconds=time.monotonic()-started))
            if gain is not None or not complete:break
    if gain is not None:result.update(status='verified_retained_count_reuse_REQUIRES_native_composition',**gain)
    elif complete:result['status']='complete_selected_reuse_LP_ILP_portfolio_no_gain_NOT_all_phases_or_QUBOs'
    result.update(complete_selected_targets=complete and gain is None,seconds=time.monotonic()-started);atomic_json(output,result)
    print({k:result.get(k)for k in('status','LP_queries','LP_feasible','integer_queries','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','bank-path','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--maximum-removed',type=int,default=2)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.bank_path,a.seed_report,a.output,seconds=a.seconds,maximum_removed=a.maximum_removed)
