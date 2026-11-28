"""Learn new scalar QUBO charts,not only unions of old gate inputs.

Q(x,y)=Q0(x)+y*L(x) implies (1-2*f(x))*L(x)>=1 at deterministic graph
zeros with unit wrong-output gap. Sparse linear separation is therefore a
necessary chart filter. Candidate parent-affine output phases come from the
complete Boolean-affine root bank and old gate-input phase combinations.
Promising literal-coordinate supports get an arbitrary full-cube QUBO LP.
No coefficient cap,no new input states;none of this proves all-phase closure.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from scripts.solve_small_multioutput_relation import recover_exact_vertex
from scripts.probe_two_gate_arbitrary_cells import exact_cell,control
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution


def field_from_scalar_Q(q,inputs):
    arity=inputs+1
    if len(q)!=arity*(arity+1)//2+1:raise ValueError('one-output complete Boolean quadratic required')
    field=[int(q[inputs])]+[0]*inputs
    for(i,j),v in zip(combinations(range(arity),2),q[arity:-1]):
        if j==inputs:field[i+1]=int(v)
    return tuple(field)


def phase_candidates(A,known,pair,root_bank=None,metadata=None):
    def mask(form):return sum((int(v)&1)<<j for j,v in enumerate(form))&~1
    candidates={0,*[1<<j for j in range(1,A.shape[1])]}
    inputs=[mask([c,*row])for gate in pair for c,row in known['cells'][gate]['forms']]
    for v in inputs:candidates.add(v)
    for v,w in combinations(inputs,2):candidates.add(v^w)
    if root_bank is not None:
        roots=json.loads(root_bank.read_text())
        if roots['source_problem_sha256']!=metadata['problem_sha256']:raise ValueError('Boolean-root bank has another actual parent care')
        for form in roots['root_coefficients']:
            values=A@np.asarray(form,dtype=np.int64)
            if np.any((values!=0)&(values!=1)):raise ValueError('submitted parent root is not Boolean on actual care')
            candidates.add(mask(form))
    return sorted(candidates,key=lambda v:(v.bit_count(),v))


def exact_threshold_trade(A,target,lower_ray,upper_ray):
    from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas,reconstruct_circuit_farkas
    nr=len(A);ray=np.r_[lower_ray,upper_ray];support=np.flatnonzero(abs(ray)>1e-9)
    if not 1<=len(support)<=100:return None
    if any((i<nr and target[i])or(i>=nr and not target[i-nr])for i in support):return None
    rows=[int(i%nr)for i in support];signs=[1 if i<nr else-1 for i in support]
    F=np.asarray([sign*A[i]for i,sign in zip(rows,signs)],dtype=np.int64);rhs=np.ones(len(F),dtype=np.int64);values=ray[support];norm=max(abs(values));proof=None
    for scale in(*range(1,65),256,1024):
        w=tuple(map(int,np.rint(values/norm*scale)))
        if verify_integer_farkas(F,rhs,len(F),w):proof=dict(weights=[[i,v]for i,v in enumerate(w)if v]);break
    if proof is None:proof=reconstruct_circuit_farkas(F,rhs,len(F),values)
    if proof is None:return None
    selected=[i for i,_ in proof['weights']];weights=[-int(v)for _,v in proof['weights']]
    if any(w<=0 for w in weights):raise ValueError('positive convex-trade weights required')
    return dict(rows=[rows[i]for i in selected],weights=weights,exact_signed_parent_moments_vanish=True)


def integer_separator(A,target,values):
    signs=1-2*target
    for denominator in range(1,257):
        v=np.rint(np.asarray(values)*denominator).astype(np.int64)
        divisor=gcd(*map(int,v))
        if divisor:v//=divisor
        if np.all((A@v)*signs>=1):return v
    return None


def chart_Q(env,A,target,support,seconds):
    import gurobipy as gp
    n=len(support);bits=A[:,support];patterns=bits@np.asarray([1<<j for j in range(n)],dtype=np.int64)
    observed=sorted(set(map(int,patterns)));reps=[int(np.flatnonzero(patterns==p)[0])for p in observed]
    if any(np.any(target[patterns==p]!=target[i])for p,i in zip(observed,reps)):raise ValueError('separator support does not determine target')
    _,X=features(np.arange(1<<(n+1),dtype=np.uint64),n+1);good=np.asarray([p+(int(target[i])<<n)for p,i in zip(observed,reps)],dtype=np.int64)
    wrong=np.asarray([p+((1-int(target[i]))<<n)for p,i in zip(observed,reps)],dtype=np.int64)
    rhs=np.zeros(len(X),dtype=np.int64);rhs[wrong]=1
    with gp.Model('learned_scalar_chart_Q',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.TimeLimit=max(.01,seconds)
        q=model.addMVar(X.shape[1],lb=-gp.GRB.INFINITY);model.addConstr(X.astype(float)@q>=rhs);model.addConstr(X[good].sum(axis=0).astype(float)@q==0);model.setObjective(0);model.optimize()
        record=dict(input_support=list(map(int,support)),input_patterns=len(observed),inputs=n,LP_status=int(model.Status))
        if model.SolCount:
            integer=None
            for v in common_denominator_candidates(q.X,X[good],maximum=1000000,denominator_limit=256):
                if exact_cell(v,X,good,wrong):integer=v;break
            if integer is None:
                v=recover_exact_vertex(q.X,X,rhs,good)
                if v is not None and exact_cell(v,X,good,wrong):integer=v
            if integer is not None:record['primitive_coefficients']=list(integer)
        return record


def run(source,carry,roots,output,*,seconds=110,pairs=((3,6),(4,6),(3,4))):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=150:raise ValueError('bounded learned-chart search required')
    if output.exists():raise ValueError('fresh immutable learned-chart run required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];meta=json.loads(str(f['metadata']))
    known=json.loads(carry.read_text())
    if meta['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest():raise ValueError('learned-chart teacher changed')
    result=dict(format='cryptoqubo.sparse_scalar_chart_learning.v1',status='sparse_chart_portfolio_unfinished_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest()if roots else None,
        input_chart_learned_NOT_fixed_to_old_gate_union=True,phase_search_NOT_all_affine_phases=True,
        queries=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);gain=None;last_save=time.monotonic()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('sparse_parent_output_field',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
            model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9
            w=model.addMVar(A.shape[1],lb=-gp.GRB.INFINITY);absolute=model.addMVar(A.shape[1],lb=0)
            model.addConstr(absolute>=w);model.addConstr(absolute>=-w)
            lo=model.addConstr(A.astype(float)@w>=np.full(len(A),-gp.GRB.INFINITY));hi=model.addConstr(-A.astype(float)@w>=np.full(len(A),-gp.GRB.INFINITY));model.setObjective(absolute.sum())
            for pair in pairs:
                H=np.bitwise_xor.reduce(old[:,list(pair)],axis=1);candidates=phase_candidates(A,known,pair,roots,meta)
                for mask in candidates:
                    if time.monotonic()>=deadline:break
                    phi=np.asarray([mask>>j&1 for j in range(A.shape[1])],dtype=np.int64);target=H^(A@phi%2)
                    lo.RHS=np.where(target==0,1.,-gp.GRB.INFINITY);hi.RHS=np.where(target==1,1.,-gp.GRB.INFINITY)
                    model.Params.TimeLimit=min(.5,max(.01,deadline-time.monotonic()));model.optimize();record=dict(pair=list(pair),phase_mask=mask,threshold_LP_status=int(model.Status))
                    if model.Status==gp.GRB.INFEASIBLE:record['threshold_trade']=exact_threshold_trade(A,target,np.asarray(lo.FarkasDual),np.asarray(hi.FarkasDual))
                    elif model.SolCount:
                        separator=integer_separator(A,target,w.X)
                        if separator is not None:
                            support=list(map(int,np.flatnonzero(separator[1:])+1));record.update(exact_separator=separator.tolist(),support=support)
                            if len(support)<=11:
                                graph=chart_Q(env,A,target,support,min(1,max(.01,deadline-time.monotonic())));record['chart']=graph
                                if graph.get('primitive_coefficients'):
                                    q=tuple(graph['primitive_coefficients']);width=A.shape[1]-1
                                    native_forms=[(0,tuple(int(j==column-1)for j in range(width+1)))for column in support]
                                    native_forms.append((0,tuple([0]*width+[1])))
                                    compiled,weights=extend_on_affine_forms(q,native_forms);audit=verify_integer_safe_substitution(q,native_forms,compiled,weights)
                                    if max(map(abs,compiled))!=max(map(abs,q)):raise ValueError('literal chart unexpectedly enlarged primitive coefficients')
                                    gain=dict(replaced_outputs=list(pair),physical_affine_phase=phi.tolist(),literal_parent_input_columns=support,
                                        primitive_coefficients=list(q),integer_safe_native_coefficients=list(compiled),scalar_substitution_audit=audit,
                                        primitive_and_native_cell_maxQ_equal=True,nominal_output_saving=1,
                                        requires_full_native_carry_COPY_decoder_and_unitcoverage=True)
                    result['queries'].append(record)
                    if gain is not None:break
                    if time.monotonic()-last_save>=2:result['seconds']=time.monotonic()-started;atomic_json(output,result);last_save=time.monotonic()
                if gain is not None or time.monotonic()>=deadline:break
    if gain is not None:result.update(status='learned_integer_scalar_chart_REQUIRES_native_compilation',**gain)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','replaced_outputs','seconds')},'queries',len(result['queries']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--roots',type=Path);p.add_argument('--seconds',type=float,default=110)
    a=p.parse_args();run(a.source,a.carry,a.roots,a.output,seconds=a.seconds)
