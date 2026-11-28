"""All-affine-phase,LP-first parent-history counter retirement.

S=R*c must lie in2*u+4*h+[0,1]. u is the recovered parent gate,h=H XORP*phi.
R omits u;P includes every remaining physical/retained coordinate AND u,
which is recovered as the counter's first output. No constant phase anchor
is imposed. Learned null dependencies give exact inequalities
 sum(w*h)<=floor((sum(-w_negative)-2*sum(w*u))/4).
All search variables are offline. Integer positives require native proof.
"""
from pathlib import Path
from math import gcd
import argparse,hashlib,itertools,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_native_xor_radical_master import NativeParityMaster
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.search_retained_geometry_height import add_height_cut
from scripts.probe_history_counter_retirement import recover_strip_proof,verify_point
from scripts.export_joint_retained_count import exact_minor
from scripts.search_all_retained_count import published_teacher_forms
from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def dependency_cut(R,u,rows,weights,truth=None):
    if not rows or len(rows)!=len(weights)or len(set(rows))!=len(rows):raise ValueError('literal nonempty null dependency required')
    if any(not 0<=i<len(R)for i in rows)or any(type(w)is not int or w==0 for w in weights):raise ValueError('invalid dependency row or integer weight')
    divisor=gcd(*weights);weights=[w//divisor for w in weights]
    if any(sum(w*int(R[i,j])for i,w in zip(rows,weights))for j in range(R.shape[1])):
        raise ValueError('history dependency does not annihilate every available count coefficient')
    capacity=sum(-w for w in weights if w<0);parent=sum(w*int(u[i])for i,w in zip(rows,weights))
    bound=(capacity-2*parent)//4
    cut=dict(rows=list(map(int,rows)),weights=weights,negative_capacity=capacity,parent_dot=parent,upper_bound=bound,
             exact_integer_null_dependency=True)
    if truth is not None and sum(w*int(truth[i])for i,w in zip(rows,weights))<=bound:
        raise ValueError('strip dependency does not reject this phase assignment')
    return cut


def strip_to_cut(R,u,h,proof):
    nr=len(R);rows=proof['rows'];weights=proof['weights'];labels=2*u+4*h
    F=np.asarray([R[i]if i<nr else-R[i-nr]for i in rows],dtype=np.int64)
    rhs=np.asarray([labels[i]if i<nr else-labels[i-nr]-1 for i in rows],dtype=np.int64)
    if not verify_integer_farkas(F,rhs,len(rows),weights):raise ValueError('imported strip Farkas proof differs from this exact chart')
    folded={}
    for i,w in zip(rows,weights):folded[i%nr]=folded.get(i%nr,0)+(w if i>=nr else-w)
    values=sorted((i,w)for i,w in folded.items()if w)
    return dependency_cut(R,u,[i for i,_ in values],[int(w)for _,w in values],h)


def prepare_case(source,parent,axis,removed):
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    A=a['A'];forms=a['teacher_forms'];old=a['old'];removed=sorted(set(removed));kept=[j for j in range(len(forms))if j not in removed]
    if not 2<=len(removed)<=4 or not 0<=axis<A.shape[1]-1:raise ValueError('bounded strict-saving history window required')
    if np.any(forms[kept,axis+1]):raise ValueError('retained current cells depend on retired parent;DAG would be cyclic')
    if not meta['control']:
        if meta['retained_teacher']!='published_exact_count_outputs':raise ValueError('literal published teacher required')
        known=json.loads(parent.read_text());cols=len(known['cells'][0]['forms'][0][1])+1;parent_forms=published_teacher_forms(known,cols)
        offset=axis-(cols-1)
        if not 0<=offset<len(parent_forms)or not np.array_equal((A[:,:cols]@parent_forms.T)//2,A[:,cols:cols+len(parent_forms)]):
            raise ValueError('actual parent gate truth is not the submitted parent record')
    physical=[j for j in range(A.shape[1])if j!=axis+1]
    R=np.column_stack([A[:,physical],old[:,kept]]);u=A[:,axis+1];H=np.bitwise_xor.reduce(old[:,removed],axis=1)
    P=np.column_stack([R,u])
    return dict(a=a,metadata=meta,R=R,u=u,H=H,P=P,axis=axis,removed=removed,kept=kept,physical_columns=physical)


def export_CNF(output,parity_truth,parity_xors,arithmetic):
    extra=WeightedCNF(arithmetic.top)
    for variables,rhs in parity_xors:
        value=-extra.truth
        for v in variables:value=extra.xor(value,v)
        extra.clauses.append([value if rhs else-value])
    clauses=[[parity_truth],*arithmetic.clauses,*extra.clauses];file=output.with_suffix('.cnf')
    with file.open('w')as stream:
        stream.write(f'p cnf {extra.top} {len(clauses)}\n')
        for clause in clauses:stream.write(' '.join(map(str,clause))+' 0\n')
    return hashlib.sha256(file.read_bytes()).hexdigest(),extra.top,len(clauses)


def run(source,parent,portfolio,package,output,*,axis=31,removed=(3,6),seconds=90,fixed_control=False):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=150:raise ValueError('bounded all-phase history search required')
    if output.exists():raise ValueError('fresh immutable all-phase history search required')
    sys.path.insert(0,str(package.resolve()));import pycryptosat
    case=prepare_case(source,parent,axis,removed);a=case['a'];meta=case['metadata'];R=case['R'];u=case['u'];H=case['H'];P=case['P']
    raw=pycryptosat.Solver(threads=1,options={'maxmatrixrows':'60000','maxmatrixcols':'60000','maxnummatrices':'1','autodisablegauss':'0'})
    parity_xors=[]
    class Forward:
        def add_clause(self,c):raw.add_clause(c)
        def add_xor_clause(self,v,rhs):parity_xors.append((v,rhs));raw.add_xor_clause(v,rhs)
    phases=NativeParityMaster(Forward(),P.shape[1]);labels=[]
    for row,target in zip(P,H):
        literal=phases.parity(sum(int(v)<<j for j,v in enumerate(row)));labels.append(-literal if int(target)else literal)
    arithmetic=WeightedCNF(phases.top,maximum_variables=250000);raw.add_clauses(arithmetic.clauses)
    if fixed_control:
        if not meta['control']:raise ValueError('fixed phase only allowed on synthetic control')
        for j in range(P.shape[1]):arithmetic.clauses.append([-(j+1)]);raw.add_clause([-(j+1)])
    pushed=len(arithmetic.clauses);pushed_defs=0;cuts=[];seen=set();queries=[];provisional=[]
    result=dict(format='cryptoqubo.all-phase-parent-history-counter.v1',status='all_phase_history_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,
        parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest()if parent else None,
        parent_axis=axis,removed_teacher_indices=case['removed'],retained_teacher_indices=case['kept'],physical_columns=case['physical_columns'],
        count_columns=R.shape[1],phase_columns=P.shape[1],care_rows=len(R),fixed_control=fixed_control,
        all_affine_phases_including_recovered_parent_output_and_retained_controls=True,no_constant_phase_anchor=True,
        cuts=cuts,queries=queries,provisional_phase_blocks=provisional,imported_cut_count=0,
        solver_version=pycryptosat.VERSION,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True)
    def learn(cut,imported=False):
        nonlocal pushed,pushed_defs
        verified=dependency_cut(R,u,cut['rows'],cut['weights'])
        if verified!=cut:raise ValueError('noncanonical or changed theory inequality')
        key=tuple(zip(cut['rows'],cut['weights']))
        if key in seen:return False
        snapshot=(arithmetic.top,len(arithmetic.clauses),len(arithmetic.definitions))
        try:add_height_cut(arithmetic,[labels[i]for i in cut['rows']],dict(weights=cut['weights'],bound=cut['upper_bound']))
        except MemoryError:
            arithmetic.top=snapshot[0];del arithmetic.clauses[snapshot[1]:];del arithmetic.definitions[snapshot[2]:]
            arithmetic.cache={k:v for k,v in arithmetic.cache.items()if abs(v)<=arithmetic.top};raise
        raw.add_clauses(arithmetic.clauses[pushed:]);pushed=len(arithmetic.clauses)
        for kind,z,*inputs in arithmetic.definitions[pushed_defs:]:
            if kind=='xor':raw.add_xor_clause([z,*map(abs,inputs)],bool(sum(v<0 for v in inputs)%2))
        pushed_defs=len(arithmetic.definitions);seen.add(key);cuts.append(dict(dependency=cut,imported=imported));return True
    if portfolio is not None:
        old=json.loads(portfolio.read_text())
        if(old['source_problem_sha256']!=result['source_problem_sha256']or old['parent_carry_sha256']!=result['parent_sha256']):raise ValueError('seeded theory source changed')
        for index,q in enumerate(old['queries']):
            if q['parent_axis']!=axis or q['removed_teacher_indices']!=case['removed']or not q.get('exact_strip_exclusion'):continue
            truth=H.copy()
            if q['chart']=='canonical':truth^=a['A']@(a['parent_inverse']@truth[a['parent_minor']]%2)%2
            if q['add_parent_output_phase']:truth^=u
            if q['complement']:truth^=1
            cut=strip_to_cut(R,u,truth,q['exact_strip_exclusion']);learn(cut,True)
            learn(dependency_cut(R,u,cut['rows'],[-w for w in cut['weights']]),True)
        result['imported_cut_count']=len(cuts);result['portfolio_sha256']=hashlib.sha256(portfolio.read_bytes()).hexdigest()
    last_save=time.monotonic();gain=None;bounds=None
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('all_phase_history_strip',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
            model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            c=model.addMVar(R.shape[1],lb=-gp.GRB.INFINITY);constraints=model.addConstr(np.vstack([R,-R]).astype(float)@c>=np.zeros(2*len(R)));model.setObjective(0)
            while time.monotonic()<deadline:
                before=time.monotonic();state,assignment=raw.solve(time_limit=min(5,max(.01,deadline-before)))
                q=dict(SAT_status='SAT'if state is True else'UNSAT'if state is False else'UNKNOWN',SAT_seconds=time.monotonic()-before)
                if state is not True:
                    queries.append(q)
                    if state is False:
                        result['status']='solver_reported_all_phase_history_UNSAT_NOT_independent_proof'if not provisional else'all_phase_history_exhausted_with_provisional_blocks_NOT_infeasibility'
                        break
                    continue
                phi=np.asarray([int(bool(assignment[j+1]))for j in range(P.shape[1])],dtype=np.int64)
                truth=H^(P@phi%2)
                if any(int(truth[i])!=int(bool(assignment[abs(v)]))^(v<0)for i,v in enumerate(labels)):raise ValueError('native phase truth mismatch')
                q['phase']=phi.tolist();lower=2*u+4*truth;constraints.RHS=np.r_[lower,-lower-1]
                model.Params.TimeLimit=min(2,max(.01,deadline-time.monotonic()));before=time.monotonic();model.optimize()
                q.update(LP_status=int(model.Status),LP_seconds=time.monotonic()-before)
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=recover_strip_proof(R,lower,np.asarray(constraints.FarkasDual))
                    if proof is None:result['status']='history_LP_rejection_without_exact_cut_NOT_infeasibility';queries.append(q);break
                    cut=strip_to_cut(R,u,truth,proof);q['strip_certificate']=proof
                    try:
                        if not learn(cut):raise ValueError('native master returned a previously excluded label vector')
                        learn(dependency_cut(R,u,cut['rows'],[-w for w in cut['weights']]))
                    except MemoryError:result['status']='history_theory_CNF_guard_NOT_infeasibility';queries.append(q);break
                elif model.SolCount:
                    point=np.rint(c.X).astype(np.int64)
                    if not verify_point(R,point,u,truth):
                        if bounds is None:
                            _,M,D,_,_,_=exact_minor(R)
                            bounds=(np.asarray([-(7*sum(-int(v)for v in row if v<0)//D)for row in M]),np.asarray([7*sum(int(v)for v in row if v>0)//D for row in M]))
                        c.LB=bounds[0];c.UB=bounds[1];c.VType=gp.GRB.INTEGER;c.Start=np.clip(point,*bounds)
                        model.Params.TimeLimit=min(.75,max(.01,deadline-time.monotonic()));model.Params.SolutionLimit=1;model.optimize();q['integer_status']=int(model.Status)
                        if model.SolCount:point=np.rint(c.X).astype(np.int64)
                        c.VType=gp.GRB.CONTINUOUS;c.LB=-gp.GRB.INFINITY;c.UB=gp.GRB.INFINITY;model.Params.SolutionLimit=2000000000
                    if verify_point(R,point,u,truth):
                        gain=dict(count_form=point.tolist(),high_phase=phi.tolist(),nominal_state_saving=len(case['removed'])-1,
                            integer_count_and_both_output_bits_verified_on_actual_care=True,
                            requires_full_native_parent_output_reuse_COPY_decoder_and_unitcoverage=True,
                            existing_parent_gate_may_be_retained_NOT_automatic_physical_parent_retirement=True)
                        result.update(status='exact_all_phase_history_counter_REQUIRES_native_compilation',**gain)
                    else:
                        block=[-(j+1)if bit else j+1 for j,bit in enumerate(phi)];raw.add_clause(block);arithmetic.clauses.append(block);pushed=len(arithmetic.clauses)
                        provisional.append(phi.tolist())
                else:result['status']='history_LP_oracle_unresolved_NOT_infeasibility';queries.append(q);break
                queries.append(q)
                if time.monotonic()-last_save>=2:
                    result.update(seconds=time.monotonic()-started,SAT_variables=arithmetic.top);atomic_json(output,result);last_save=time.monotonic()
                if gain is not None:break
    digest,variables,clause_count=export_CNF(output,phases.truth,parity_xors,arithmetic)
    result.update(seconds=time.monotonic()-started,SAT_variables=arithmetic.top,proof_CNF_variables=variables,proof_CNF_clauses=clause_count,
                  CNF_sha256=digest)
    atomic_json(output,result)
    if fixed_control and gain is None:raise ValueError('all-phase history full-range positive control failed')
    print({k:result.get(k)for k in('status','nominal_state_saving','seconds','SAT_variables')},'queries',len(queries),'cuts',len(cuts),flush=True);return result


def control(folder,*,negative=False):
    folder.mkdir(parents=True,exist_ok=True)
    if negative:
        np.savez_compressed(folder/'source.npz',A=np.asarray([[1,0],[1,1]],dtype=np.int64),
            parent_inverse=np.asarray([[1,0],[-1,1]],dtype=np.int64),parent_minor=np.asarray([0,1]),
            teacher_forms=np.zeros((2,2),dtype=np.int64),old=np.zeros((2,2),dtype=np.int64),
            metadata=np.asarray(json.dumps(dict(control=True,retained_teacher='synthetic_negative_control'))))
        atomic_json(folder/'parent.json',dict(control=True));return
    A=np.asarray([[1,*row,int(sum(row[:3])>=2)]for row in itertools.product((0,1),repeat=4)],dtype=np.int64)
    rows,M,D,_,_,_=exact_minor(A)
    if D!=1:raise ValueError('review synthetic parent minor')
    forms=np.asarray([[0,0,0,0,2,0],[0,0,0,0,0,0]],dtype=np.int64);old=A@forms.T//2
    np.savez_compressed(folder/'source.npz',A=A,parent_inverse=M,parent_minor=rows,teacher_forms=forms,old=old,
        metadata=np.asarray(json.dumps(dict(control=True,retained_teacher='synthetic_control'))))
    atomic_json(folder/'parent.json',dict(control=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','parent','package','output'):p.add_argument('--'+name,type=Path)
    p.add_argument('--portfolio',type=Path);p.add_argument('--axis',type=int,default=31)
    p.add_argument('--removed',default='3,6');p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--fixed-control',action='store_true');p.add_argument('--prepare-control',type=Path)
    p.add_argument('--negative-control',action='store_true')
    a=p.parse_args()
    if a.prepare_control:control(a.prepare_control,negative=a.negative_control)
    else:run(a.source,a.parent,a.portfolio,a.package,a.output,axis=a.axis,removed=tuple(map(int,a.removed.split(','))),seconds=a.seconds,fixed_control=a.fixed_control)
