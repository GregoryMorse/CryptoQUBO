"""Memory-bounded unbounded-coefficient LP for an actual carry codebook.

Start with teacher equalities and single-output-flip inequalities. Separate
ALL care/output assignments in small batches. Only exact integer full-care
primal checks or exact weighted-row cancellations count as results. No
conditional cell is a complete modular leaf without off-parent repair.
"""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates


class CareOutputOracle:
    """Factor Q(x,y) into input,output,and cross blocks on actual care.

    The biggest energy array is2048x256,not524288x862features. Integer
    arithmetic is exact under the explicit coefficient-L1 envelope.
    """
    def __init__(self,data,index):
        _,self.teacher,target=care_geometry(data,index)
        self.words=tuple(data['input_words']);self.inputs=data['inputs'];self.outputs=data['outputs'];self.width=self.inputs+self.outputs
        self.nf=self.width*(self.width+1)//2+1
        B,F=features(self.words,self.inputs);C,G=features(np.arange(1<<self.outputs,dtype=np.uint64),self.outputs)
        self.B=B.astype(np.int64);self.F=F.astype(np.int64);self.C=C.astype(np.int64);self.G=G.astype(np.int64)
        pairs={ij:self.width+k for k,ij in enumerate(combinations(range(self.width),2))}
        self.input_indices=[*range(self.inputs),*(pairs[i,j]for i,j in combinations(range(self.inputs),2)),self.nf-1]
        self.output_indices=[*(self.inputs+i for i in range(self.outputs)),*(pairs[self.inputs+i,self.inputs+j]for i,j in combinations(range(self.outputs),2))]
        self.cross_indices=np.asarray([[pairs[i,self.inputs+j]for j in range(self.outputs)]for i in range(self.inputs)])
        parity=np.asarray([c.bit_count()%2 for c in range(1<<self.outputs)],dtype=np.int64)
        self.rhs=(np.asarray([target[w]for w in self.words])[:,None]!=parity[None,:]).astype(np.int64)

    def energies(self,q,*,integer=False):
        if len(q)!=self.nf:raise ValueError('complete quadratic vector required')
        if integer and(any(not isinstance(v,(int,np.integer))for v in q)or sum(abs(int(v))for v in q)>=2**54):
            raise ValueError('exact integer vector with bounded coefficientL1 required')
        values=np.asarray(q,dtype=np.int64 if integer else float)
        if not np.all(np.isfinite(values)):raise ValueError('finite coefficients required')
        left=self.F@values[self.input_indices]
        right=self.G@np.concatenate((values[self.output_indices],np.asarray([0],dtype=values.dtype)))
        return left[:,None]+right[None,:]+(self.B@values[self.cross_indices])@self.C.T

    def scan(self,q,*,deadline=None,integer=False,maximum_cuts=512):
        if deadline is not None and time.monotonic()>=deadline:return dict(complete=False,checked=0,cuts=[])
        energy=self.energies(q,integer=integer);margin=energy-self.rhs;bad=np.flatnonzero(margin.ravel()<(0 if integer else -1e-7))
        if len(bad)>maximum_cuts:bad=bad[np.argpartition(margin.ravel()[bad],maximum_cuts-1)[:maximum_cuts]]
        cuts=[];codes=1<<self.outputs
        for flat in bad:
            i,j=divmod(int(flat),codes);cuts.append((float(margin[i,j]),self.words[i]+(j<<self.inputs)))
        return dict(complete=True,checked=int(margin.size),minimum_margin=float(np.min(margin)),cuts=sorted(cuts),
            factored_integer_or_float_block_oracle=True,largest_energy_array_entries=int(margin.size),full_feature_matrix_NOT_allocated=True)


def scan(data,index,q,*,deadline=None,integer=False,maximum_cuts=512):
    return CareOutputOracle(data,index).scan(q,deadline=deadline,integer=integer,maximum_cuts=maximum_cuts)


def replay_dual(data,index,certificate):
    _,teacher,target=care_geometry(data,index);inputs=data['inputs'];width=inputs+data['outputs'];mask=(1<<inputs)-1
    inequalities=certificate['inequality_word_weights'];zeroes=certificate['zero_word_weights']
    if(not inequalities or len({w for w,_ in inequalities})!=len(inequalities)or len({w for w,_ in zeroes})!=len(zeroes)
            or any(type(w)is not int or not 0<=w<1<<width or w&mask not in target or type(a)is not int or a<0 for w,a in inequalities)
            or any(w not in teacher or type(a)is not int for w,a in zeroes)):
        raise ValueError('literal care inequalities and teacher equalities with nonnegative integer inequality weights required')
    points=[*inequalities,*zeroes];monomials=[0,*(1<<i for i in range(width)),*((1<<i)|(1<<j)for i,j in combinations(range(width),2))]
    if any(sum(a for w,a in points if w&m==m)for m in monomials):raise ValueError('integer quadratic moments do not cancel')
    rhs=sum(a for w,a in inequalities if(w>>inputs).bit_count()%2!=target[w&mask])
    if rhs<=0 or rhs!=certificate['positive_rhs']:raise ValueError('strict positive weighted RHS required')
    return dict(status='exact_fixed_teacher_conditional_QUBO_infeasible',positive_rhs=rhs,
        all_quadratic_moments_cancel_with_Python_integers=True,general_leaf_or_other_teacher_infeasibility_NOT_claimed=True)


def recover_dual(data,index,words,b,lam,zero_words,mu,*,deadline):
    li=np.flatnonzero(np.abs(lam)>1e-10);zi=np.flatnonzero(np.abs(mu)>1e-10)
    numeric=[*(float(lam[i])for i in li),*(float(mu[i])for i in zi)]
    scales=list(range(1,257))+[512,1024,2048,4096,8192,16384,65536]
    candidates=([int(round(v*s))for v in numeric]for s in scales)
    extra=[]
    for limit in(128,1024,100000):
        fractions=[Fraction(v).limit_denominator(limit)for v in numeric];D=math.lcm(*(v.denominator for v in fractions))
        if D.bit_length()<=256:extra.append([int(v*D)for v in fractions])
    for weights in __import__('itertools').chain(candidates,extra):
        if time.monotonic()>=deadline:break
        if any(v<0 for v in weights[:len(li)]):continue
        rhs=sum(weights[j]*int(b[i])for j,i in enumerate(li))
        if rhs<=0:continue
        common=math.gcd(*weights);weights=[v//common for v in weights];rhs//=common
        cert=dict(positive_rhs=rhs,inequality_word_weights=[(words[int(i)],v)for i,v in zip(li,weights[:len(li)])if v],
            zero_word_weights=[(zero_words[int(i)],v)for i,v in zip(zi,weights[len(li):])if v])
        try:checked=replay_dual(data,index,cert)
        except ValueError:continue
        return cert,checked
    return None,None


def run(source,index,output,*,seconds=120,simplex_method=1,feasible_start=False):
    import gurobipy as gp
    from scipy.sparse import csr_matrix,hstack
    if not 10<=seconds<=180:raise ValueError('bounded10..180second streamed LP required')
    if simplex_method not in(0,1)or type(feasible_start)is not bool:raise ValueError('explicit primal/dual simplex and Boolean start flag required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index)
    inputs=data['inputs'];outputs=data['outputs'];width=inputs+outputs;nf=width*(width+1)//2+1
    oracle=CareOutputOracle(data,index)
    zero_words=sorted(teacher);_,Z=features(zero_words,width);Z=Z.astype(np.int64)
    initial=sorted({w^ (1<<(inputs+j))for w in teacher for j in range(outputs)});words=list(initial);seen=set(initial)
    report=dict(format='cryptoqubo.streamed-fixed-care-codebook-LP.v1',status='searching',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        case_index=index,inputs=inputs,outputs=outputs,care_rows=len(target),complete_assignments=len(target)*(1<<outputs),
        initial_cuts=len(words),trace=[],coefficient_bound_NOT_used=True,full_feature_matrix_NOT_allocated=True,
        conditional_cell_is_NOT_a_leaf=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    report['simplex_method']=simplex_method;report['exact_zero_coefficients_slack1_start_requested']=feasible_start
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('streamed_unbounded_care_phaseI',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=simplex_method;model.Params.SoftMemLimit=2.2
            if feasible_start:model.Params.LPWarmStart=2;model.Params.NumericFocus=3
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            v=model.addMVar(nf+1,lb=np.asarray([-gp.GRB.INFINITY]*nf+[0.]),ub=np.asarray([gp.GRB.INFINITY]*nf+[1.]))
            equal=model.addMConstr(hstack((csr_matrix(Z.astype(float)),csr_matrix((len(Z),1))),format='csr'),v,gp.GRB.EQUAL,np.zeros(len(Z)))
            blocks=[];rhs=[];constraint_blocks=[]
            def add_words(batch):
                _,F=features(batch,width);b=np.asarray([int((w>>inputs).bit_count()%2!=target[w&((1<<inputs)-1)])for w in batch],dtype=np.int64)
                matrix=hstack((csr_matrix(F.astype(float)),csr_matrix(np.ones((len(batch),1)))),format='csr')
                constraint_blocks.append(model.addMConstr(matrix,v,gp.GRB.GREATER_EQUAL,b.astype(float)));rhs.extend(map(int,b))
            add_words(initial);radius=None
            for iteration in range(40):
                remaining=deadline-time.monotonic()
                if remaining<2:report['status']='streamed_deadline_NOT_infeasibility';break
                v[-1].LB=0;v[-1].UB=1;model.setObjective(v[-1]);model.Params.TimeLimit=max(1,min(20,remaining/3))
                if feasible_start:
                    model.update();v.PStart=np.asarray([0.]*nf+[1.])
                    if radius is not None:radius.PStart=0
                model.optimize();report['last_phaseI_solver_status']=int(model.Status);report['last_phaseI_solutions']=int(model.SolCount)
                if not model.SolCount:report['status']='numeric_failure_or_timeout_NOT_infeasibility';break
                slack=float(v.X[-1]);report['trace'].append(dict(iteration=iteration,cuts=len(words),phaseI=slack,seconds=time.monotonic()-started));save()
                if slack>1e-7:
                    report['status']='positive_numeric_phaseI_NOT_exact'
                    if model.Status==gp.GRB.OPTIMAL:
                        lam=np.concatenate([np.asarray(c.Pi).reshape(-1)for c in constraint_blocks]);mu=np.asarray(equal.Pi).reshape(-1)
                        cert,checked=recover_dual(data,index,words,np.asarray(rhs),lam,zero_words,mu,deadline=deadline)
                        if cert is not None:report.update(status='exact_fixed_teacher_conditional_QUBO_infeasible',exact_infeasibility=cert,independent_replay=checked)
                    break
                point=v.X[:nf].copy();v[-1].UB=0
                if radius is None:
                    radius=model.addVar(lb=0);model.addConstr(v[:nf]<=radius);model.addConstr(v[:nf]>=-radius)
                model.setObjective(radius);model.Params.TimeLimit=max(1,min(20,(deadline-time.monotonic())/3));model.optimize()
                if model.SolCount:point=v.X[:nf].copy()
                separated=oracle.scan(point,deadline=deadline);report['trace'][-1]['separation']={k:v for k,v in separated.items()if k!='cuts'}
                if not separated['complete']:report['status']='numeric_point_full_care_scan_unfinished_NOT_feasible';break
                if not separated['cuts']:
                    report.update(status='numeric_full_care_feasible_NOT_integer',numeric_coefficients=point.tolist(),numeric_radius=float(max(map(abs,point))))
                    for candidate in common_denominator_candidates(point,Z,maximum=100000,denominator_limit=128):
                        if time.monotonic()>=deadline:break
                        q=np.asarray(candidate,dtype=np.int64)
                        if np.any(Z@q):continue
                        checked=oracle.scan(q,deadline=deadline,integer=True)
                        if not checked['complete']or checked['cuts']:continue
                        lower=int(q[-1])+sum(int(a)for a in q[:-1]if a<0)
                        report.update(status='verified_integer_streamed_conditional_cell',integer_cell=dict(coefficients=list(map(int,q)),
                            complete_care_assignments_exactly_checked=checked['checked'],all_teacher_codes_exact_zero=True,
                            all_wrong_parity_codes_gap_at_least1=True,all_correct_parity_codes_nonnegative=True,maxQ=int(max(map(abs,q))),
                            rigorous_global_energy_lower_bound=lower,safe_parent_multiplier=max(1,1-lower)),
                            cell_record=dict(source=data.get('source'),input_axes=tuple(range(inputs)),outputs=outputs,affine_phase=record.get('phase'),
                                integer_cell=dict(coefficients=list(map(int,q))),balance_top_phase=record.get('balance_top_phase',False),
                                parity_by_live_pattern=tuple(target.items())),off_parent_domain_repair_STILL_REQUIRED=True)
                        break
                    break
                added=[w for _,w in separated['cuts']if w not in seen]
                if not added:report['status']='numeric_residual_without_new_cut_NOT_feasible';break
                if len(words)+len(added)>30000:report['status']='finite_cut_memory_guard_NOT_infeasibility';break
                add_words(added);words.extend(added);seen.update(added);save()
    report['final_cuts']=len(words);save();print({k:report.get(k)for k in('status','case_index','initial_cuts','final_cuts','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--case-index',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--simplex-method',type=int,choices=(0,1),default=1);p.add_argument('--feasible-start',action='store_true')
    a=p.parse_args();run(a.source,a.case_index,a.output,seconds=a.seconds,simplex_method=a.simplex_method,feasible_start=a.feasible_start)
