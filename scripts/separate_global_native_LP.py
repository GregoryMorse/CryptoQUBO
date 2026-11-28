"""LP-first global native separation with literal rational counterexamples.

The master retains all earlier constraints. A persistent40-input Boolean
oracle finds violations outside the parent zero graph. Every new row is
replayed with integer numerator arithmetic; numerical UNSAT is NOT a proof.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.exactify_native_neighborhood_lp import reconstruct
from scripts.synthesize_native_zero_basis import nearby_words,near_energies
from scripts.solve_native_coefficient_separation import choose_rows
from scripts.profile_conditional_parent_ratio import evaluate


def replay_witness(P,numerator,denominator,word,n):
    if (not 1<=n<=40 or len(P)!=n*(n+1)//2+1 or len(numerator)!=len(P)
            or any(not isinstance(v,(int,np.integer))for v in(*P,*numerator))
            or type(denominator)is not int or not 1<=denominator<=10**9 or type(word)is not int or not 0<=word<1<<n):
        raise ValueError('literal bounded rational witness required')
    p=evaluate(tuple(map(int,P)),word,n);energy=evaluate(tuple(map(int,numerator)),word,n)
    if p<1 or energy>=denominator:raise ValueError('numerical oracle did not supply an exact violated native row')
    return dict(word=word,parent_energy=p,energy_numerator=energy,denominator=denominator)


def finite_parent_start(P,numerator,denominator,F,cap=64):
    """Exact feasible retained-row start if this scalar adjustment fits.

    This is a construction on the retained finite constraints only,not a
    global repair claim or an exclusion if no such start is returned.
    """
    P,N,F=(np.asarray(v,dtype=np.int64)for v in(P,numerator,F))
    energies=F@N;parent=F@P;bad=energies<denominator
    if np.any(parent<0)or np.any(parent[bad]<=0):return None
    multiplier=int(np.max((denominator-energies[bad]+parent[bad]-1)//parent[bad]))if np.any(bad)else 0
    if sum(map(abs,N))+multiplier*sum(map(abs,P))>=1<<60:return None
    new=N+multiplier*P
    if np.max(np.abs(new),initial=0)>cap*denominator or np.any(F@new<denominator):return None
    return dict(numerator_coefficients=new.tolist(),denominator=int(denominator),parent_multiplier_numerator=multiplier,
                parent_multiplier_denominator=int(denominator),maxQ=float(np.max(np.abs(new))/denominator),
                all_retained_words_exact=True,global_feasibility_NOT_claimed=True)


def global_record(counter,iteration,numerator,denominator):
    if counter.get('denominator')!=denominator:raise ValueError('global oracle denominator changed')
    record=dict(counter)
    record.update(iteration=iteration,numerator_coefficients=list(map(int,numerator)))
    return record


class Oracle:
    def __init__(self,env,P,n):
        import gurobipy as gp
        self.gp=gp;self.P=tuple(P);self.n=n
        self.model=gp.Model('persistent_global_rational_native_oracle',env=env)
        self.model.Params.OutputFlag=0;self.model.Params.Threads=1;self.model.Params.SoftMemLimit=1.5
        self.model.Params.MIPFocus=1;self.model.Params.Heuristics=.5;self.model.Params.SolutionLimit=1
        self.model.Params.FeasibilityTol=1e-9;self.model.Params.IntFeasTol=1e-9
        self.x=self.model.addVars(n,vtype=gp.GRB.BINARY);self.products={}
        for i,j in combinations(range(n),2):
            y=self.model.addVar(lb=0,ub=1);self.products[i,j]=y
            self.model.addConstr(y<=self.x[i]);self.model.addConstr(y<=self.x[j]);self.model.addConstr(y>=self.x[i]+self.x[j]-1)
        self.model.addConstr(self.expression(P)>=1);self.model.setObjective(0);self.query_row=None
    def expression(self,q):
        gp=self.gp;n=self.n
        return q[-1]+gp.quicksum(q[i]*self.x[i]for i in range(n))+gp.quicksum(v*self.products[i,j]for(i,j),v in zip(combinations(range(n),2),q[n:-1])if v)
    def query(self,numerator,denominator,seconds):
        if self.query_row is not None:self.model.remove(self.query_row)
        q=np.asarray(numerator,dtype=float)/denominator
        # A finite numerical threshold only guides discovery. Exact integer
        # replay below decides whether the row may enter the master.
        self.query_row=self.model.addConstr(self.expression(q)<=.999)
        self.model.Params.TimeLimit=max(.01,seconds);self.model.optimize()
        r=dict(solver_status=int(self.model.Status),nodes=float(self.model.NodeCount),seconds=float(self.model.Runtime),
               threshold=.999,global_positivity_NOT_proved=True)
        if self.model.SolCount:
            word=sum(int(self.x[i].X>.5)<<i for i in range(self.n))
            r.update(replay_witness(self.P,numerator,int(denominator),word,self.n))
        return r
    def close(self):self.model.dispose()


def run(kernel,saturation,parent,witness,audit,cuts,global_seeds,output,seconds=140,resume=None):
    import gurobipy as gp
    began=time.monotonic();deadline=began+seconds
    if output.exists()or not 30<=seconds<=180:raise ValueError('fresh bounded global separation required')
    paths=dict(kernel=kernel,saturation=saturation,parent=parent,witness=witness,audit=audit,cuts=cuts,global_seeds=global_seeds)
    hashes={key:hashlib.sha256(p.read_bytes()).hexdigest()for key,p in paths.items()}
    k,s,p,w,a,c,g=(json.loads(paths[key].read_text())for key in paths)
    if (k['core_variables']!=40 or s['kernel_sha256']!=hashes['kernel']or w['kernel_sha256']!=hashes['kernel']
            or c['kernel_sha256']!=hashes['kernel']or c['source_query']!=k['source_query']
            or a['source_sha256']!=hashes['witness']or a['status']!='rational_native_neighborhood_independently_verified_by_literal_monomials'):
        raise ValueError('verified same-chart rational native40 sources required')
    n=40;d=821;P=p['parent_coefficients'];zeros=k['complete_good_zero_words'];zero_set=set(zeros)
    _,Z=features(zeros,n);Z=Z.astype(np.int64)
    _,care=features([*zeros,*k['complete_conditional_wrong_words']],n)
    if len(P)!=d or any(type(v)is not int for v in P)or np.any(care.astype(np.int64)@np.asarray(P,dtype=np.int64)):
        raise ValueError('parent no longer vanishes on complete care')
    known=set(c['invalid_words'])|set(w['retained_invalid_words'])
    seed_words=[]
    for case in g['cases']:
        query=case['query']
        if query.get('word')is not None:
            word=query['word']
            if word in zero_set or evaluate(tuple(P),word,n)<1:raise ValueError('global seed is not outside parent care')
            known.add(word);seed_words.append(word)
    inherited=sorted(known);previous=None
    if resume:
        previous=json.loads(resume.read_text())
        if previous['source_sha256']!=hashes or previous['source_query']!=k['source_query']or not known<=set(previous['invalid_words']):
            raise ValueError('resume changed sources or lost prior constraints')
        known.update(previous['invalid_words'])
    W,invalid=nearby_words(zeros,n)
    result=dict(format='cryptoqubo.LP-global-native-rational-separation.v1',status='building_global_LP_master',
                source_sha256=hashes,kernel_sha256=hashes['kernel'],source_query=k['source_query'],core_variables=n,
                physical_native_bits=n,complete_good_zero_words=zeros,inherited_invalid_words=inherited,
                global_seed_words=seed_words,trace=[]if previous is None else previous['trace'],
                global_counterexamples=[]if previous is None else previous['global_counterexamples'],
                retained_radius_two_counterexamples=[]if previous is None else previous['retained_radius_two_counterexamples'],
                global_positivity_NOT_proved=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if resume:
        result.update(resumed_from_sha256=hashlib.sha256(resume.read_bytes()).hexdigest(),
                      resumed_from_path=resume.as_posix(),optimizer_tree_NOT_resumed=True)
    def save():
        result.update(seconds=time.monotonic()-began,invalid_words=sorted(known));atomic_json(output,result)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',2);env.start()
        with gp.Model('continuous_full_native_global_master',env=env)as master:
            master.Params.OutputFlag=0;master.Params.Threads=2;master.Params.SoftMemLimit=3
            master.Params.Method=1;master.Params.Aggregate=0;master.Params.LPWarmStart=2
            master.Params.FeasibilityTol=1e-9
            q=master.addMVar(d,lb=-64,ub=64);t=master.addVar(lb=0,ub=64)
            master.addConstr(q<=t);master.addConstr(q>=-t);master.setObjective(t)
            indices=k['basis_proof']['independent_zero_rows']
            master.addMConstr(sparse.csr_matrix(Z[indices]),q,gp.GRB.EQUAL,np.zeros(len(indices)))
            active=set()
            def add(words):
                fresh=sorted(set(map(int,words))-active)
                if not fresh:return
                if set(fresh)&zero_set:raise ValueError('good zero excluded from global master')
                _,F=features(fresh,n);master.addMConstr(sparse.csr_matrix(F),q,gp.GRB.GREATER_EQUAL,np.ones(len(fresh)))
                active.update(fresh);known.update(fresh)
            add(known);master.update()
            _,initial_F=features(sorted(active),n)
            seed_source=previous if previous is not None and previous.get('numerator_coefficients')else w
            start=finite_parent_start(P,seed_source['numerator_coefficients'],seed_source['denominator'],initial_F,64)
            if start is not None:
                seed=np.asarray(start['numerator_coefficients'],dtype=float)/start['denominator']
                q.PStart=seed;t.PStart=float(np.max(np.abs(seed)))
                result['exact_finite_LP_start']=start
                result['exact_finite_LP_start_words']=sorted(active)
            else:
                # No infeasible warm-start masquerades as a feasible one.
                # Barrier is a different first-root fallback,not a repeat
                # of the same unresolved cold simplex call.
                master.Params.Method=2;master.Params.LPWarmStart=0
                result['first_LP_uses_barrier_no_feasible_start']=True
            save()
            oracle=Oracle(env,P,n)
            try:
                first_iteration=len(result['trace'])
                for iteration in range(first_iteration,first_iteration+96):
                    remaining=deadline-time.monotonic()
                    if remaining<4:break
                    master.Params.TimeLimit=min(35 if iteration==first_iteration else 15,remaining-3);master.optimize()
                    row=dict(iteration=iteration,master_status=int(master.Status),master_seconds=float(master.Runtime),active_words=len(active))
                    result['trace'].append(row)
                    if not master.SolCount:
                        result['status']='global_master_LP_unresolved_OR_numeric_negative_NOT_external_proof';save();break
                    master.Params.Method=1;master.Params.LPWarmStart=2
                    point=np.asarray(q.X);words=sorted(active);_,F=features(words,n)
                    if np.max(np.abs(Z@point))>1e-6 or np.any(F.astype(np.int64)@point<1-1e-6):raise ValueError('LP point failed complete finite replay')
                    numerator,D=reconstruct(point,s['integer_reduced_rows'],s['pivot_columns'],s['RREF_denominator'])
                    if np.any(Z@numerator)or np.any(F.astype(np.int64)@numerator<D):raise ValueError('exact rational master reconstruction failed')
                    result.update(last_numeric_coefficients=point.tolist(),numeric_coefficients=point.tolist(),numerator_coefficients=numerator.tolist(),denominator=int(D),
                                  point_invalid_words=words,last_point_has_pending_cuts=False)
                    row.update(LP_norm=float(np.max(np.abs(point))),exact_rational_norm=float(np.max(np.abs(numerator))/D))
                    E=near_energies(numerator,n,zeros);bad=invalid&(E<D)
                    if np.any(bad):
                        fresh=choose_rows(W,E/D,invalid,active,512)
                        if not fresh:fresh=[int(W.flat[int(i)])for i in np.flatnonzero(bad)if int(W.flat[int(i)])not in active][:512]
                        if not fresh:raise ValueError('no fresh exact radius-two violation')
                        record=dict(iteration=iteration,numerator_coefficients=numerator.tolist(),denominator=int(D),
                                    words=[dict(word=v,energy_numerator=evaluate(tuple(map(int,numerator)),v,n))for v in fresh])
                        result['retained_radius_two_counterexamples'].append(record);add(fresh);row['new_radius_two_cuts']=len(fresh);result['last_point_has_pending_cuts']=True;save();continue
                    row['complete_radius_two_exact']=True
                    if deadline-time.monotonic()<2:save();break
                    counter=oracle.query(numerator,int(D),min(8,deadline-time.monotonic()-1));row['global_query']=counter
                    save()
                    if counter.get('word')is not None:
                        if counter['word']in active:raise ValueError('global oracle contradicted an exact retained inequality')
                        result['global_counterexamples'].append(global_record(counter,iteration,numerator,int(D)))
                        add([counter['word']]);row['new_global_cuts']=1;result['last_point_has_pending_cuts']=True;save();continue
                    result['status']='global_oracle_no_violation_returned_NOT_exact_global_certificate';save();break
                if result['status']=='building_global_LP_master':result['status']='global_LP_separation_budget_unresolved_NOT_infeasibility'
                save()
            finally:oracle.close()
    print(result['status'],len(result['global_counterexamples']),len(known),result['seconds'],flush=True)


def control(output):
    import gurobipy as gp
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    positive=tuple(4*a+b for a,b in zip(P,Q))
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start();oracle=Oracle(env,P,3)
        try:
            fractional=oracle.query(positive,2,4);integral=oracle.query(positive,1,4)
        finally:oracle.close()
    if fractional.get('word')is None or fractional['energy_numerator']>=2 or integral['solver_status']!=gp.GRB.INFEASIBLE:
        raise ValueError('rational global oracle positive/fractional controls failed')
    atomic_json(output,dict(status='global_rational_oracle_exact_fractional_and_numeric_negative_controls_passed',fractional=fractional,integral=integral))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','saturation','parent','witness','audit','cuts','global-seeds','output'):p.add_argument('--'+name,type=Path,required=name=='output')
    p.add_argument('--resume',type=Path)
    p.add_argument('--control',action='store_true');v=p.parse_args()
    if v.control:control(v.output)
    else:run(v.kernel,v.saturation,v.parent,v.witness,v.audit,v.cuts,v.global_seeds,v.output,resume=v.resume)
