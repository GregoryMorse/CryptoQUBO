"""Joint native coefficient synthesis in verified integer zero directions.

Combine sparse conditional zero-lattice relations with ALL thirteen known
parent components. Conditional wrong outputs and exact nearby invalid words
are constrained jointly. No full global positivity claim follows from this
finite separation;any positive still needs a complete global certificate.
"""
from pathlib import Path
from itertools import combinations,product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_conditional_scalar_charts import graph_matrix,compact_farkas
from scripts.profile_conditional_parent_ratio import split,evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.search_all_retained_count import published_teacher_forms


def nearby_words(zeros,n):
    flips=[1<<i for i in range(n)]+[(1<<i)|(1<<j)for i,j in combinations(range(n),2)]
    words=np.asarray(zeros,dtype=np.uint64)[None,:]^np.asarray(flips,dtype=np.uint64)[:,None]
    invalid=~np.isin(words,np.asarray(zeros,dtype=np.uint64))
    return words,invalid


def near_energies(q,n,zeros):
    bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    linear,matrix=split(q,n)if all(float(v).is_integer()for v in q)else(np.asarray(q[:n]),np.zeros((n,n)))
    if not all(float(v).is_integer()for v in q):
        for(i,j),v in zip(combinations(range(n),2),q[n:-1]):matrix[i,j]=matrix[j,i]=v
    gradients=sign*(linear+bits@matrix)
    return np.asarray([*gradients.T,*[gradients[:,i]+gradients[:,j]+matrix[i,j]*sign[:,i]*sign[:,j]for i,j in combinations(range(n),2)]])


def select_distinct_rows(words,rows,known_words,seen_rows,maximum=128):
    """Do not mark unconsumed pool entries as already constrained."""
    selected=[]
    for word,row in zip(words,rows):
        signature=tuple(map(int,row))
        if signature in seen_rows:
            known_words.add(word);continue
        seen_rows.add(signature);known_words.add(word);selected.append((word,row))
        if len(selected)>=maximum:break
    return selected


def hamming_counterexample(q,n,zeros,radius=3,seconds=5):
    started=time.monotonic();zero_set=set(zeros)
    bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    linear,matrix=split(q,n);gradients=sign*(linear+bits@matrix);checked=0
    for axes in combinations(range(n),radius):
        if time.monotonic()-started>=seconds:return None,False,checked
        energy=sum(gradients[:,i]for i in axes)
        for i,j in combinations(axes,2):energy+=matrix[i,j]*sign[:,i]*sign[:,j]
        checked+=len(zeros)
        for index in np.flatnonzero(energy<=0):
            word=int(zeros[int(index)])
            for axis in axes:word^=1<<axis
            if word not in zero_set:
                if evaluate(tuple(map(int,q)),word,n)!=int(energy[index]):raise ValueError('Hamming counterexample failed scalar energy replay')
                return word,False,checked
    return None,True,checked


def solve(env,B,n,zeros,bad_words,cap,output,*,seconds=90,initial_cuts=None,global_radius=0,maximum_new_cuts=128,integer_physical=False):
    import gurobipy as gp
    started=time.monotonic();B=np.asarray(B,dtype=np.int64);k=len(B);d=B.shape[1]
    if k>512 or n>44 or len(zeros)>4096 or np.max(abs(B),initial=0)>10**6 or not 1<=maximum_new_cuts<=1024:raise ValueError('bounded reduced integer zero directions required')
    _,Z=features(np.asarray(zeros,dtype=np.uint64),n);_,wrong=features(np.asarray(bad_words,dtype=np.uint64),n)
    if np.any(Z.astype(np.int64)@B.T):raise ValueError('basis changes required good zero energies')
    W,invalid=nearby_words(zeros,n);wrong_design=wrong.astype(np.int64)@B.T
    F=np.vstack([np.column_stack([-B.T,np.ones(d,dtype=np.int64)]),np.column_stack([B.T,np.ones(d,dtype=np.int64)]),
                 np.column_stack([wrong_design,np.zeros(len(wrong),dtype=np.int64)]),np.r_[np.zeros(k,dtype=np.int64),1]])
    rhs=np.r_[np.zeros(2*d,dtype=np.int64),np.ones(len(wrong),dtype=np.int64),0]
    result=dict(status='native_zero_basis_unresolved_NOT_infeasibility',basis=B.tolist(),core_variables=n,
                complete_good_zero_words=list(map(int,zeros)),complete_conditional_wrong_words=list(map(int,bad_words)),
                cap=cap,near_invalid_cuts=[],iterations=[],full_global_positivity_NOT_proved=True)
    def save():result['seconds']=time.monotonic()-started;atomic_json(output,result)
    save();known=set(map(int,bad_words));constraints=[];integer_mode=False;native_integer=None;zero_set=set(zeros)
    seen_rows={tuple(map(int,row))for row in wrong_design}
    with gp.Model('native_integer_zero_basis_coefficients',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Method=1
        model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        z=model.addMVar(k+1,lb=-gp.GRB.INFINITY);base=model.addConstr(F.astype(float)@z>=rhs);model.setObjective(z[-1])
        replay_started=time.monotonic();distinct=[]
        for cut in initial_cuts or []:
            word=cut['word'];row=cut['basis_energies'];known.add(word)
            if(type(word)is not int or not 0<=word<1<<n or word in zero_set
                    or len(row)!=k or any(type(v)is not int for v in row)):
                raise ValueError('saved invalid-word witness is malformed')
            signature=tuple(row)
            if signature in seen_rows:continue
            seen_rows.add(signature);distinct.append(cut)
        if distinct:
            _,saved_features=features(np.asarray([c['word']for c in distinct],dtype=np.uint64),n)
            replayed=saved_features.astype(np.int64)@B.T
            if replayed.tolist()!=[c['basis_energies']for c in distinct]:raise ValueError('saved cuts failed exact batched monomial replay')
        for cut in distinct:
            result['near_invalid_cuts'].append(cut)
            constraints.append(model.addConstr(np.asarray(cut['basis_energies'],dtype=float)@z[:k]>=1))
        result['resume_exact_replay_seconds']=time.monotonic()-replay_started
        result['resumed_input_cuts']=len(initial_cuts or []);result['resumed_distinct_cuts']=len(result['near_invalid_cuts']);save()
        def global_neighbor_check(exact):
            if not global_radius:return True
            remaining=seconds-(time.monotonic()-started)
            word,complete,checks=hamming_counterexample(exact,n,zeros,global_radius,max(.01,min(5,remaining)))
            probe=dict(radius=global_radius,complete=complete,assignments_with_duplicates=checks,word=word)
            if word is not None:
                probe.update(candidate_coefficients=list(map(int,exact)),candidate_energy=evaluate(tuple(map(int,exact)),word,n))
            result.setdefault('global_neighbor_queries',[]).append(probe)
            if word is None:return True
            _,feature=features(np.asarray([word],dtype=np.uint64),n);row=feature[0].astype(np.int64)@B.T
            signature=tuple(map(int,row))
            if signature in seen_rows:raise ValueError('integer counterexample violates a previously enforced row')
            seen_rows.add(signature);known.add(word)
            result['near_invalid_cuts'].append(dict(word=word,basis_energies=list(map(int,row)),global_counterexample=True,separation_radius=global_radius))
            constraints.append(model.addConstr(np.asarray(row,dtype=float)@z[:k]>=1));return False
        for iteration in range(120):
            remaining=seconds-(time.monotonic()-started)
            if remaining<=.1:break
            # A first feasible simplex basis can cost more than subsequent
            # reoptimizations. Let that first solve use the bounded budget.
            model.Params.TimeLimit=remaining if integer_mode or iteration==0 else min(15 if k>180 else 5,remaining)
            model.optimize();entry=dict(iteration=iteration,integer_mode=integer_mode,solver_status=int(model.Status))
            result['iterations'].append(entry)
            if not model.SolCount:
                save()
                if model.Status==gp.GRB.TIME_LIMIT and seconds-(time.monotonic()-started)>.2:continue
                break
            point=np.asarray(z.X);q=point[:k]@B;entry['norm']=float(point[-1])
            if not integer_mode and model.Status==gp.GRB.OPTIMAL and point[-1]>cap+1e-7:
                bound=model.addConstr(-z[-1]>=-cap);model.setObjective(0);model.optimize()
                if model.Status==gp.GRB.INFEASIBLE:
                    allF=np.vstack([F,*[np.r_[c['basis_energies'],0][None,:]for c in result['near_invalid_cuts']],np.r_[np.zeros(k,dtype=np.int64),-1][None,:]])
                    allrhs=np.r_[rhs,np.ones(len(result['near_invalid_cuts']),dtype=np.int64),-cap]
                    ray=np.r_[np.asarray(base.FarkasDual),*[float(c.FarkasDual)for c in constraints],float(bound.FarkasDual)]
                    proof=compact_farkas(allF,allrhs,len(allF),ray)
                    result.update(status='exact_native_zero_sublattice_cap_infeasible'if proof else'numerical_native_sublattice_cap_infeasible_NOT_exact',farkas=proof)
                save();break
            energies=near_energies(q,n,zeros)
            violated=np.flatnonzero(invalid&(energies<1-1e-7))
            if not len(violated):
                if not integer_mode:
                    from scripts.recover_sparse_conditional_lattice import nearest
                    result.update(last_numeric_coefficients=list(map(float,q)),last_numeric_basis_coordinates=list(map(float,point[:k])),
                                  last_numeric_norm=float(point[-1]),last_numeric_radius_two_complete=True);save()
                    globally_rejected=False
                    for scale in(1,1.05,1.1,1.2,1.4,1.6,2,3,4,6,8):
                        if time.monotonic()-started>=seconds:break
                        rounded,coordinates=nearest(B,scale*q)
                        if(np.max(abs(rounded))<=cap and np.all(wrong_design@coordinates>=1)
                                and np.all(near_energies(rounded,n,zeros)[invalid]>=1)):
                            if not global_neighbor_check(rounded):globally_rejected=True;break
                            result.update(status='integer_native_zero_basis_REQUIRES_global_gap_proof',coefficients=list(map(int,rounded)),
                                          basis_coordinates=list(map(int,coordinates)),maxQ=int(np.max(abs(rounded))),
                                          integer_candidate_method='verified_Babai_after_near_domain_LP')
                            save();return result
                    if globally_rejected:save();continue
                    integer_mode=True
                    if integer_physical:
                        # Complete rational B permits rational coordinates
                        # for an integral native QUBO. Do NOT restrict these
                        # coordinates to a possibly unsaturated sublattice.
                        native_integer=model.addMVar(d,lb=-cap,ub=cap,vtype=gp.GRB.INTEGER)
                        model.addConstr(native_integer==B.T.astype(float)@z[:k]);native_integer.Start=np.rint(q);z.Start=point
                        result['integer_MIP_uses_native_coefficients_not_basis_coordinates']=True
                    else:
                        z[:k].VType=gp.GRB.INTEGER
                        model.addConstr(z[:k]>=-10000);model.addConstr(z[:k]<=10000);z.Start=np.rint(point)
                    model.addConstr(z[-1]<=cap);model.Params.MIPFocus=1;model.Params.SolutionLimit=1
                    save();continue
                coordinates=np.rint(point[:k]).astype(np.int64)if native_integer is None else None
                exact=coordinates@B if native_integer is None else np.rint(native_integer.X).astype(np.int64)
                if np.max(abs(exact))>cap or np.any(wrong.astype(np.int64)@exact<1)or np.any(Z.astype(np.int64)@exact):raise ValueError('integer zero-basis point failed exact graph')
                if np.any(near_energies(exact,n,zeros)[invalid]<1):raise ValueError('integer near-domain gap failed')
                if not global_neighbor_check(exact):save();continue
                result.update(status='integer_native_zero_basis_REQUIRES_global_gap_proof',coefficients=list(map(int,exact)),
                              basis_coordinates=list(map(int,coordinates))if coordinates is not None else None,maxQ=int(np.max(abs(exact))))
                save();break
            # Add distinct constraints from different flip windows,not128
            # aliases of the globally worst row. Keep global worst points
            # as well as two worst violations from each1/2-bit window.
            global_worst=violated[np.argsort(energies.ravel()[violated])[:512]]
            diverse=list(map(int,global_worst))
            for block in range(len(energies)):
                local=np.flatnonzero(invalid[block]&(energies[block]<1-1e-7))
                if len(local):
                    best_local=local[np.argsort(energies[block,local])[:2]]
                    diverse.extend(block*len(zeros)+int(i)for i in best_local)
            ordered=sorted(set(diverse),key=lambda i:energies.ravel()[i]);new=[]
            for index in ordered:
                word=int(W.ravel()[index])
                if word in known:continue
                new.append(word)
            if not new:save();break
            _,features_new=features(np.asarray(new,dtype=np.uint64),n);rows=features_new.astype(np.int64)@B.T
            added=0
            for word,row in select_distinct_rows(new,rows,known,seen_rows,maximum=maximum_new_cuts):
                if word in zero_set:raise ValueError('a valid zero was incorrectly excluded')
                # Integer feature products compute every row exactly;the
                # independent auditor reconstructs all monomials separately.
                result['near_invalid_cuts'].append(dict(word=word,basis_energies=list(map(int,row))))
                constraints.append(model.addConstr(np.asarray(row,dtype=float)@z[:k]>=1))
                added+=1
            entry['new_cuts']=added;entry['new_words_before_row_dedup']=len(new);save()
            if not added:break
    save();return result


def run(source,carry,lattice,gauge,output,seconds=110,cap=64,resume=None,global_radius=0):
    import gurobipy as gp
    from fpylll import IntegerMatrix,LLL
    started=time.monotonic();old=json.loads(lattice.read_text());repair=json.loads(gauge.read_text());known=json.loads(carry.read_text())
    if output.exists()or not 20<=seconds<=150:raise ValueError('fresh bounded native zero-basis solve required')
    if old['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or old['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest():raise ValueError('lattice source binding changed')
    if repair['candidate_portfolio_sha256']!=hashlib.sha256(lattice.read_bytes()).hexdigest():raise ValueError('parent gauge belongs to another conditional candidate')
    query=old['queries'][0];q=query['coefficients'];d=len(q);support=old['support'];rows=[]
    for small in old['basis']:
        row=[0]*d
        for i,v in zip(support,small):row[i]=v
        rows.append(row)
    rows.extend(repair['queries'][0]['component_coefficients']);rows.append(q)
    # Every input row is verified against complete zeros below. Dependent
    # rows are harmless;LLL drops zero rows. No lattice-index claim is made.
    previous=None
    if resume:
        previous=json.loads(resume.read_text())
        for key,path in(('source_problem_sha256',source),('carry_sha256',carry),('lattice_sha256',lattice),('component_gauge_sha256',gauge)):
            if previous[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('resume belongs to another native basis')
        B=np.asarray(previous['basis'],dtype=np.int64)
    else:
        matrix=IntegerMatrix.from_matrix(rows);LLL.reduction(matrix,delta=.75,method='proved')
        B=np.asarray([[int(matrix[i,j])for j in range(d)]for i in range(matrix.nrows)if any(matrix[i,j]for j in range(d))],dtype=np.int64)
    with np.load(source,allow_pickle=False)as f:A=f['A'];truth=f['old'];teacher=f['teacher_forms']
    if not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)or not np.array_equal(A@teacher.T//2,truth):raise ValueError('teacher changed')
    kept=query['retained_input_axes'];phase=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    h=np.bitwise_xor.reduce(truth[:,query['pair']],axis=1)^(A@phase%2);inputs=np.column_stack([A[:,1:],truth[:,kept]])
    n=inputs.shape[1]+1;zeros=[];bad=[]
    for values,t in zip(inputs,h):
        prefix=sum(int(v)<<i for i,v in enumerate(values));zeros.append(prefix|(int(t)<<(n-1)));bad.append(prefix|((1-int(t))<<(n-1)))
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve(env,B,n,zeros,bad,cap,output,seconds=max(1,seconds-(time.monotonic()-started)),
                     initial_cuts=previous['near_invalid_cuts']if previous else None,global_radius=global_radius)
    result.update(format='cryptoqubo.joint-native-zero-basis.v1',source_problem_sha256=old['source_problem_sha256'],
                  carry_sha256=old['carry_sha256'],lattice_sha256=hashlib.sha256(lattice.read_bytes()).hexdigest(),
                  component_gauge_sha256=hashlib.sha256(gauge.read_bytes()).hexdigest(),source_query=old['source_query'],
                  integer_sublattice_only_NOT_full_kernel=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
                  seconds=time.monotonic()-started)
    if resume:result['resumed_from_sha256']=hashlib.sha256(resume.read_bytes()).hexdigest()
    atomic_json(output,result);print(result['status'],'basis',len(B),'maxQ',result.get('maxQ'),'cuts',len(result['near_invalid_cuts']),flush=True);return result


def control(output):
    import gurobipy as gp
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        good=solve(env,np.asarray([P,Q]),3,[0,3],[4,7],8,output.with_suffix('.positive.json'),seconds=8)
        bad=solve(env,np.asarray([P,Q]),3,[0,3],[4,7],7,output.with_suffix('.negative.json'),seconds=8)
    if good.get('maxQ')!=8 or not bad.get('farkas'):raise ValueError('joint zero-basis controls failed')
    atomic_json(output,dict(status='joint_native_zero_basis_controls_passed',positive=good['status'],negative=bad['status']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','lattice','gauge'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=110);p.add_argument('--cap',type=int,default=64);p.add_argument('--control',action='store_true')
    p.add_argument('--resume',type=Path)
    p.add_argument('--global-radius',type=int,choices=(0,3,4),default=0)
    a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.source,a.carry,a.lattice,a.gauge)):run(a.source,a.carry,a.lattice,a.gauge,a.output,a.seconds,a.cap,a.resume,a.global_radius)
    else:p.error('actual source, lattice, and component repair bindings required')
