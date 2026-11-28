"""Signed independent parent-component gauges with exact radius-two cuts.

Adding any integer combination of known parent-zero penalties preserves the
conditional graph. Unlike a uniform multiplier,individual coefficients may
cancel. Full global positivity is NOT inferred from radius-two feasibility.
Exact Farkas proofs can exclude a coefficient cap within this FIXED gauge
space,not other quadratic interpolants or charts.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import adjacent_root_penalty
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.profile_conditional_parent_ratio import split,evaluate
from scripts.search_all_retained_count import published_teacher_forms
from scripts.polish_streaming_fixed_leaf import atomic_json


def neighborhood(components,Q,n,zeros):
    m=len(zeros);axes=[(i,)for i in range(n)]+list(combinations(range(n),2))
    if m>4096 or n>44 or len(components)>24:raise ValueError('bounded gauge neighborhood required')
    bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    if any(evaluate(c,w,n)for c in components for w in zeros)or any(evaluate(Q,w,n)for w in zeros):raise ValueError('gauge components do not vanish at complete good zero graph')
    matrices=[];gradients=[]
    for c in components:
        linear,matrix=split(c,n);matrices.append(matrix);gradients.append(sign*(linear+bits@matrix))
    gradients=np.stack(gradients,axis=2);matrices=np.stack(matrices,axis=2)
    qlinear,qmatrix=split(Q,n);qgrad=sign*(qlinear+bits@qmatrix)
    D=np.empty((len(axes)*m,len(components)),dtype=np.int32);energies=np.empty(len(axes)*m,dtype=np.int32)
    for a,flips in enumerate(axes):
        i=flips[0];p=gradients[:,i,:].copy();q=qgrad[:,i].copy()
        if len(flips)==2:
            j=flips[1];p+=gradients[:,j,:]+matrices[i,j,:]*sign[:,i,None]*sign[:,j,None]
            q+=qgrad[:,j]+qmatrix[i,j]*sign[:,i]*sign[:,j]
        if np.any(abs(p)>=1<<30)or np.any(abs(q)>=1<<30)or np.any(p<0):raise ValueError('unsafe or negative component energy')
        D[a*m:(a+1)*m]=p;energies[a*m:(a+1)*m]=q
    off=D.sum(axis=1,dtype=np.int64)>0
    if np.any(energies[~off]<0):raise ValueError('conditional graph violated at a parent zero')
    return D,energies,off,axes


def solve(env,components,Q,n,zeros,cap,seconds=45):
    import gurobipy as gp
    started=time.monotonic();D,energy,off,axes=neighborhood(components,Q,n,zeros)
    C=np.asarray(components,dtype=np.int64);k=len(components);dimension=len(Q)
    F=np.vstack([np.column_stack([-C.T,np.ones(dimension,dtype=np.int64)]),
                 np.column_stack([C.T,np.ones(dimension,dtype=np.int64)]),np.r_[np.zeros(k,dtype=np.int64),1]])
    rhs=np.r_[np.asarray(Q,dtype=np.int64),-np.asarray(Q,dtype=np.int64),0]
    result=dict(status='component_gauge_unresolved_NOT_infeasibility',coefficient_cap=cap,
                signed_free_component_multipliers=True,component_count=k,exact_neighbor_cuts=[],iterations=[],
                global_positivity_NOT_proved=True,source_conditional_coefficients=list(Q))
    Dfloat=D.astype(float);kept={};constraints=[];integer_mode=False
    with gp.Model('conditional_component_gauge_norm',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
        z=model.addMVar(k+1,lb=-gp.GRB.INFINITY);base=model.addConstr(F.astype(float)@z>=rhs)
        model.setObjective(z[-1]);cap_constraint=None
        for iteration in range(80):
            if time.monotonic()-started>=seconds:break
            model.Params.TimeLimit=min(3,max(.01,seconds-(time.monotonic()-started)));model.optimize()
            item=dict(iteration=iteration,solver_status=int(model.Status),integer_mode=integer_mode)
            if not model.SolCount:
                result['iterations'].append(item);break
            point=np.asarray(z.X);item['norm']=float(point[-1]);result['iterations'].append(item)
            if not integer_mode and model.Status==gp.GRB.OPTIMAL and point[-1]>cap+1e-7:
                cap_constraint=model.addConstr(-z[-1]>=-cap);model.setObjective(0);model.optimize()
                if model.Status==gp.GRB.INFEASIBLE:
                    rows=[F,*[np.asarray(c['component_energies']+[0],dtype=np.int64)[None,:]for c in result['exact_neighbor_cuts']],np.r_[np.zeros(k,dtype=np.int64),-1][None,:]]
                    bounds=np.r_[rhs,*[c['required_energy']for c in result['exact_neighbor_cuts']],-cap]
                    ray=np.r_[np.asarray(base.FarkasDual),*[float(c.FarkasDual)for c in constraints],float(cap_constraint.FarkasDual)]
                    full=np.vstack(rows);proof=compact_farkas(full,bounds,len(full),ray)
                    result.update(status='exact_fixed_component_gauge_cap_infeasible'if proof else'numerical_component_gauge_cap_infeasibility_NOT_exact',farkas=proof)
                break
            values=Dfloat@point[:k]+energy
            violated=np.flatnonzero(off&(values<1-1e-7))
            if not len(violated):
                if not integer_mode:
                    integer_mode=True;z[:k].VType=gp.GRB.INTEGER;z.Start=np.rint(point)
                    cap_constraint=model.addConstr(-z[-1]>=-cap)
                    continue
                multipliers=list(map(int,np.rint(point[:k])))
                exact=D.astype(np.int64)@np.asarray(multipliers,dtype=np.int64)+energy
                if np.any(exact[off]<1):raise ValueError('integer repair failed exhaustive radius-two audit')
                total=[q+sum(a*c[j]for a,c in zip(multipliers,components))for j,q in enumerate(Q)]
                result.update(status='integer_radius_two_component_gauge_REQUIRES_full_global_proof',
                              component_multipliers=multipliers,coefficients=total,maxQ=max(map(abs,total)))
                break
            worst=violated[np.argsort(values[violated])[:128]];added=0
            for index in worst:
                row=list(map(int,D[index]));need=1-int(energy[index]);key=tuple(row)
                if key in kept and kept[key]>=need:continue
                kept[key]=need;source=int(index)%len(zeros);flips=axes[int(index)//len(zeros)];word=int(zeros[source])
                for axis in flips:word^=1<<axis
                replay=[evaluate(c,word,n)for c in components];q=evaluate(Q,word,n)
                if replay!=row or 1-q!=need:raise ValueError('neighbor cut failed independent scalar replay')
                result['exact_neighbor_cuts'].append(dict(word=word,source_zero=int(zeros[source]),flipped_axes=list(flips),
                    component_energies=row,conditional_energy=q,required_energy=need))
                constraints.append(model.addConstr(np.asarray(row,dtype=float)@z[:k]>=need));added+=1
            item['new_cuts']=added
            if not added:break
    result['seconds']=time.monotonic()-started;return result


def run(source,carry,candidates,reference,parent_carry,ratio,output,seconds=100,cap=64):
    import gurobipy as gp
    started=time.monotonic()
    if output.exists()or not 1<=seconds<=120:raise ValueError('fresh bounded gauge portfolio required')
    saved=json.loads(candidates.read_text());known=json.loads(carry.read_text());parent=json.loads(parent_carry.read_text());ref=json.loads(reference.read_text());baseline=json.loads(ratio.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()
            or known['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or known['parent_carry_sha256']!=hashlib.sha256(parent_carry.read_bytes()).hexdigest()):raise ValueError('source or component binding changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    if not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)or not np.array_equal(A@teacher.T//2,old):raise ValueError('teacher changed')
    result=dict(format='cryptoqubo.conditional-component-gauge-portfolio.v1',status='component_gauge_portfolio_complete_NOT_global_QUBO_decision',
                source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'],
                candidate_portfolio_sha256=hashlib.sha256(candidates.read_bytes()).hexdigest(),
                reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),parent_carry_sha256=hashlib.sha256(parent_carry.read_bytes()).hexdigest(),
                ratio_sha256=hashlib.sha256(ratio.read_bytes()).hexdigest(),queries=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for query in saved['queries']:
            if not query.get('coefficients')or time.monotonic()-started>=seconds:continue
            kept=query['retained_input_axes'];n=A.shape[1]-1+len(kept)+1;Q=tuple(query['coefficients']);components=[]
            field=[Q[n-1]]+[v for(i,j),v in zip(combinations(range(n),2),Q[n:-1])if j==n-1]
            if max(map(abs,field))>cap:continue
            components.append(restrict_coefficients(tuple(ref['core_coefficients']),tuple((i,0,1)for i in range(ref['case']['width'])),n))
            for j,cell in enumerate(parent['cells']):
                c=sum(v[0]for v in cell['forms']);row=[sum(v[1][i]for v in cell['forms'])for i in range(len(cell['forms'][0][1]))]+[0]*(n-len(cell['forms'][0][1]));row[26+j]-=2
                components.append(adjacent_root_penalty(c,row))
            for j,index in enumerate(kept):
                c=int(teacher[index,0]);row=[*map(int,teacher[index,1:]),*([0]*(len(kept)+1))];row[A.shape[1]-1+j]-=2
                components.append(adjacent_root_penalty(c,row))
            if tuple(sum(v)for v in zip(*components))!=tuple(baseline['parent_coefficients']):raise ValueError('component sum differs from independently composed native parent')
            phi=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
            h=np.bitwise_xor.reduce(old[:,query['pair']],axis=1)^(A@phi%2)
            words=[sum(int(b)<<i for i,b in enumerate((*a,*o,int(t))))for a,o,t in zip(A[:,1:],old[:,kept],h)]
            r=solve(env,components,Q,n,words,cap,min(45,max(.01,seconds-(time.monotonic()-started))))
            r.update(pair=query['pair'],phase_mask=query['phase_mask'],component_coefficients=[list(c)for c in components])
            result['queries'].append(r);atomic_json(output,result)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print([(q['phase_mask'],q['status'],q.get('maxQ'),len(q['exact_neighbor_cuts']))for q in result['queries']],flush=True)
    return result


def control(output):
    import gurobipy as gp
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        positive=solve(env,[P],Q,3,[0,3],8,8);negative=solve(env,[P],Q,3,[0,3],7,8)
    if positive.get('maxQ')!=8 or not negative.get('farkas'):raise ValueError('component-gauge controls failed')
    atomic_json(output,dict(status='exact_component_gauge_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidates','reference','parent-carry','ratio'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=100);p.add_argument('--cap',type=int,default=64);p.add_argument('--control',action='store_true')
    a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.source,a.carry,a.candidates,a.reference,a.parent_carry,a.ratio)):run(a.source,a.carry,a.candidates,a.reference,a.parent_carry,a.ratio,a.output,a.seconds,a.cap)
    else:p.error('complete actual source/component bindings required')
