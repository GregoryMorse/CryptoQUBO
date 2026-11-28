"""Re-synthesize a complete fixed-teacher cell, with a global domain proof.

Unlike repair_carry_with_domain_cone, no output-dependent coefficient is
fixed. Seek Q-1-eta*(P-1)=sum(alpha*atom), alpha,eta>=0. The verified
integer parent P is nonnegative on its entire cube and vanishes exactly
on the input-care set. Thus the identity implies Q>=1 off that set.
Teacher equalities and separated care/output inequalities finish the
zero-set proof. Numerical feasibility is NOT an exact construction.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.repair_carry_with_domain_cone import literal_atom_columns,termwise_atom_seed,verify_care_cell
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def run(reference,parent_carry,parent_proof,source,conditional,output,*,seconds=90):
    import gurobipy as gp
    from scipy.sparse import csr_matrix,hstack,eye
    if not 10<=seconds<=120:raise ValueError('bounded 10..120 second test required')
    started=time.monotonic();deadline=started+seconds
    fresh=prepare(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))
    base=fresh['source_base'];data=json.loads(source.read_text());saved=json.loads(conditional.read_text());index=saved['case_index']
    if(saved.get('status')!='verified_exact_integer_conditional_carry_NOT_leaf'
            or saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or composed_base_identity(data['parent_case'])!=composed_base_identity(base)):
        raise ValueError('source-bound independently replayed parent and exact conditional cell required')
    oracle=CareOutputOracle(data,index);raw=saved['integer_cell']['coefficients'];verify_care_cell(oracle,raw)
    C=np.asarray(raw,dtype=np.int64);n=oracle.width;nf=oracle.nf
    P=np.asarray(restrict_coefficients(base['seed'],tuple((i,0,1)for i in range(base['width'])),n),dtype=np.int64)
    T,descriptors,lookup=literal_atom_columns(n);na=T.shape[1];e=np.zeros(nf,dtype=np.int64);e[-1]=1
    A=hstack((T,-eye(nf,dtype=np.int64,format='csr'),csr_matrix((P-e)[:,None]),csr_matrix((nf,1))),format='csr')
    record,teacher,target=care_geometry(data,index);balanced=balance_promoted_top_phase(base,tuple(record['phase']),data['outputs'])
    adjustment=e.copy();decoder=balanced['normalized_decoder']
    for i,(a,b)in enumerate(zip(decoder['left_weights'],decoder['right_weights'])):
        if a and b:adjustment[i]+=1
    lam,alpha=termwise_atom_seed(raw,n,lookup,na);seed_q=lam*P+C
    seed_radius=max(2,int(np.max(np.abs(seed_q+adjustment))))
    seed=np.concatenate((alpha,seed_q,np.asarray([lam,seed_radius],dtype=np.int64)))
    if np.any(A@seed+e):raise ValueError('known feasible global domain-cone coefficient identity failed')
    verify_care_cell(oracle,list(map(int,seed_q)))
    report=dict(format='cryptoqubo.joint-global-domain-cone-carry.v1',status='exact_baseline_feasible_search_pending',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),conditional_sha256=hashlib.sha256(conditional.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),case_index=index,
        variables=balanced['child_disjoint_ports'],inputs=data['inputs'],outputs=data['outputs'],atom_count=na,
        no_output_dependent_coefficients_fixed=True,exact_seed_physical_maxQ=seed_radius,trace=[],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();_,Z=features(sorted(teacher),n);Z=csr_matrix(Z.astype(float))
    initial=sorted({w^(1<<(data['inputs']+j))for w in teacher for j in range(data['outputs'])});seen=set(initial)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('joint_global_carry_with_domain_cone',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.Method=0;model.Params.NumericFocus=2
            model.Params.LPWarmStart=2
            model.Params.SoftMemLimit=4;model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            lb=np.concatenate((np.zeros(na),np.full(nf,-gp.GRB.INFINITY),np.asarray([0.,2.])))
            ub=np.full(len(lb),gp.GRB.INFINITY);ub[-1]=seed_radius;v=model.addMVar(len(lb),lb=lb,ub=ub)
            model.addMConstr(A.astype(float),v,gp.GRB.EQUAL,-e.astype(float))
            zeros=hstack((csr_matrix((Z.shape[0],na)),Z,csr_matrix((Z.shape[0],2))),format='csr')
            model.addMConstr(zeros,v,gp.GRB.EQUAL,np.zeros(Z.shape[0]))
            q=v[na:na+nf];model.addConstr(q+adjustment<=v[-1]);model.addConstr(q+adjustment>=-v[-1]);model.setObjective(v[-1])
            def add_words(words):
                _,F=features(words,n);matrix=hstack((csr_matrix((len(words),na)),csr_matrix(F.astype(float)),csr_matrix((len(words),2))),format='csr')
                rhs=np.asarray([int((w>>data['inputs']).bit_count()%2!=target[w&((1<<data['inputs'])-1)])for w in words])
                model.addMConstr(matrix,v,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            add_words(initial)
            model.update();v.PStart=seed.astype(float)
            report['exact_feasible_primal_seed_supplied_to_simplex']=True
            for iteration in range(12):
                remaining=deadline-time.monotonic()
                if remaining<3:report['status']='deadline_NOT_infeasibility';break
                model.Params.TimeLimit=max(1,min(65,remaining-1));model.optimize()
                row=dict(iteration=iteration,cuts=len(seen),solver_status=int(model.Status),solutions=int(model.SolCount))
                report['trace'].append(row)
                if not model.SolCount:report['status']='no_numeric_incumbent_NOT_infeasibility';save();break
                point=v.X.copy();numeric_q=point[na:na+nf];row['physical_radius']=float(point[-1]);row['domain_multiplier']=float(point[-2])
                separated=oracle.scan(numeric_q,deadline=deadline,maximum_cuts=512)
                row['separation']={k:a for k,a in separated.items()if k!='cuts'};save()
                if not separated['complete']:report['status']='unfinished_care_scan_NOT_feasible';break
                if not separated['cuts']:
                    report.update(status='numeric_full_care_and_domain_cone_feasible_NOT_exact',numeric_native_coefficients=numeric_q.tolist(),
                        numeric_physical_radius=float(point[-1]),numeric_domain_multiplier=float(point[-2]),
                        numeric_atom_weights=[(i,float(a))for i,a in enumerate(point[:na])if abs(a)>1e-8])
                    for D in(1,2,3,4,5,6,8,10,12,16,24,32,48,64,96,128,256,512,1024):
                        rounded=np.rint(point*D).astype(np.int64)
                        if np.any(rounded[:na]<0)or rounded[-2]<0 or sum(abs(int(a))for a in rounded)>=2**50:continue
                        if np.any(A@rounded+D*e):continue
                        integer_q=list(map(int,rounded[na:na+nf]))
                        try:energy=verify_care_cell(oracle,integer_q)
                        except ValueError:continue
                        report.update(status='verified_integer_global_domain_cone_carry_REQUIRES_leaf_export',
                            exact_gap=D,integer_native_coefficients=integer_q,exact_domain_multiplier=int(rounded[-2]),
                            exact_atom_weights=[(descriptors[i],int(a))for i,a in enumerate(rounded[:na])if a],
                            physical_maxQ=max(2,int(np.max(np.abs(np.asarray(integer_q)+adjustment)))),
                            complete_care_assignments_checked=int(energy.size),global_off_parent_strict_gap_proved_by_coefficient_identity=True)
                        break
                    break
                added=[w for _,w in separated['cuts']if w not in seen]
                if not added:report['status']='numeric_residual_without_new_cut_NOT_feasible';break
                add_words(added);seen.update(added)
    report['final_cuts']=len(seen);save()
    print({k:report.get(k)for k in('status','variables','outputs','numeric_physical_radius','physical_maxQ','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','source','conditional','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.source,a.conditional,a.output,seconds=a.seconds)
