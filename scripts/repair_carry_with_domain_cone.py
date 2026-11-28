"""Repair a conditional carry by its parent-zero ideal and an exact cone.

Seek Q=parent+cell+K,where K(input)=0 on every parent-care word, and
Q-gap-eta*(parent-1)=sum(alpha*atom),eta,alpha>=0. Every atom is a
nonnegative literal-pair or triangle function on the ENTIRE Boolean cube.
On parent>0 the integer parent energy is>=1,so this identity proves a
strict gap without physically multiplying every parent coefficient.

The heavy-multiplier construction supplies an EXACT feasible incumbent.
Only an exact integer coefficient identity plus full care replay is a
global construction result;a numerical LP point is explicitly insufficient.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def verify_care_cell(oracle,coefficients):
    if any(type(a)is not int for a in coefficients):raise ValueError('literal exact integer cell coefficients required')
    energy=oracle.energies(coefficients,integer=True)
    if np.any(energy-oracle.rhs<0):raise ValueError('exact conditional care inequalities failed')
    codes={w&((1<<oracle.inputs)-1):w>>oracle.inputs for w in oracle.teacher}
    selected=np.asarray([codes[w]for w in oracle.words],dtype=np.int64)
    if np.any(energy[np.arange(len(oracle.words)),selected]):raise ValueError('every teacher must have exact zero energy')
    return energy


def literal_atom_columns(width):
    """Sparse exact quadratics,with all4or8local assignments checked."""
    from scipy.sparse import coo_matrix
    nf=width*(width+1)//2+1;position={ij:width+k for k,ij in enumerate(combinations(range(width),2))}
    descriptors=[];entries=[];pair_lookup={}
    def emit(kind,axes,pattern,values):
        index=len(descriptors);descriptors.append((kind,axes,pattern));entries.append(values);return index
    for i,j in combinations(range(width),2):
        p=position[i,j]
        for pattern,values in enumerate(({nf-1:1,i:-1,j:-1,p:1},{j:1,p:-1},{i:1,p:-1},{p:1})):
            pair_lookup[i,j,pattern]=emit('pair',(i,j),pattern,values)
    for i,j,k in combinations(range(width),3):
        a,b,c=position[i,j],position[i,k],position[j,k]
        for pattern,values in enumerate(({nf-1:1,i:-1,j:-1,k:-1,a:1,b:1,c:1},{k:1,a:1,b:-1,c:-1},
                                         {j:1,a:-1,b:1,c:-1},{i:1,a:-1,b:-1,c:1})):
            emit('triangle',(i,j,k),pattern,values)
    rr=[];cc=[];vv=[]
    for col,values in enumerate(entries):
        for row,value in values.items():rr.append(row);cc.append(col);vv.append(value)
    return coo_matrix((vv,(rr,cc)),shape=(nf,len(entries)),dtype=np.int64).tocsr(),descriptors,pair_lookup


def termwise_atom_seed(q,width,pair_lookup,atom_count):
    """Exact decomposition of cell+lambda-1 by literal-pair indicators."""
    result=np.zeros(atom_count,dtype=np.int64);negative=sum(-v for v in q[:-1]if v<0)
    lower=q[-1]-negative;lam=max(1,1-lower)
    for i,value in enumerate(q[:width]):
        if not value:continue
        j=(i+1)%width;a,b=sorted((i,j))
        for pattern in range(4):
            bit=(pattern>>1&1)if i==a else(pattern&1)
            if bit==int(value>0):result[pair_lookup[a,b,pattern]]+=abs(value)
    for(i,j),value in zip(combinations(range(width),2),q[width:-1]):
        if value>0:result[pair_lookup[i,j,3]]+=value
        elif value<0:
            for pattern in(0,1,2):result[pair_lookup[i,j,pattern]]-=value
    residual=q[-1]+lam-1-negative
    for pattern in range(4):result[pair_lookup[0,1,pattern]]+=residual
    return lam,result


def run(reference,parent_carry,parent_proof,source,conditional,output,*,seconds=75):
    import gurobipy as gp
    from scipy.sparse import csr_matrix,coo_matrix,hstack
    started=time.monotonic();fresh=prepare(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))
    base=fresh['source_base'];data=json.loads(source.read_text());saved=json.loads(conditional.read_text());index=saved['case_index']
    if(saved.get('status')!='verified_exact_integer_conditional_carry_NOT_leaf'
            or saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or composed_base_identity(data['parent_case'])!=composed_base_identity(base)):
        raise ValueError('source-bound actual parent and exact conditional cell required')
    oracle=CareOutputOracle(data,index)
    raw=saved['integer_cell']['coefficients']
    verify_care_cell(oracle,raw)
    C=np.asarray(raw,dtype=np.int64);n=oracle.width;nf=oracle.nf
    P=np.asarray(restrict_coefficients(base['seed'],tuple((i,0,1)for i in range(base['width'])),n),dtype=np.int64);fixed=P+C
    T,descriptors,pair_lookup=literal_atom_columns(n);na=T.shape[1];input_indices=oracle.input_indices;nh=len(input_indices)
    U=coo_matrix((np.ones(nh,dtype=np.int64),(input_indices,np.arange(nh))),shape=(nf,nh)).tocsr()
    e=np.zeros(nf,dtype=np.int64);e[-1]=1
    A=hstack((T,-U,csr_matrix((P-e)[:,None]),csr_matrix((nf,1))),format='csr')
    lam,alpha=termwise_atom_seed(C.tolist(),n,pair_lookup,na);K=(lam-1)*P[input_indices]
    from scripts.synthesize_projected_rank_carry_cells import care_geometry
    record,_,_=care_geometry(data,index);phase=tuple(record['phase']);balanced=balance_promoted_top_phase(base,phase,data['outputs'])
    decoder=balanced['normalized_decoder'];adjustment=e.copy()
    for i,(a,b)in enumerate(zip(decoder['left_weights'],decoder['right_weights'])):
        if a and b:adjustment[i]+=1
    seed_q=fixed+U@K;seed_radius=max(2,int(np.max(np.abs(seed_q+adjustment))))
    seed=np.concatenate((alpha,K,np.asarray([lam,seed_radius],dtype=np.int64)))
    if np.any(A@seed-(fixed-e))or np.any(oracle.F@K):raise ValueError('analytic global repair incumbent failed exact coefficient/teacher identity')
    report=dict(format='cryptoqubo.parent-domain-cone-carry-repair.v1',status='exact_baseline_feasible_numeric_optimization_pending',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),conditional_sha256=hashlib.sha256(conditional.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),case_index=index,variables=balanced['child_disjoint_ports'],
        atom_count=na,atom_family='All nonnegative literal-pair indicators and antipodal triangle indicators',
        exact_seed_parent_multiplier=lam,exact_seed_physical_maxQ=seed_radius,exact_seed_identity_verified=True,
        physical_parent_uniform_amplification_NOT_required_by_model=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('parent_zero_ideal_and_global_domain_cone',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.Method=1;model.Params.SoftMemLimit=2.5;model.Params.NumericFocus=2
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.TimeLimit=max(1,seconds-(time.monotonic()-started))
            lb=np.concatenate((np.zeros(na),np.full(nh,-gp.GRB.INFINITY),np.asarray([0.,2.])))
            ub=np.full(len(lb),gp.GRB.INFINITY);ub[-1]=seed_radius
            v=model.addMVar(len(lb),lb=lb,ub=ub)
            model.addMConstr(A.astype(float),v,gp.GRB.EQUAL,(fixed-e).astype(float))
            teacher=hstack((csr_matrix((len(oracle.words),na)),csr_matrix(oracle.F),csr_matrix((len(oracle.words),2))),format='csr')
            model.addMConstr(teacher.astype(float),v,gp.GRB.EQUAL,np.zeros(len(oracle.words)))
            physical=fixed.astype(float)+adjustment.astype(float)+U.astype(float)@v[na:na+nh]
            model.addConstr(physical<=v[-1]);model.addConstr(physical>=-v[-1]);model.setObjective(v[-1]);model.optimize()
            report.update(solver_status=int(model.Status),solutions=int(model.SolCount))
            if model.SolCount:
                point=v.X.copy();numeric_q=fixed.astype(float)+U@point[na:na+nh]
                report.update(status='numeric_domain_cone_repair_NOT_exact',numeric_physical_radius=float(v.X[-1]),
                    numeric_native_coefficients=numeric_q.tolist(),numeric_input_zero_correction=point[na:na+nh].tolist(),
                    numeric_domain_multiplier=float(point[-2]),numeric_atom_weights=[(i,float(a))for i,a in enumerate(point[:na])if abs(a)>1e-8])
                for D in(1,2,3,4,5,6,8,10,12,16,24,32,48,64,96,128,256,512,1024):
                    rounded=np.rint(point*D).astype(np.int64)
                    if np.any(rounded[:na]<0)or rounded[-2]<0 or sum(abs(int(a))for a in rounded)>=2**50:continue
                    if np.any(A@rounded-D*(fixed-e))or np.any(oracle.F@rounded[na:na+nh]):continue
                    q=D*fixed+U@rounded[na:na+nh];E=verify_care_cell(oracle,list(map(int,q)))
                    report.update(status='verified_integer_global_domain_cone_repair_REQUIRES_leaf_export',
                        exact_gap=D,exact_domain_multiplier=int(rounded[-2]),
                        exact_atom_weights=[(descriptors[i],int(a))for i,a in enumerate(rounded[:na])if a],
                        integer_native_coefficients=q.tolist(),physical_maxQ=max(2,int(np.max(np.abs(q+adjustment)))),
                        global_off_parent_strict_gap_proved_by_coefficient_identity=True,complete_care_assignments_checked=int(E.size),
                        exact_input_zero_correction=rounded[na:na+nh].tolist(),
                        cell_record_metadata=dict(input_axes=tuple(range(data['inputs'])),outputs=data['outputs'],affine_phase=phase,
                            balance_top_phase=True,parity_by_live_pattern=tuple((w,int(t))for w,t in zip(oracle.words,oracle.rhs[:,0]))))
                    break
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report.get(k)for k in('status','atom_count','exact_seed_physical_maxQ','numeric_physical_radius','physical_maxQ','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','source','conditional','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=75);a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.source,a.conditional,a.output,seconds=a.seconds)
