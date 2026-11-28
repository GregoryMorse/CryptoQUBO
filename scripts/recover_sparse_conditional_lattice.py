"""Sparse-support integer-zero-lattice recovery of a conditional carry cell.

The LP and exact incumbent support union bounds the coefficient dimension.
LLL embedding proposes integral zero relations;each relation is checked on
ALL original good rows. No saturation/full integer-kernel claim is made.
Babai/basis MIP candidates must pass the complete conditional graph,then a
separate native global positivity/COPY/decoder proof before cache admission.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_conditional_scalar_charts import graph_matrix,exact_graph,conditional_lower_bound
from scripts.search_all_retained_count import published_teacher_forms
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_rows_mod_prime(matrix,prime=1000003):
    """Exact modular independence only;not an unverified rational rank claim."""
    raw=np.asarray(matrix,dtype=np.int64);A=raw.copy()%prime;order=np.arange(len(A));rank=0
    for j in range(A.shape[1]):
        found=np.flatnonzero(A[rank:,j])
        if not len(found):continue
        pivot=rank+int(found[0]);A[[rank,pivot]]=A[[pivot,rank]];order[[rank,pivot]]=order[[pivot,rank]]
        A[rank,j:]=A[rank,j:]*pow(int(A[rank,j]),-1,prime)%prime
        active=np.flatnonzero(A[rank+1:,j])+rank+1
        if len(active):A[active,j:]=(A[active,j:]-A[active,j,None]*A[rank,j:])%prime
        rank+=1
        if rank==min(A.shape):break
    return list(map(int,order[:rank]))


def embedded_relations(Z,incumbent,scale_power=32):
    from fpylll import IntegerMatrix,LLL
    selected=independent_rows_mod_prime(Z);small=Z[selected];d=Z.shape[1];scale=1<<scale_power
    if d>280 or len(Z)>4096 or np.max(abs(Z),initial=0)>1:raise ValueError('bounded small-entry sparse embedding required')
    matrix=IntegerMatrix(d,d+len(selected))
    for i in range(d):
        matrix[i,i]=1
        for j in range(len(selected)):matrix[i,d+j]=scale*int(small[j,i])
    LLL.reduction(matrix,delta=.75,method='proved')
    rows=[]
    for i in range(d):
        if all(matrix[i,d+j]==0 for j in range(len(selected))):rows.append([int(matrix[i,j])for j in range(d)])
    rows.append(list(map(int,incumbent)))
    reduced=IntegerMatrix.from_matrix(rows);LLL.reduction(reduced,delta=.75,method='proved')
    B=np.asarray([[int(reduced[i,j])for j in range(d)]for i in range(reduced.nrows)if any(reduced[i,j]for j in range(d))],dtype=np.int64)
    if not len(B)or np.max(abs(B),initial=0)>10**7 or np.any(Z.astype(np.int64)@B.T):raise ValueError('proposed integer relations fail full source zero equations or height guard')
    independent=independent_rows_mod_prime(B)
    if len(independent)!=len(B):raise ValueError('reduced relation rows not proved independent')
    return B,dict(embedding_scale=scale,modular_independent_zero_rows=selected,
                  modular_zero_rank_lower_bound=len(selected),integral_relations=len(B),
                  exact_full_zero_annihilation=True,relation_rows_independent_mod_prime=True,
                  full_rational_kernel_dimension_proved=(len(B)+len(selected)==d),
                  full_integer_lattice_saturation_NOT_claimed=True)


def nearest(B,target):
    orthogonal,triangular=np.linalg.qr(B.astype(float).T,mode='reduced');projected=orthogonal.T@target
    coordinates=np.zeros(len(B),dtype=np.int64)
    for i in range(len(B)-1,-1,-1):
        if abs(triangular[i,i])<1e-10:raise ValueError('numerically singular lattice geometry')
        coordinates[i]=round((projected[i]-triangular[i,i+1:]@coordinates[i+1:])/triangular[i,i])
    if np.max(abs(coordinates),initial=0)>10**7:raise ValueError('bounded Babai coordinate guard')
    return coordinates@B,coordinates


def run(source,carry,candidate,relaxation,output,seconds=120):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if output.exists()or not 20<=seconds<=150:raise ValueError('fresh bounded sparse lattice recovery required')
    before=json.loads(candidate.read_text());continuous=json.loads(relaxation.read_text());known=json.loads(carry.read_text())
    for saved in(before,continuous):
        if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
                or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('source binding changed')
    prior=[q for q in before['queries']if q.get('coefficients')]
    if len(prior)!=1 or len(continuous['queries'])!=1:raise ValueError('one exact chart and one same-chart LP point required')
    old=prior[0];lp=continuous['queries'][0]
    if any(old[k]!=lp[k]for k in('pair','phase_mask','retained_input_axes')):raise ValueError('LP phase differs from exact incumbent')
    with np.load(source,allow_pickle=False)as f:A=f['A'];truth=f['old'];teacher=f['teacher_forms']
    if not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)or not np.array_equal(A@teacher.T//2,truth):raise ValueError('teacher differs')
    kept=old['retained_input_axes'];phi=np.asarray([old['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    target=np.bitwise_xor.reduce(truth[:,old['pair']],axis=1)^(A@phi%2)
    inputs=np.column_stack([A[:,1:],truth[:,kept]])if kept else A[:,1:]
    X,good,bad,rhs=graph_matrix(inputs,target);initial=np.asarray(old['coefficients'],dtype=np.int64);point=np.asarray(lp['numeric_coefficients'])
    if not exact_graph(tuple(map(int,initial)),X,good,bad):raise ValueError('incumbent does not satisfy complete conditional graph')
    support=sorted(set(map(int,np.flatnonzero(initial)))|set(map(int,np.flatnonzero(abs(point)>1e-7))))
    Z=X[good][:,support].astype(np.int64);small=initial[support]
    report=dict(format='cryptoqubo.sparse-conditional-zero-lattice.v1',status='building_bounded_integer_relations',
                source_problem_sha256=before['source_problem_sha256'],carry_sha256=before['carry_sha256'],
                source_candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
                relaxation_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),
                support=support,support_size=len(support),full_coefficients=len(initial),
                source_query={k:old[k]for k in('pair','phase_mask','retained_input_axes')},
                basis_complete_integer_lattice_NOT_claimed=True,attempts=[],queries=[],
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();B,proof=embedded_relations(Z,small);report.update(status='exact_relations_ready',basis=B.tolist(),basis_proof=proof);save()
    matrix=X[:,support].astype(np.int64);design=matrix@B.T
    if np.max(abs(design),initial=0)>10**9:raise ValueError('unsafe integer lattice graph design')
    winner=None;best=(max(map(abs,initial)),sum(initial!=0),sum(map(abs,initial)));hints=None
    def accept(v):
        nonlocal best,winner
        full=np.zeros(len(initial),dtype=np.int64);full[support]=v
        quality=(int(np.max(abs(full))),int(np.sum(full!=0)),int(np.sum(abs(full))))
        if quality>=best or not exact_graph(tuple(map(int,full)),X,good,bad):return False
        best=quality;winner=tuple(map(int,full));return True
    for scale in(1,1.25,1.5,2,3,4,6,8,12,16):
        if time.monotonic()>=deadline:break
        vector,coordinates=nearest(B,scale*point[support]);hints=coordinates
        accepted=accept(vector);report['attempts'].append(dict(kind='Babai',scale=scale,maxQ=int(np.max(abs(vector))),accepted=accepted));save()
    if time.monotonic()+5<deadline and best[0]>64 and len(B)<=160:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('conditional_sparse_lattice_cap64',env=env)as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.SolutionLimit=1
                z=model.addMVar(len(B),lb=-10000,ub=10000,vtype=gp.GRB.INTEGER)
                model.addConstr(B.T.astype(float)@z<=64);model.addConstr(B.T.astype(float)@z>=-64)
                model.addConstr(design.astype(float)@z>=rhs);model.setObjective(0)
                if hints is not None:z.Start=np.asarray(hints,dtype=float)
                model.Params.TimeLimit=max(.01,deadline-time.monotonic()-2);model.optimize()
                step=dict(kind='basis_MIP',solver_status=int(model.Status),solutions=int(model.SolCount),coefficient_cap=64,coordinate_radius=10000)
                if model.SolCount:
                    coordinates=np.rint(z.X).astype(np.int64);vector=coordinates@B
                    if np.max(abs(vector))>64 or np.any(Z@vector):raise ValueError('basis MIP failed exact zero or coefficient audit')
                    step['accepted']=accept(vector)
                report['attempts'].append(step)
    if winner is not None:
        lower=conditional_lower_bound(winner);query=dict(old,coefficients=list(winner),coefficient_max=best[0],
              nonzero_coefficients=best[1],global_Boolean_energy_lower_bound=lower,sufficient_gap_one_parent_multiplier=1-lower,
              status='integer_conditional_scalar_graph_REQUIRES_native_proof')
        report.update(status='improved_integer_conditional_graph_REQUIRES_native_compilation',queries=[query],best_conditional_score=best)
    else:report['status']='bounded_sparse_sublattice_no_improvement_NOT_infeasibility'
    save();print(report['status'],'support',len(support),'basis',len(B),'best',best,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidate','relaxation','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);a=p.parse_args();run(a.source,a.carry,a.candidate,a.relaxation,a.output,a.seconds)
