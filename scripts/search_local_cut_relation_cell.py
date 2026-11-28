"""Jointly choose a small zero-field relation cell and its existing ports.

Cut energy E=sum c_ij*(z_i XOR z_j) is globally complement invariant. If at
most k ports are used, every cut has a representative of weight<=floor(k/2).
Thus all global low-weight words give COMPLETE nonnegativity constraints,
without a2^n truth table. A MIP chooses ports and real coefficients, then a
small fixed-port LP recovers an exact integer cell. No physical auxiliaries,
no inherited circuit topology, and no arbitrary Boolean truth-table search.
Bounded coefficient/node searches are NOT global infeasibility proofs.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import argparse,hashlib,json,math,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_port_root_master import load_case
from scripts.polish_streaming_fixed_leaf import atomic_json


def low_weight_words(width,maximum):
    return tuple(sum(1<<i for i in axes) for size in range(maximum+1) for axes in combinations(range(width),size))


def cut_features(words,width):
    words=np.asarray(words,dtype=np.uint64);bits=((words[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int8)
    return np.asarray([bits[:,i]^bits[:,j] for i,j in combinations(range(width),2)],dtype=np.int8).T


def cut_to_qubo(coefficients,width):
    if len(coefficients)!=width*(width-1)//2 or any(type(v) is not int for v in coefficients):raise ValueError('exact aligned integer cut coefficients required')
    linear=[0]*width
    for (i,j),v in zip(combinations(range(width),2),coefficients):linear[i]+=v;linear[j]+=v
    return tuple([*linear,*(-2*v for v in coefficients),0])


def exact_local_cell(gp,env,case,ports,pair,deadline):
    k=len(ports);edges=tuple(combinations(range(k),2));target=edges.index(tuple(sorted((ports.index(pair[0]),ports.index(pair[1])))))
    projected=tuple(sorted({sum((w>>i&1)<<j for j,i in enumerate(ports)) for w in case['selected']}))
    F=cut_features(range(1<<k),k).astype(np.int64);Z=F[list(projected)]
    with gp.Model('recover_exact_small_relation',env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
        model.Params.TimeLimit=max(.1,deadline-time.monotonic())
        c=model.addMVar(len(edges),lb=-gp.GRB.INFINITY);model.addConstr(c[target]==-1)
        model.addConstr(F.astype(float)@c>=0);model.addConstr(Z.astype(float)@c==0)
        absolute=model.addMVar(len(edges),lb=0);model.addConstr(absolute>=c);model.addConstr(absolute>=-c);model.setObjective(absolute.sum())
        model.optimize()
        if not model.SolCount:return None,dict(status=int(model.Status),ports=ports)
        for limit in (8,64,4096,1000000):
            rational=[Fraction(float(v)).limit_denominator(limit) for v in c.X];D=math.lcm(*(v.denominator for v in rational))
            integers=[int(v*D) for v in rational];divisor=math.gcd(*integers)
            if not divisor:continue
            integers=tuple(v//divisor for v in integers)
            if max(map(abs,integers))>10**6:continue
            energy=F@np.asarray(integers,dtype=np.int64)
            if integers[target]>=0 or np.any(energy<0) or np.any(energy[list(projected)]):continue
            q=cut_to_qubo(integers,k);zeros=tuple(map(int,np.flatnonzero(energy==0)))
            return dict(ports=ports,cut_coefficients=integers,coefficients=q,source_care_patterns=projected,
                local_zero_words=zeros,complete_integer_truth_table=tuple(map(int,energy)),
                nonzero_gap=min((int(v) for v in energy if v),default=None),maxQ=max(map(abs,q)),
                support=k,all_source_witnesses_zero=True,all_local_assignments_verified=1<<k,
                requested_global_pair=pair,requested_pair_Q_coefficient=-2*integers[target],
                physical_auxiliary_variables=0),dict(status=int(model.Status),rational_denominator=D)
        return None,dict(status='exact_rational_recovery_failed',ports=ports)


def run(reference,output,*,pair=(4,20),arity=7,cap=8,seconds=90):
    import gurobipy as gp
    if not 3<=arity<=9 or not 1<=cap<=16 or not 10<=seconds<=150:raise ValueError('finite sparse-cell search required')
    started=time.monotonic();deadline=started+seconds;case,q=load_case(reference);n=case['width'];edges=tuple(combinations(range(n),2));target=edges.index(pair)
    source=cut_features(case['selected'],n).astype(np.int64);words=low_weight_words(n,arity//2);F=cut_features(words,n).astype(np.int64)
    report=dict(format='cryptoqubo.exact-small-cut-relation-cell.v1',status='searching',case=case,
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),pair=pair,arity_cap=arity,coefficient_search_cap=cap,
        low_weight_global_assignments=len(words),low_weight_bound=arity//2,
        complete_nonnegativity_for_any_selected_at_most_k_ports=True,
        port_selectors_are_search_variables_NOT_physical_auxiliaries=True,physical_auxiliaries_added=0,
        public_catalog_mutated=False,global_infeasibility_or_uniform_compiler_claimed=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('select_local_nonroot_relation_ports',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            node=model.addMVar(n,vtype=gp.GRB.BINARY);model.addConstr(node.sum()<=arity);model.addConstr(node[pair[0]]==1);model.addConstr(node[pair[1]]==1)
            c=model.addMVar(len(edges),lb=-cap,ub=cap);model.addConstr(c[target]==-1)
            first=np.asarray([i for i,j in edges]);second=np.asarray([j for i,j in edges])
            model.addConstr(c<=cap*node[first]);model.addConstr(c>=-cap*node[first]);model.addConstr(c<=cap*node[second]);model.addConstr(c>=-cap*node[second])
            model.addConstr(source.astype(float)@c==0);model.addConstr(F.astype(float)@c>=0)
            absolute=model.addMVar(len(edges),lb=0);model.addConstr(absolute>=c);model.addConstr(absolute>=-c);model.setObjective(absolute.sum())
            # A graph-neighborhood hint, not a restriction or assumed cell.
            weights={i:0 for i in range(n)}
            for (i,j),v in zip(edges,q[n:-1]):
                if i in pair:weights[j]+=abs(v)
                if j in pair:weights[i]+=abs(v)
            suggested=set(pair)|set(sorted((i for i in range(n) if i not in pair),key=lambda i:(-weights[i],i))[:arity-2])
            node.VarHintVal=np.asarray([int(i in suggested) for i in range(n)],dtype=float)
            model.Params.TimeLimit=max(.1,deadline-time.monotonic()-5);model.optimize()
            report.update(solver_status=int(model.Status),solutions=int(model.SolCount),solver_seconds=float(model.Runtime))
            if model.SolCount:
                ports=tuple(i for i,v in enumerate(node.X) if v>.5);report.update(selected_ports=ports,numeric_cut_coefficients=c.X.tolist());save()
                cell,recovery=exact_local_cell(gp,env,case,ports,pair,deadline);report['local_recovery']=recovery
                if cell is not None:report.update(status='exact_new_nonnegative_local_relation_cell',cell=cell)
                else:report['status']='numeric_port_candidate_NOT_exact_cell'
            else:report['status']='solver_scoped_model_infeasible_NO_external_certificate' if model.Status==gp.GRB.INFEASIBLE else 'finite_cell_search_unresolved_NOT_infeasibility'
    save();print(dict(status=report['status'],arity=arity,ports=report.get('selected_ports'),maxQ=report.get('cell',{}).get('maxQ'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--pair',type=int,nargs=2,default=(4,20))
    p.add_argument('--arity',type=int,default=7);p.add_argument('--cap',type=int,default=8);p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.reference,a.output,pair=tuple(a.pair),arity=a.arity,cap=a.cap,seconds=a.seconds)
