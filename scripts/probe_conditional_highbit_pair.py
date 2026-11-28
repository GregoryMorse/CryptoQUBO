#!/usr/bin/env python3
"""Two high-bit coordinates instead of four, without fixing both cell shapes.

For each known AND/majority first state u, the second state is v=f XOR u.
First check its NECESSARY linear output-difference separator on every verified
parent input. Only survivors receive unrestricted conditional quadratic LPs.
Integer points are audited on the whole conditional domain. A conservative
nonnegative-parent multiplier then proves validity on the entire cube.
No coefficient cap precedes feasibility and no numerical negative is global
UNSAT. The program is finite, not an all-width recurrence.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features,rational_integer_candidate,score
from scripts.probe_majority_state_compression import GATES
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree


def candidates(columns):
    seen=set()
    full=(1<<2048)-1
    for size in (2,3):
        for nodes in itertools.combinations(range(20),size):
            a,b=(columns[i] for i in nodes[:2])
            column=a&b if size==2 else (a&b)|(a&columns[nodes[2]])|(b&columns[nodes[2]])
            # Output complement is an exact coordinate change on bothu/v.
            canonical=min(column,full^column)
            if canonical not in seen:
                seen.add(canonical)
                yield nodes,column


def parent_polynomial(nodes):
    """33-variable source with9 low majority states, oneu cell and11 copies."""
    linear=[1]*11+[3]*9+[0,0]+[1]*11; pairs={(i,22+i):-2 for i in range(11)}
    def add(a,b,value):
        edge=tuple(sorted((a,b))); pairs[edge]=pairs.get(edge,0)+value
    for gate,inputs in enumerate(GATES[:9]):
        ports=[i if isinstance(i,int) else 11+int(i[1:]) for i in inputs]
        output=11+gate; linear[output]=3
        for a,b in itertools.combinations(ports,2): add(a,b,1)
        for a in ports: add(a,output,-2)
    if len(nodes)==2:
        a,b=nodes; add(a,b,1); add(a,20,-2); add(b,20,-2); linear[20]=3
    else:
        linear[20]=3
        for a,b in itertools.combinations(nodes,2):add(a,b,1)
        for a in nodes:add(a,20,-2)
    from sat_qubo.modular_qubo import _assemble_coefficients
    return _assemble_coefficients(33,0,linear,pairs,0)


def conditional_quadratic(gp,env,base,u,v,seconds,nodes,problem):
    width=22
    bits=np.column_stack((base,u,v)).astype(np.int8)
    words=np.asarray([sum(int(bit)<<i for i,bit in enumerate(row)) for row in bits],dtype=np.uint64)
    all_words=np.concatenate((words,words^(np.uint64(1)<<np.uint64(width-1))))
    _,matrix=features(all_words,width)
    with gp.Model(env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
        model.Params.Method=1;model.Params.TimeLimit=seconds
        q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(matrix[:2048],q,gp.GRB.EQUAL,np.zeros(2048))
        model.addMConstr(matrix[2048:],q,gp.GRB.GREATER_EQUAL,np.ones(2048))
        model.optimize(); report=dict(solver_status=int(model.Status),status='unknown')
        if not model.SolCount:
            return report
        integer=rational_integer_candidate(q.X)
        if integer is None:
            report['status']='real_conditional_point_integer_recovery_failed';return report
        energy=matrix@np.asarray(integer,dtype=np.int64)
        if np.any(energy[:2048]) or np.any(energy[2048:]<1):
            report['status']='real_conditional_point_exact_recovery_failed';return report
    # Every negative monomial has magnitude bounded by its coefficient.
    # Parent>=1 outside its exact deterministic domain; hence B*parent+H>=1.
    negative=sum(-value for value in integer if value<0)
    multiplier=negative+1
    parent=parent_polynomial(nodes)
    from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
    constant,linear,pairs=_zero_auxiliary_terms(parent,33)
    constant*=multiplier; linear=[value*multiplier for value in linear]
    pairs={edge:value*multiplier for edge,value in pairs.items()}
    hc,hl,hp=_zero_auxiliary_terms(integer,22)
    constant+=hc
    for i,value in enumerate(hl):linear[i]+=value
    for edge,value in hp.items():pairs[edge]=pairs.get(edge,0)+value
    combined=tuple(_zero_auxiliary_vector(constant,linear,pairs))
    left=(*problem.left_basis[:20],2048,2048); right=problem.right_basis
    selected=[]; semantics=set()
    from sat_qubo.modular_qubo import qubo_energy
    for index,row in enumerate(bits):
        raw=tuple(map(int,base[index,:11])); word=(*map(int,row),*raw)
        x=(1+sum(w*b for w,b in zip(left,word)))%4096
        y=(1+sum(w*b for w,b in zip(right,raw)))%4096
        if qubo_energy(combined,word) or x*y%4096!=1:
            raise AssertionError('conditional lift source zero is wrong')
        semantics.add((x,y));selected.append(sum(bit<<i for i,bit in enumerate(word)))
    if semantics!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
        raise AssertionError('conditional highbit lift lost a semantic pair')
    report.update(status='sat',modulus=4096,target=1,left_offset=1,right_offset=1,
        left_basis=left,right_basis=right,existing_variables=33,auxiliary_bits=0,
        coefficients=combined,conditional_coefficients=integer,parent_multiplier=multiplier,
        new_first_cell=dict(kind='and' if len(nodes)==2 else 'majority',inputs=nodes),
        score=score(combined),selected_words=selected,
        conditional_domain_rows=4096,conditional_domain_integer_verified=True,
        conservative_global_negative_energy_bound=negative,
        compositional_parent_lift=True,coefficient_optimality_claimed=False,
        uniform_recurrence_proved=False)
    return report


def probe(index,count,seconds):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    problem,source=direct_power_two_majority_dag_qubo_r12_auxfree()
    rows=np.asarray([word for _semantic,word,_aux in source.zero_witnesses],dtype=np.int8)
    base=rows[:,:20]
    columns=[sum(int(row[i])<<j for j,row in enumerate(rows)) for i in range(24)]
    target=columns[20]^columns[21]^columns[22]^columns[23]
    choices=list(candidates(columns))
    report=dict(format='cryptoqubo.conditional-highbit-pair-probe.v1',modulus=4096,target=1,
        status='no_candidate_in_tested_subset',shard_index=index,shard_count=count,
        total_first_cells=len(choices),first_cells_tested=0,linear_survivors=0,
        classifier_numeric_infeasible=0,classifier_timeouts=0,conditional_points=[],
        scope='one fixed low-state parent chart and first state AND/majority; second quadratic cell unrestricted',
        exact_global_unsat_certificate=False,uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.start()
        for number,(nodes,column) in enumerate(choices):
            if number%count!=index:continue
            if time.monotonic()>=deadline:
                report['status']='unknown_time_limit';break
            u=np.asarray([(column>>i)&1 for i in range(2048)],dtype=np.int8)
            v=np.asarray([((target^column)>>i)&1 for i in range(2048)],dtype=np.int8)
            # Output flip at weight2048 always changes the decoded product
            # by2048 since the other factor is odd, so this condition is
            # necessary for ANY quadratic separator preserving these zeros.
            inputs=np.column_stack((base,u,np.ones(2048,dtype=np.int8)))
            signed=(1-2*v[:,None])*inputs
            with gp.Model(env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1
                model.Params.SoftMemLimit=.25;model.Params.TimeLimit=min(.5,max(.01,deadline-time.monotonic()))
                weights=model.addMVar(22,lb=-gp.GRB.INFINITY)
                model.addMConstr(signed,weights,gp.GRB.GREATER_EQUAL,np.ones(2048))
                model.optimize();report['first_cells_tested']+=1
                if model.Status==gp.GRB.INFEASIBLE:
                    report['classifier_numeric_infeasible']+=1;continue
                if not model.SolCount:
                    report['classifier_timeouts']+=1;continue
            report['linear_survivors']+=1
            point=conditional_quadratic(gp,env,base,u,v,min(3,max(.01,deadline-time.monotonic())),nodes,problem)
            point['first_cell_inputs']=nodes;report['conditional_points'].append(point)
            print('conditional survivor',nodes,point['status'],point.get('score'),flush=True)
            if point['status']=='sat':
                report['status']='sat';break
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shard-index',type=int,default=0)
    parser.add_argument('--shard-count',type=int,default=4)
    parser.add_argument('--seconds',type=float,default=30)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not 0<=args.shard_index<args.shard_count or not 0<args.seconds<=120:
        parser.error('finite valid shard and time budget required')
    atomic_json(args.output,probe(args.shard_index,args.shard_count,args.seconds))


if __name__=='__main__':
    main()
