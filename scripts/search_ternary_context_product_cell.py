#!/usr/bin/env python3
"""Contextual trit-product cell, reusing the new exact precision carry.

The old alias choice may depend on the other trit. A second product therefore
receives the ALREADY PRESENT Mu,Z,H signals as context, rather than pretending
that independent ANY aliases compose. Exact algebraic coverage precedes a
tiny conditional LP. An integer prefix penalty extends each accepted cell to
the ENTIRE13-coordinate cube, independently checked before SAT is reported.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from fractions import Fraction
import itertools
import math
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY_ALIAS_REUSE_CELL,ternary_alias_reuse_zero_bits
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def prefix_table():
    rows=[]
    # Physical order a,b,c,d,e,f,g,Mt,Mu,Ztu,Htu,Mv,Ztv.
    for old in ternary_alias_reuse_zero_bits():
        a,b,c,d,e,mt,mu,z=old;h=int(a+mt+mu>=2)
        exact=1-2*a-c-e-mt-mu+z+3*h
        if exact!=(1-2*a)*(b+c-1)*(d+e-1):raise AssertionError('precision carry integer identity failed')
        for f,g in itertools.product((0,1),repeat=2):
            rows.append((a,b,c,d,e,f,g,mt,mu,z,h,int(a+f+g>=2)))
    inputs=np.asarray(rows,dtype=np.int64);a,b,c,d,e,f,g=inputs[:,:7].T
    target=(1-2*a)*(b+c-1)*(f+g-1)
    groups=defaultdict(list)
    for i,row in enumerate(inputs):
        aa,bb,cc,dd,ee,ff,gg=map(int,row[:7]);groups[aa,bb+cc-1,dd+ee-1,ff+gg-1].append(i)
    if len(groups)!=54:raise AssertionError('one prefix cell plus a free trit must cover54 shared semantic groups')
    return inputs,target,[groups[k] for k in sorted(groups)]


def decoder_candidates():
    inputs,target,groups=prefix_table();features=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs))
    # Baseline second-product decoder, then context coefficients. This is a
    # finite729-label structural neighborhood, not all3^13 affine labels.
    baseline=np.zeros(13,dtype=np.int64);baseline[[0,1,3,7,8,12]]=(1,1,2,2,2,2)
    indices=(0,4,5,9,10,11) # const,d,e,Mu,Ztu,Htu
    labels=np.arange(3**len(indices),dtype=np.int64)
    deltas=np.column_stack([labels//3**j%3 for j in range(len(indices))])
    decoders=np.tile(baseline,(len(labels),1));decoders[:,indices]=(decoders[:,indices]+deltas)%3
    residual=(target[None,:]-decoders@features.T)%3;keep=np.ones(len(labels),dtype=bool)
    for group in groups:keep&=np.any(residual[:,group]<2,axis=1)
    result=[tuple(map(int,row))+(1,) for row in decoders[keep]]
    result.sort(key=lambda r:(sum(v!=0 for v in r),r))
    return result,dict(context_labels_enumerated=729,group_feasible_decoders=len(result),semantic_shared_trit_groups=54,
        prefix_zero_inputs=len(inputs),complete_in_specified_context_grammar=True,
        scope='Second-product known decoder plus affine const,d,e,Mu,Ztu,Htu context; one new Boolean port')


def prefix_coefficients():
    n=13;linear=[0]*n;pairs={};nodes=(0,1,2,3,4,7,8,9)
    for i,v in enumerate(TERNARY_ALIAS_REUSE_CELL[:8]):linear[nodes[i]]+=v
    for (i,j),v in zip(itertools.combinations(nodes,2),TERNARY_ALIAS_REUSE_CELL[8:-1]):pairs[i,j]=v
    for output,triple in ((10,(0,7,8)),(11,(0,5,6))):
        linear[output]+=3
        for i,j in itertools.combinations(triple,2):
            key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+1
        for i in triple:
            key=tuple(sorted((i,output)));pairs[key]=pairs.get(key,0)-2
    return tuple(_assemble_coefficients(n,0,linear,pairs,TERNARY_ALIAS_REUSE_CELL[-1]))


def conditional_table(decoder):
    inputs,target,groups=prefix_table();rows=[];valid=[];semantic_groups=[[] for _ in groups]
    group_index={row:j for j,group in enumerate(groups) for row in group}
    for i,row in enumerate(inputs):
        for z in (0,1):
            word=(*map(int,row),z);correct=(decoder[0]+sum(v*b for v,b in zip(decoder[1:],word))-target[i])%3==0
            if correct:semantic_groups[group_index[i]].append(len(rows))
            rows.append(word);valid.append(correct)
    bits=np.asarray(rows,dtype=np.int64);valid=np.asarray(valid,dtype=bool)
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(13),2)],np.ones(len(bits),dtype=np.int64)))
    if any(not group for group in semantic_groups):raise AssertionError('context labels lost a shared semantic fiber')
    return bits,matrix,valid,semantic_groups


def verify_and_extend(q,decoder):
    bits,matrix,valid,groups=conditional_table(decoder)
    if len(q)!=92 or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:return None
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[g])!=0 for g in groups):return None
    words=np.arange(8192,dtype=np.int64);full=(words[:,None]>>np.arange(13))&1
    full_matrix=np.column_stack((full,*[full[:,i]*full[:,j] for i,j in itertools.combinations(range(13),2)],np.ones(len(full),dtype=np.int64)))
    prefix=np.asarray(prefix_coefficients(),dtype=np.int64);prefix_energy=full_matrix@prefix
    extra=full_matrix@np.asarray(q,dtype=np.int64)
    if np.any(prefix_energy<0) or np.count_nonzero(prefix_energy==0)!=176:raise AssertionError('nonnegative prefix graph audit failed')
    outside=prefix_energy>0
    multipliers=(1-extra[outside]+prefix_energy[outside]-1)//prefix_energy[outside]
    weight=max(1,int(multipliers.max()));assembled=tuple(map(int,np.asarray(q)+weight*prefix))
    combined=full_matrix@np.asarray(assembled,dtype=np.int64)
    if np.any(combined<0) or np.any(combined[outside]<1):raise AssertionError('exact penalty extension failed')
    zeros=np.flatnonzero(combined==0);covered=set()
    for w in zeros:
        row=full[w];a,b,c,d,e,f,g=map(int,row[:7])
        target=(1-2*a)*(b+c-1)*(f+g-1)
        if prefix_energy[w] or (decoder[0]+sum(v*int(bit) for v,bit in zip(decoder[1:],row))-target)%3:
            raise AssertionError('context cell creates an invalid zero')
        covered.add((a,b+c-1,d+e-1,f+g-1))
    if len(covered)!=54:raise AssertionError('composed contextual cell lost shared semantics')
    return dict(status='sat',variables=13,raw_input_variables=7,exposed_state_ports=6,hidden_auxiliaries=0,
        decoder_modulus=3,decoder_coefficients=decoder,coefficients=assembled,conditional_coefficients=q,
        prefix_penalty_weight=weight,max_abs_coefficient=max(map(abs,assembled)),
        nonzero_coefficients=sum(v!=0 for v in assembled),coefficient_l1=sum(map(abs,assembled)),
        verification=dict(assignments=8192,semantic_shared_trit_groups=54,raw_zero_words=zeros.tolist(),
            minimum_invalid_energy=int(combined[combined!=0].min()),exact_integer_cube_verified=True),
        uniform_recurrence_proved=False)


def verify_conditional_farkas(proof,matrix,thresholds,selected):
    """Portable exact rowwise contradiction; no floating solver status used."""
    aggregate=[0]*matrix.shape[1];rhs=0;selected=set(map(int,selected))
    for row,weight in proof.get('inequality_weights',[]):
        if type(weight) is not int or weight<0 or not 0<=row<len(matrix):return False
        for j,v in enumerate(matrix[row]):aggregate[j]+=weight*int(v)
        rhs+=weight*int(thresholds[row])
    for row,weight in proof.get('zero_weights',[]):
        if row not in selected or type(weight) is not int:return False
        for j,v in enumerate(matrix[row]):aggregate[j]+=weight*int(v)
    return not any(aggregate) and rhs>0 and rhs==proof.get('positive_rhs')


def recover_conditional_farkas(inequality_dual,zero_dual,matrix,thresholds,selected):
    # Gurobi's >= Farkas row sign is nonpositive; negate the complete ray.
    values=-np.r_[inequality_dual,zero_dual]
    for limit in (64,1024,65536):
        ratios=[Fraction(float(v)).limit_denominator(limit) for v in values]
        denominator=math.lcm(*(v.denominator for v in ratios))
        weights=[int(v*denominator) for v in ratios];divisor=math.gcd(*weights) or 1
        weights=[v//divisor for v in weights]
        if max(map(abs,weights),default=0)>10**12:continue
        proof=dict(inequality_weights=[(i,v) for i,v in enumerate(weights[:len(matrix)]) if v],
            zero_weights=[(int(row),v) for row,v in zip(selected,weights[len(matrix):]) if v],
            positive_rhs=sum(v*int(t) for v,t in zip(weights,thresholds)),coefficient_cap_required=False)
        if verify_conditional_farkas(proof,matrix,thresholds,selected):return proof
    return None


def search(seconds=60):
    import gurobipy as gp
    if not 0<seconds<=120:raise ValueError('bounded single-thread window probe required')
    began=time.monotonic();decoders,enumeration=decoder_candidates()
    report=dict(format='cryptoqubo.ternary-context-cell.v1',status='unknown',enumeration=enumeration,trials=[],certificates=[],
        unbounded_conditional_LP_first=True,uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for decoder in decoders:
            if time.monotonic()-began>seconds-1:break
            bits,matrix,valid,groups=conditional_table(decoder)
            with gp.Model('context_cell_conditional_lp',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.5
                q=model.addMVar(92,lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize();report['trials'].append(dict(decoder=decoder,lp_status=int(model.Status)))
                if model.SolCount:
                    for candidate in common_denominator_candidates(q.X,matrix[valid],denominator_limit=1024,maximum=10**6):
                        cert=verify_and_extend(tuple(map(int,candidate)),decoder)
                        if cert is not None:
                            report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began);return report
    report['status']='no_group_feasible_context_labels' if not decoders else 'finite_context_lanes_without_verified_cell_not_global_UNSAT'
    report['seconds']=time.monotonic()-began;return report


def search_master(seconds=60):
    """Full affine field-label master; coefficient LP chooses no integer box.

    Rejected FIXED charts block only that label+witness combination, not all
    representatives of a decoder. This is logic decomposition, not a claim
    of general QUBO infeasibility or an optimal radix/auxiliary search.
    """
    import gurobipy as gp
    if not 0<seconds<=120:raise ValueError('bounded single-thread master required')
    began=time.monotonic();inputs,target,groups=prefix_table()
    features=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs))
    report=dict(format='cryptoqubo.ternary-context-field-master.v1',status='unknown',trials=[],certificates=[],
        scope='All13 affine mod3 label coordinates, coefficient of fresh output normalized1; nonzero Mv radix weight, H weight0/1 to avoid cancellation in243; fixed prefix chart, ANY54 shared input semantics',
        coefficient_LP_has_no_artificial_box=True,rejected_fixed_chart_is_not_rejected_decoder=True,
        uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('all_field_labels_and_shared_witnesses',env=env) as master:
            master.Params.Threads=1;master.Params.SoftMemLimit=2
            master.Params.FeasibilityTol=1e-9;master.Params.IntFeasTol=1e-9
            labels=master.addMVar(13,lb=0,ub=2,vtype=gp.GRB.INTEGER)
            chosen=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            fresh=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            carry=master.addMVar(len(inputs),lb=-1,ub=9,vtype=gp.GRB.INTEGER)
            master.addConstr(labels[11]<=1);master.addConstr(labels[12]>=1)
            for group in groups:master.addConstr(chosen[group].sum()==1)
            for i in range(len(inputs)):
                master.addGenConstrIndicator(chosen[i],True,features[i].astype(float)@labels+fresh[i]-int(target[i])==3*carry[i])
            master.setObjective(0)
            for iteration in range(128):
                if time.monotonic()-began>seconds-2:break
                master.Params.TimeLimit=min(3,seconds-(time.monotonic()-began)-1)
                master.optimize()
                if not master.SolCount:
                    report['master_status']=int(master.Status)
                    if master.Status==gp.GRB.INFEASIBLE:report['status']='numeric_no_field_chart_in_specified_prefix_grammar_not_global_UNSAT'
                    break
                decoder=tuple(map(int,np.rint(labels.X)))+(1,)
                selected_inputs=np.flatnonzero(chosen.X>.5)
                selected=[2*int(i)+int(round(fresh.X[i])) for i in selected_inputs]
                bits,matrix,valid,_groups=conditional_table(decoder)
                if len(selected)!=54 or not np.all(valid[selected]):raise AssertionError('field master witness rounding failed exact label audit')
                with gp.Model('free_real_separator_for_selected_field_chart',env=env) as model:
                    model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                    model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.5;model.Params.InfUnbdInfo=1
                    q=model.addMVar(92,lb=-gp.GRB.INFINITY)
                    inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    zero_equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(54))
                    model.setObjective(0);model.optimize()
                    trial=dict(iteration=iteration,decoder=decoder,selected_rows=selected,lp_status=int(model.Status))
                    proof=None
                    if model.Status==gp.GRB.INFEASIBLE:
                        proof=recover_conditional_farkas(inequalities.FarkasDual,zero_equations.FarkasDual,matrix,(~valid).astype(int),selected)
                        if proof is not None:trial['exact_row_contradiction']=proof
                    report['trials'].append(trial)
                    if model.SolCount:
                        for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                            cert=verify_and_extend(tuple(map(int,candidate)),decoder)
                            if cert is not None:
                                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began);return report
                if proof is not None:
                    # LABEL-INDEPENDENT Benders cut. If the supported witness
                    # rows stay zero, the exact ray and nonnegative energies
                    # force EVERY positive-weight inequality row to be zero.
                    # All those rows must therefore be semantically valid,
                    # even for a different decoder. This is much stronger than
                    # blocking one full label vector, and remains exact.
                    supported=set(row for row,_weight in proof['zero_weights'])
                    different=0
                    for i,w in zip(selected_inputs,selected):
                        if w not in supported:continue
                        different+=1-chosen[int(i)]
                        different+=1-fresh[int(i)] if w&1 else fresh[int(i)]
                    active=master.addVar(vtype=gp.GRB.BINARY)
                    master.addConstr(active>=1-different)
                    for row,_weight in proof['inequality_weights']:
                        input_index=row//2;output_bit=row&1
                        quotient=master.addVar(lb=-1,ub=9,vtype=gp.GRB.INTEGER)
                        master.addGenConstrIndicator(active,True,
                            features[input_index].astype(float)@labels+output_bit-int(target[input_index])==3*quotient)
                    trial['cut_scope']='Exact cross-label validity of all positive Farkas rows when supported witnesses remain zero'
                    continue
                # If no exact ray was recovered, only this selected chart is
                # removed; another representative with the same affine labels
                # remains in the master domain.
                differs=[]
                for j,value in enumerate(decoder[:-1]):
                    for less in (True,False):
                        if (less and value==0) or (not less and value==2):continue
                        flag=master.addVar(vtype=gp.GRB.BINARY)
                        master.addGenConstrIndicator(flag,True,labels[j]<=value-1 if less else labels[j]>=value+1)
                        differs.append(flag)
                expression=gp.quicksum(differs)
                supported=set(selected)
                for i,w in zip(selected_inputs,selected):
                    if w not in supported:continue
                    expression+=1-chosen[int(i)]
                    expression+=1-fresh[int(i)] if w&1 else fresh[int(i)]
                master.addConstr(expression>=1)
    report['seconds']=time.monotonic()-began;return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--full-master',action='store_true')
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=(search_master if a.full_master else search)(a.seconds);atomic_json(a.output,r)
    print({k:r[k] for k in ('status','seconds')})
