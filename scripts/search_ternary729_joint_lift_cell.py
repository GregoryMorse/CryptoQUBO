#!/usr/bin/env python3
"""Joint two-state lift of the verified affine243 chart, feasibility first.

On the complete parent zero chart X0*Y0=1 (mod243), and X0=Y0=s (mod3).
For a new balanced trit z, X=X0+243z and Y=Y0-243z+243C are inverse
modulo729 iff C=-s*(X0Y0-1)/243 (mod3). The correction is independent of z.
One/two/three exposed correction states target28/29/30 affine ports, aux0.
All field labels and parent raw aliases are free, at the fixed64-zero parent
cell. Negative conclusions are scoped to that prefix, not arbitrary leaves.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import (TERNARY243_MERGED_CORRECTION_CELL,
    ternary243_merged_correction_zero_bits,direct_ternary243_merged_affine_unit_product_qubo)
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.search_ternary_merged_weighted_cell import cut_support,transport_proof,verify_moment_identity
from scripts.search_ternary_context_product_cell import recover_conditional_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.recover_exact_moment_support import recover_from_support,recover_sparse_dual


@lru_cache(maxsize=1)
def prefix_table():
    rows=[]
    for old in ternary243_merged_correction_zero_bits():
        for h,i in itertools.product((0,1),repeat=2):
            rows.append((*old[:7],h,i,*old[7:]))
    inputs=np.asarray(rows,dtype=np.int64)
    parent,_encoding=direct_ternary243_merged_affine_unit_product_qubo()
    x=parent.left_offset+inputs[:,:9]@np.asarray(parent.left_basis)
    y=parent.right_offset+inputs@np.asarray(parent.right_basis)
    if np.any((x*y-1)%243) or np.any(x%3!=y%3):
        raise AssertionError('parent243 arithmetic or canonical integer lift target failed')
    target=(-(1-2*inputs[:,0])*((x*y-1)//243))%3
    features=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs))
    grouped=defaultdict(list)
    for index,residue in enumerate(x%243):
        grouped[int(residue)].append(index)
    if len(inputs)!=256 or len(grouped)!=162:
        raise AssertionError('inherited243 chart loses unit semantic coverage')
    return inputs,target,features,[grouped[k] for k in sorted(grouped)]


def validate_outputs(outputs):
    if type(outputs) is not int or outputs not in (1,2,3):
        raise ValueError('bounded one/two/three exposed correction ports required')


def prefix_coefficients(outputs):
    validate_outputs(outputs);n=14+outputs;nodes=(*range(7),*range(9,14))
    linear=[0]*n
    for node,value in zip(nodes,TERNARY243_MERGED_CORRECTION_CELL[:12]):
        linear[node]=value
    pairs={pair:value for pair,value in zip(itertools.combinations(nodes,2),TERNARY243_MERGED_CORRECTION_CELL[12:-1])}
    return tuple(_assemble_coefficients(n,0,linear,pairs,TERNARY243_MERGED_CORRECTION_CELL[-1]))


@lru_cache(maxsize=3)
def conditional_geometry(outputs=2):
    validate_outputs(outputs);inputs,_target,_features,groups=prefix_table();rows=[]
    for row in inputs:
        for code in range(1<<outputs):
            rows.append((*map(int,row),*[code>>i&1 for i in range(outputs)]))
    bits=np.asarray(rows,dtype=np.int64);n=14+outputs
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(bits),dtype=np.int64)))
    return bits,matrix,groups


def decoder_table(labels,outputs=2):
    if len(labels)!=15 or any(type(v) is not int or not 0<=v<3 for v in labels):
        raise ValueError('fifteen exact GF3 labels required')
    bits,matrix,groups=conditional_geometry(outputs)
    _inputs,target,features,_groups=prefix_table();stride=1<<outputs
    valid=(np.repeat(features@np.asarray(labels)-target,stride)+bits[:,14:].sum(axis=1))%3==0
    semantic=[[stride*i+code for i in group for code in range(stride) if valid[stride*i+code]] for group in groups]
    return bits,matrix,valid,semantic


@lru_cache(maxsize=3)
def complete_geometry(outputs=2):
    validate_outputs(outputs);n=14+outputs;words=np.arange(1<<n,dtype=np.int64)
    bits=(words[:,None]>>np.arange(n))&1
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(bits),dtype=np.int64)))
    energy=matrix@np.asarray(prefix_coefficients(outputs),dtype=np.int64)
    inputs,target,_features,_groups=prefix_table()
    lookup=np.full(1<<14,-1,dtype=np.int64)
    lookup[inputs@(1<<np.arange(14))]=target
    targets=lookup[words&((1<<14)-1)]
    if np.any(energy<0) or np.count_nonzero(energy==0)!=256*(1<<outputs) or np.any((energy==0)!=(targets>=0)):
        raise AssertionError('whole parent-prefix cube or semantic lookup failed exact audit')
    return bits,matrix,energy,targets


def symmetry_maps(outputs=2):
    bits,_matrix,_groups=conditional_geometry(outputs)
    n=14+outputs;lookup={int(word):i for i,word in enumerate(bits@(1<<np.arange(n)))}
    free=(7,8,*range(14,n));original=(*range(7),*range(9,14));maps=[]
    for complement in (0,1):
        for permutation in itertools.permutations(free):
            transformed=bits.copy();transformed[:,free]=bits[:,permutation]
            if complement:
                transformed[:,original]=1-transformed[:,original]
            words=transformed@(1<<np.arange(n))
            if any(int(word) not in lookup for word in words):
                raise AssertionError('claimed prefix Boolean automorphism does not preserve the chart')
            maps.append(tuple(lookup[int(word)] for word in words))
    return maps


def cube_moment_atlas(outputs=2):
    """Necessary degree<=2 zero implications, NOT plane-free/Sidon tests.

    Three disjoint coordinate blocks parameterize an affine Boolean cube.
    Its even/odd four-row quadratic moments are exactly equal. Whole-parent
    complement is an additional block direction; no arithmetic symmetry is
    assumed. Every eight-point cube must actually lie in the prefix domain.
    """
    bits,matrix,_groups=conditional_geometry(outputs);n=14+outputs
    words=bits@(1<<np.arange(n));lookup=np.full(1<<n,-1,dtype=np.int64)
    lookup[words]=np.arange(len(words));oldblock=sum(1<<i for i in (*range(7),*range(9,14)))
    directions=[*[1<<i for i in range(n)],oldblock];atlas=[];seen=set()
    for axes in itertools.combinations(directions,3):
        if any(a&b for a,b in itertools.combinations(axes,2)):
            continue
        pivots=[mask&-mask for mask in axes]
        base=words[np.all(np.column_stack([(words&p)==0 for p in pivots]),axis=1)]
        masks=[0]
        for axis in axes:
            masks+=[mask^axis for mask in masks]
        rows=lookup[base[:,None]^np.asarray(masks)[None,:]]
        rows=rows[np.all(rows>=0,axis=1)]
        even=[code for code in range(8) if code.bit_count()%2==0]
        odd=[code for code in range(8) if code.bit_count()%2==1]
        for row in rows:
            first=tuple(sorted(map(int,row[even])));second=tuple(sorted(map(int,row[odd])))
            key=tuple(sorted((first,second)))
            if key in seen:
                continue
            seen.add(key)
            for positive,support in ((first,second),(second,first)):
                proof=dict(inequality_weights=[(i,1) for i in positive],zero_weights=[(i,-1) for i in support],
                           source='three-disjoint-block Boolean finite difference',axes=list(axes))
                if not verify_moment_identity(proof,matrix):
                    raise AssertionError('cube atlas moment identity failed exact audit')
                atlas.append(proof)
    return atlas


def verify_and_extend(q,labels,outputs=2):
    _bits,matrix,valid,groups=decoder_table(labels,outputs)
    if (len(q)!=matrix.shape[1] or any(type(v) is not int for v in q)
            or max(map(abs,q))>10**6 or any(not group for group in groups)):
        return None
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[group])!=0 for group in groups):
        return None
    bits,full,prefix,target=complete_geometry(outputs);extra=full@np.asarray(q,dtype=np.int64)
    outside=prefix>0
    penalty=max(1,int(((1-extra[outside]+prefix[outside]-1)//prefix[outside]).max()))
    assembled=tuple(map(int,np.asarray(q)+penalty*np.asarray(prefix_coefficients(outputs))))
    if max(map(abs,assembled))>10**10:
        raise AssertionError('integer extension exceeds safe finite arithmetic budget')
    combined=full@np.asarray(assembled,dtype=np.int64)
    decoded=labels[0]+bits[:,:14]@np.asarray(labels[1:])+bits[:,14:].sum(axis=1)
    fullvalid=(target>=0)&((decoded-target)%3==0)
    if np.any(combined<0) or np.any(combined[~fullvalid]<1):
        raise AssertionError('entire joint729 cell failed exact integer separation')
    zeros=np.flatnonzero(combined==0)
    parent,_enc=direct_ternary243_merged_affine_unit_product_qubo()
    residues=(parent.left_offset+bits[zeros,:9]@np.asarray(parent.left_basis))%243
    if len(set(map(int,residues)))!=162:
        raise AssertionError('joint729 cell omits a parent unit group')
    return dict(status='sat',variables=14+outputs,raw_input_variables=9,reused_parent_ports=5,
        new_exposed_ports=outputs,exposed_state_ports=5+outputs,hidden_auxiliaries=0,
        decoder_modulus=3,decoder_coefficients=tuple(labels)+(1,)*outputs,
        coefficients=assembled,conditional_coefficients=q,prefix_penalty_weight=penalty,
        max_abs_coefficient=max(map(abs,assembled)),nonzero_coefficients=sum(v!=0 for v in assembled),
        coefficient_l1=sum(map(abs,assembled)),candidate_affine729_variables=27+outputs,
        verification=dict(assignments=1<<(14+outputs),semantic_parent_unit_groups=162,
            raw_zero_words=zeros.tolist(),minimum_invalid_energy=int(combined[~fullvalid].min()),
            exact_integer_cube_verified=True),uniform_linear_recurrence_proved=False)


class LiftZeroMaster:
    def __init__(self,outputs=2,seed_only=False,random_seed=0):
        import z3
        validate_outputs(outputs);self.z3=z3;self.outputs=outputs
        self.solver=z3.SolverFor('QF_BV');self.solver.set(random_seed=random_seed)
        self.labels=[z3.BitVec(f'label_{j}',2) for j in range(15)]
        _bits,self.matrix,_groups=conditional_geometry(outputs)
        _inputs,target,features,groups=prefix_table();stride=1<<outputs
        self.zeros=[z3.Bool(f'zero_{j}') for j in range(len(self.matrix))]
        for label in self.labels:
            self.solver.add(z3.ULE(label,2))
        if seed_only:
            self.solver.add(*[label==0 for label in self.labels])
        affine=[sum((z3.ZeroExt(4,label) for label,value in zip(self.labels,row) if value),z3.BitVecVal(0,6)) for row in features]
        self.maximum_addition=max(int(row.sum())*2+2 for row in features)
        # The code bias is reduced modulo3 before its six-bit addition.
        if self.maximum_addition>=64:
            raise AssertionError('six-bit field master could overflow')
        self.valid=[]
        for row in range(len(self.matrix)):
            i,code=divmod(row,stride);bias=(code.bit_count()-int(target[i]))%3
            valid=z3.URem(affine[i]+z3.BitVecVal(bias,6),z3.BitVecVal(3,6))==0
            self.valid.append(valid);self.solver.add(z3.Implies(self.zeros[row],valid))
        for group in groups:
            self.solver.add(z3.Or(*[self.zeros[stride*i+code] for i in group for code in range(stride)]))

    def add_moment(self,proof):
        if not verify_moment_identity(proof,self.matrix):
            raise AssertionError('nonexact coefficient identity cannot constrain the finite master')
        positive,support=cut_support(proof)
        antecedent=self.z3.And(*[self.zeros[row] for row in support])
        self.solver.add(*[self.z3.Implies(antecedent,self.zeros[row]) for row in positive])

    def check(self,seconds=3):
        self.solver.set(timeout=max(1,int(seconds*1000)));result=self.solver.check()
        if result!=self.z3.sat:
            return str(result),None,None
        model=self.solver.model()
        labels=tuple(model.eval(v,model_completion=True).as_long() for v in self.labels)
        selected=[row for row,v in enumerate(self.zeros) if self.z3.is_true(model.eval(v,model_completion=True))]
        _bits,_matrix,valid,groups=decoder_table(labels,self.outputs)
        if not np.all(valid[selected]) or any(not set(selected).intersection(group) for group in groups):
            raise AssertionError('Boolean master failed exact modular/ANY-coverage audit')
        return 'sat',labels,selected


def search(seconds=45,outputs=2,seed_only=False,symmetries=False,iterations=256,resume=None,random_seed=0,cube_atlas=False,architecture=None):
    import gurobipy as gp
    if not 0<seconds<=120 or not 1<=iterations<=1024:
        raise ValueError('bounded single-thread feasibility probe required')
    make_master=LiftZeroMaster if architecture is None else architecture['master']
    make_decoder=decoder_table if architecture is None else architecture['decoder_table']
    audit_cell=verify_and_extend if architecture is None else architecture['verify_and_extend']
    make_symmetries=symmetry_maps if architecture is None else architecture['symmetry_maps']
    began=time.monotonic();master=make_master(outputs,seed_only,random_seed)
    mappings=make_symmetries(outputs) if symmetries else [tuple(range(len(master.matrix)))]
    report=dict(format='cryptoqubo.ternary729-joint-lift-cell.v1',status='unknown',outputs=outputs,
        seed_only=seed_only,random_seed=random_seed,trials=[],geometry_cuts=[],certificates=[],
        scope='Fixed64-zero modulo243 joint cell, free last parent trit; ALL3^15 affine correction labels and ANY162 semantic groups',
        maximum_master_addition=master.maximum_addition,bitvector_overflow_possible=False,
        coefficient_LP_has_no_artificial_box=True,inferred_zeros_are_propagated=True,
        candidate_affine729_variables=27+outputs,uniform_linear_recurrence_proved=False,
        global_modulus_infeasibility_proved=False)
    if architecture is not None:
        report.update(architecture['report_fields'])
    seen=set()

    def add_geometry(proof,origin):
        if not verify_moment_identity(proof,master.matrix):
            raise AssertionError('source moment proof failed exact verification')
        count=0
        for orbit,mapping in enumerate(mappings):
            transformed=transport_proof(proof,mapping);key=cut_support(transformed)
            if key in seen:
                continue
            master.add_moment(transformed);seen.add(key)
            report['geometry_cuts'].append(dict(origin=origin,orbit=orbit,**transformed));count+=1
        return count

    if cube_atlas:
        if architecture is not None:
            raise ValueError('a foreign geometry cannot reuse the frozen-prefix cube atlas')
        for index,proof in enumerate(cube_moment_atlas(outputs)):
            # Atlas is already exhaustive in its explicit block directions.
            # Avoid redundantly applying48 symmetries to each identity.
            key=cut_support(proof)
            if key not in seen:
                master.add_moment(proof);seen.add(key)
                report['geometry_cuts'].append(dict(origin=dict(cube_atlas=index),orbit=0,**proof))
        report['preloaded_cube_geometry_cuts']=len(report['geometry_cuts'])
    if resume is not None:
        source=json.loads(Path(resume).read_text())
        if source['outputs']!=outputs:
            raise ValueError('resume conditional row geometry dimension differs')
        for index,trial in enumerate(source['trials']):
            proof=trial.get('exact_row_contradiction')
            if proof is not None and len(proof['zero_weights'])<=8:
                add_geometry(proof,dict(resume=str(resume),trial=index))
        report['resumed_geometry_cuts']=len(report['geometry_cuts'])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for iteration in range(iterations):
            remaining=seconds-(time.monotonic()-began)
            if remaining<=2:
                report['stop_reason']='wall_budget';break
            before=time.monotonic();status,labels,selected=master.check(min(5,remaining-1))
            report['master_seconds']=report.get('master_seconds',0)+(time.monotonic()-before)
            if status!='sat':
                report['status']='exact_UNSAT_of_specified_cell_grammar_only' if status=='unsat' else 'unknown_master_limit'
                if status=='unsat':
                    report['exact_master_smt2']=master.solver.to_smt2()
                else:
                    report['reason_unknown']=master.solver.reason_unknown()
                break
            _bits,matrix,valid,_groups=make_decoder(labels,outputs)
            with gp.Model('unbounded729_lift_separator',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.TimeLimit=1;model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.optimize();proof=None
                trial=dict(iteration=iteration,decoder_labels=labels,selected_rows=selected,lp_status=int(model.Status))
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=recover_conditional_farkas(inequalities.FarkasDual,equations.FarkasDual,matrix,(~valid).astype(int),selected)
                    if proof is None:
                        proof,diagnostic=recover_from_support(inequalities.FarkasDual,equations.FarkasDual,matrix,(~valid).astype(int),selected)
                        trial['integer_support_recovery']=diagnostic
                    if proof is None:
                        proof,diagnostic=recover_sparse_dual(env,matrix,(~valid).astype(int),selected)
                        trial['sparse_dual_recovery']=diagnostic
                    if proof is not None:
                        trial['exact_row_contradiction']=proof
                    else:
                        trial['unrecovered_numeric_inequality_dual']=inequalities.FarkasDual.tolist()
                        trial['unrecovered_numeric_zero_dual']=equations.FarkasDual.tolist()
                report['trials'].append(trial)
                if model.SolCount:
                    for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                        cert=audit_cell(tuple(map(int,candidate)),labels,outputs)
                        if cert is not None:
                            report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began)
                            return report
                    trial['real_coefficients']=q.X.tolist()
                    report['status']='real_chart_found_integer_recovery_pending';break
            if proof is None:
                report['status']='unknown_subproblem_without_exact_cut';break
            trial['new_geometry_cuts']=add_geometry(proof,dict(trial=iteration))
            if not trial['new_geometry_cuts']:
                raise AssertionError('exact contradiction failed to remove current zero subset')
        else:
            report['stop_reason']='iteration_budget'
    report['seconds']=time.monotonic()-began
    report['distinct_decoder_labels']=len({tuple(t['decoder_labels']) for t in report['trials']})
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--outputs',type=int,default=2)
    parser.add_argument('--seed-only',action='store_true')
    parser.add_argument('--symmetries',action='store_true')
    parser.add_argument('--iterations',type=int,default=256)
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--random-seed',type=int,default=0)
    parser.add_argument('--cube-atlas',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=search(args.seconds,args.outputs,args.seed_only,args.symmetries,args.iterations,args.resume,args.random_seed,args.cube_atlas)
    if 'exact_master_smt2' in result:
        smt=args.output.with_suffix('.smt2');smt.parent.mkdir(parents=True,exist_ok=True)
        smt.write_text(result.pop('exact_master_smt2'),encoding='utf-8',newline='\n');result['smt2_file']=str(smt)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds')})
