#!/usr/bin/env python3
"""Exact Boolean/field master with unbounded LP coefficient subproblems.

The labels are four-bit unsigned values 0..8. All additions use seven bits;
the largest possible sum is <=104, so there is NO bitvector overflow. This
changes the finite-master engine, not the arithmetic decoder or leaf budget.
Moment certificates propagate actual zeros, including nonselected aliases.
Only an exact full-cube integer formula is reported as a cell certificate.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_ternary_merged_inverse_cell import conditional_geometry, prefix_table, EXACT_SEED
from scripts.search_ternary_merged_weighted_cell import (
    cut_support, decoder_table, nonzero_inverse_ports, prefix_symmetry_maps,
    transport_proof, verify_and_extend, verify_moment_identity,
)
from scripts.search_ternary_context_product_cell import recover_conditional_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def maximum_master_addition(weights):
    _inputs,target,features,_rhs,_groups=prefix_table()
    return max(int(features[i].sum())*8+(weights[0]*(code&1)+weights[1]*(code>>1)-int(target[i]))%9
               for i in range(len(features)) for code in range(4))


class BitvectorZeroMaster:
    def __init__(self, weights=(3,3), seed_only=False):
        import z3
        decoder_table(tuple(map(int,EXACT_SEED)),weights)
        if maximum_master_addition(weights)>=128:
            raise AssertionError('seven-bit modular master would wrap')
        self.z3=z3;self.weights=weights
        self.solver=z3.SolverFor('QF_BV')
        self.labels=[z3.BitVec(f'label_{j}',4) for j in range(11)]
        _bits,self.matrix,_groups=conditional_geometry()
        _inputs,target,features,_rhs,groups=prefix_table()
        self.zeros=[z3.Bool(f'zero_{j}') for j in range(len(self.matrix))]
        for label in self.labels:
            self.solver.add(z3.ULE(label,8))
        for index,excluded in ((8,3),(9,0),(10,0),(6,1),(7,1)):
            self.solver.add(self.labels[index]!=excluded)
        if seed_only:
            self.solver.add(*[label==int(value) for label,value in zip(self.labels,EXACT_SEED)])
        affine=[sum((z3.ZeroExt(3,label) for label,value in zip(self.labels,row) if value),z3.BitVecVal(0,7))
                for row in features]
        self.valid=[]
        for row in range(len(self.matrix)):
            i,code=divmod(row,4)
            bias=(weights[0]*(code&1)+weights[1]*(code>>1)-int(target[i]))%9
            valid=z3.URem(affine[i]+z3.BitVecVal(bias,7),z3.BitVecVal(9,7))==0
            self.valid.append(valid)
            self.solver.add(z3.Implies(self.zeros[row],valid))
        for group in groups:
            self.solver.add(z3.Or(*[self.zeros[4*i+code] for i in group for code in range(4)]))

    def add_moment(self, proof):
        if not verify_moment_identity(proof,self.matrix):
            raise AssertionError('only exact coefficient identities may constrain the Boolean master')
        positive,support=cut_support(proof)
        antecedent=self.z3.And(*[self.zeros[row] for row in support])
        self.solver.add(*[self.z3.Implies(antecedent,self.zeros[row]) for row in positive])

    def check(self, seconds=3):
        self.solver.set(timeout=max(1,int(seconds*1000)))
        result=self.solver.check()
        if result!=self.z3.sat:
            return str(result),None,None
        model=self.solver.model()
        labels=tuple(model.eval(label,model_completion=True).as_long() for label in self.labels)
        selected=[row for row,zero in enumerate(self.zeros) if self.z3.is_true(model.eval(zero,model_completion=True))]
        _bits,_matrix,valid,groups=decoder_table(labels,self.weights)
        if (not nonzero_inverse_ports(labels) or not np.all(valid[selected])
                or any(not set(selected).intersection(group) for group in groups)):
            raise AssertionError('bitvector master failed independent integer decoder audit')
        return 'sat',labels,selected


def search(seconds=25, weights=(3,3), resume=None, symmetries=False, seed_only=False, iterations=256):
    import gurobipy as gp
    if not 0<seconds<=120 or not 1<=iterations<=1024:
        raise ValueError('bounded single-thread cell experiment required')
    began=time.monotonic();master=BitvectorZeroMaster(weights,seed_only)
    mappings=prefix_symmetry_maps() if symmetries else [tuple(range(352))]
    report=dict(format='cryptoqubo.bitvector-merged-ternary-cell.v1',status='unknown',trials=[],
                certificates=[],geometry_cuts=[],output_weights=weights,seed_only=seed_only,
                scope='Fixed22-zero ANY prefix; ALL9^11 affine labels; zero-set closure; ANY54 shared trit groups',
                inferred_zeros_are_propagated=True,master_bitvector_overflow_possible=False,
                maximum_master_addition=maximum_master_addition(weights),
                coefficient_LP_has_no_artificial_box=True,zero_radix_ports_excluded=True,
                uniform_linear_recurrence_proved=False,global_modulus_infeasibility_proved=False)
    seen=set()

    def add_geometry(proof,origin):
        if not verify_moment_identity(proof,master.matrix):
            raise AssertionError('portable source geometry failed exact verification')
        added=0
        for orbit,mapping in enumerate(mappings):
            transformed=transport_proof(proof,mapping)
            key=cut_support(transformed)
            if key in seen:
                continue
            master.add_moment(transformed);seen.add(key)
            report['geometry_cuts'].append(dict(origin=origin,orbit=orbit,**transformed));added+=1
        return added

    if resume is not None:
        source=json.loads(Path(resume).read_text())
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
                report['status']=('exact_UNSAT_of_specified_cell_grammar_only' if status=='unsat' else 'unknown_master_limit')
                if status=='unsat':
                    report['exact_master_smt2']=master.solver.to_smt2()
                else:
                    report['reason_unknown']=master.solver.reason_unknown()
                break
            _bits,matrix,valid,_groups=decoder_table(labels,weights)
            with gp.Model('unbounded_bitvector_chart_separator',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.TimeLimit=.5;model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1
                q=model.addMVar(79,lb=-gp.GRB.INFINITY)
                inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.optimize();proof=None
                trial=dict(iteration=iteration,decoder_labels=labels,selected_rows=selected,lp_status=int(model.Status))
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=recover_conditional_farkas(inequalities.FarkasDual,equations.FarkasDual,matrix,(~valid).astype(int),selected)
                    if proof is not None:
                        trial['exact_row_contradiction']=proof
                report['trials'].append(trial)
                if model.SolCount:
                    for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                        cert=verify_and_extend(tuple(map(int,candidate)),labels,weights)
                        if cert is not None:
                            report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began)
                            return report
                    trial['real_coefficients']=q.X.tolist()
                    report['status']='real_chart_found_integer_recovery_pending';break
            if proof is None:
                report['status']='unknown_subproblem_without_exact_cut';break
            trial['new_geometry_cuts']=add_geometry(proof,dict(trial=iteration))
            if not trial['new_geometry_cuts']:
                raise AssertionError('exact contradiction failed to eliminate current zero set')
        else:
            report['stop_reason']='iteration_budget'
    report['seconds']=time.monotonic()-began
    report['distinct_decoder_labels']=len({tuple(t['decoder_labels']) for t in report['trials']})
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=25)
    parser.add_argument('--weights',type=int,nargs=2,default=(3,3))
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--symmetries',action='store_true')
    parser.add_argument('--seed-only',action='store_true')
    parser.add_argument('--iterations',type=int,default=256)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=search(args.seconds,tuple(args.weights),args.resume,args.symmetries,args.seed_only,args.iterations)
    if 'exact_master_smt2' in result:
        smt=args.output.with_suffix('.smt2');smt.parent.mkdir(parents=True,exist_ok=True)
        smt.write_text(result.pop('exact_master_smt2'),encoding='utf-8',newline='\n')
        result['smt2_file']=str(smt)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds')})
