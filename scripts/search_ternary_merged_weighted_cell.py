#!/usr/bin/env python3
"""Release the low decoder and output weights in the merged inverse window.

The fixed 22-zero prefix is the explicit scope, not a general leaf lower bound.
Real unbounded LP feasibility precedes integer recovery and any norm polish.
Exact nonnegative row-moment identities are reused across decoder labels and
transported through Boolean coordinate symmetries of the prefix. A transported
cut need not preserve the arithmetic target: only its quadratic geometry.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.search_ternary_merged_inverse_cell import (
    EXACT_SEED, conditional_geometry, complete_geometry, prefix_coefficients,
    prefix_table,
)
from scripts.search_ternary_context_product_cell import recover_conditional_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates


def decoder_table(labels, weights=(3, 3)):
    if (len(labels) != 11 or any(type(v) is not int or not 0 <= v < 9 for v in labels)
            or len(weights) != 2 or any(type(v) is not int or not 1 <= v <= 4 for v in weights)):
        raise ValueError('exact modulo9 decoder and canonical nonzero output weights required')
    bits, matrix, groups = conditional_geometry()
    _inputs, target, features, _rhs, _groups = prefix_table()
    energy = np.repeat(features @ np.asarray(labels) - target, 4) + bits[:, -2:] @ np.asarray(weights)
    valid = energy % 9 == 0
    semantic = [[4*i+code for i in group for code in range(4) if valid[4*i+code]] for group in groups]
    return bits, matrix, valid, semantic


def nonzero_inverse_ports(labels):
    """No hidden states: every exposed coordinate has a nonzero radix weight."""
    return labels[8] != 3 and labels[9] != 0 and labels[10] != 0 and labels[6] != 1 and labels[7] != 1


def verify_moment_identity(proof, matrix):
    """Coefficient-free identity; unlike a contradiction, RHS need not be >0."""
    aggregate = [0] * matrix.shape[1]
    positive = False
    for key, nonnegative in (('inequality_weights', True), ('zero_weights', False)):
        for row, weight in proof.get(key, []):
            if type(row) is not int or type(weight) is not int or not 0 <= row < len(matrix):
                return False
            if nonnegative and weight < 0:
                return False
            positive |= nonnegative and weight > 0
            for j, value in enumerate(matrix[row]):
                aggregate[j] += weight * int(value)
    return positive and not any(aggregate)


def prefix_symmetry_maps(include_complement=True):
    bits, _matrix, _groups = conditional_geometry()
    words = bits @ (1 << np.arange(12))
    lookup = {int(word): i for i, word in enumerate(words)}
    free = (5, 6, 10, 11)
    original = (0, 1, 2, 3, 4, 7, 8, 9)
    maps = []
    for complement in range(2 if include_complement else 1):
        for permutation in itertools.permutations(free):
            transformed = bits.copy()
            transformed[:, free] = bits[:, permutation]
            if complement:
                transformed[:, original] = 1 - transformed[:, original]
            mapped = transformed @ (1 << np.arange(12))
            if any(int(word) not in lookup for word in mapped):
                raise AssertionError('claimed Boolean symmetry does not preserve the prefix')
            maps.append(tuple(lookup[int(word)] for word in mapped))
    return maps


def transport_proof(proof, mapping):
    return {key: [(int(mapping[row]), int(weight)) for row, weight in proof[key]]
            for key in ('inequality_weights', 'zero_weights')}


def cut_support(proof):
    return (tuple(sorted({row for row, weight in proof['inequality_weights'] if weight > 0})),
            tuple(sorted({row for row, weight in proof['zero_weights'] if weight})))


def possible_zero_support(rows):
    _bits, _matrix, groups = conditional_geometry()
    group_of_input = {i: j for j, group in enumerate(groups) for i in group}
    assigned = {}
    for row in rows:
        group = group_of_input[row // 4]
        if group in assigned and assigned[group] != row:
            return False  # One chosen representative per semantic group.
        assigned[group] = row
    return True


def moment_zero_closure(proofs, initial):
    """Exact implications from nonnegativity, including nonchosen aliases."""
    forced = set(initial)
    changed = True
    while changed:
        changed = False
        for proof in proofs:
            positive, support = cut_support(proof)
            if set(support) <= forced:
                extra = set(positive) - forced
                changed |= bool(extra)
                forced.update(extra)
    return forced


def search_zero_closure(seconds=30, weights=(3,3), resume=None, symmetries=True, iterations=256):
    """Carry the actual implied zeros through the master, not just validity.

    Several aliases in the same semantic group may genuinely be zero. They
    must not be discarded just because an earlier master selected one witness.
    Every valid quadratic zero set satisfies all these linear implications.
    """
    import gurobipy as gp
    if not 0 < seconds <= 120 or not 1 <= iterations <= 1024:
        raise ValueError('bounded single-thread window probe required')
    decoder_table(tuple(map(int,EXACT_SEED)), weights)
    began=time.monotonic()
    _inputs,target,features,_rhs,groups=prefix_table()
    bits,matrix,_groups=conditional_geometry()
    mappings=prefix_symmetry_maps() if symmetries else [tuple(range(len(matrix)))]
    report=dict(format='cryptoqubo.merged-ternary-zero-closure.v1',status='unknown',trials=[],
                certificates=[],geometry_cuts=[],output_weights=weights,
                scope='Fixed22-zero ANY prefix; ALL9^11 affine labels; arbitrary nonempty zero subsets of54 groups',
                inferred_zeros_are_propagated=True,coefficient_LP_has_no_artificial_box=True,
                zero_radix_ports_excluded=True,uniform_linear_recurrence_proved=False)
    seen=set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('merged_label_and_zero_closure_master',env=env) as master:
            master.Params.Threads=1;master.Params.SoftMemLimit=2
            master.Params.FeasibilityTol=1e-9;master.Params.IntFeasTol=1e-9
            master.Params.SolutionLimit=1
            labels=master.addMVar(11,lb=0,ub=8,vtype=gp.GRB.INTEGER)
            zeros=master.addMVar(len(matrix),vtype=gp.GRB.BINARY)
            carry=master.addMVar(len(matrix),lb=-16,ub=16,vtype=gp.GRB.INTEGER)
            for group in groups:
                expanded=[4*i+code for i in group for code in range(4)]
                master.addConstr(zeros[expanded].sum()>=1)
            for row in range(len(matrix)):
                i,code=divmod(row,4)
                master.addGenConstrIndicator(zeros[row],True,
                    features[i].astype(float)@labels+weights[0]*(code&1)+weights[1]*(code>>1)-int(target[i])==9*carry[row])
            master.addConstr(labels[9]>=1);master.addConstr(labels[10]>=1)
            for index,excluded in ((8,3),(6,1),(7,1)):
                branch=master.addVar(vtype=gp.GRB.BINARY)
                master.addGenConstrIndicator(branch,True,labels[index]<=excluded-1)
                master.addGenConstrIndicator(branch,False,labels[index]>=excluded+1)
            labels.Start=EXACT_SEED;master.setObjective(zeros.sum())

            def add_geometry(proof,origin):
                if not verify_moment_identity(proof,matrix):
                    raise AssertionError('nonexact moment identity cannot prune zero sets')
                count=0
                for orbit,mapping in enumerate(mappings):
                    transformed=transport_proof(proof,mapping)
                    positive,support=cut_support(transformed)
                    if (positive,support) in seen:
                        continue
                    if not verify_moment_identity(transformed,matrix):
                        raise AssertionError('transported zero-closure identity failed exact audit')
                    seen.add((positive,support))
                    antecedent=zeros[list(support)].sum()-len(support)+1
                    for row in positive:
                        master.addConstr(zeros[row]>=antecedent)
                    report['geometry_cuts'].append(dict(origin=origin,orbit=orbit,**transformed))
                    count+=1
                return count

            if resume is not None:
                source=json.loads(Path(resume).read_text())
                report['resume_zero_support_limit']=8
                for index,trial in enumerate(source['trials']):
                    if ('exact_row_contradiction' in trial
                            and len(trial['exact_row_contradiction']['zero_weights'])<=8):
                        add_geometry(trial['exact_row_contradiction'],dict(resume=str(resume),trial=index))
                report['resumed_geometry_cuts']=len(report['geometry_cuts'])
            for iteration in range(iterations):
                remaining=seconds-(time.monotonic()-began)
                if remaining<=2:
                    report['stop_reason']='wall_budget';break
                master.Params.TimeLimit=min(5,remaining-1);master.optimize()
                if not master.SolCount:
                    report['master_status']=int(master.Status)
                    report['status']=('numeric_zero_closure_of_specified_grammar_not_exact_UNSAT'
                                      if master.Status==gp.GRB.INFEASIBLE else 'unknown_master_limit')
                    break
                values=tuple(map(int,np.rint(labels.X)))
                selected=list(map(int,np.flatnonzero(zeros.X>.5)))
                _bits,matrix,valid,semantic=decoder_table(values,weights)
                if (not np.all(valid[selected]) or not nonzero_inverse_ports(values)
                        or any(not set(selected).intersection(group) for group in semantic)):
                    raise AssertionError('master zero subset failed exact arithmetic coverage audit')
                with gp.Model('unbounded_zero_closure_separator',env=env) as model:
                    model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                    model.Params.TimeLimit=.5;model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1
                    q=model.addMVar(79,lb=-gp.GRB.INFINITY)
                    inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    model.setObjective(0);model.optimize();proof=None
                    trial=dict(iteration=iteration,decoder_labels=values,selected_rows=selected,lp_status=int(model.Status))
                    if model.Status==gp.GRB.INFEASIBLE:
                        proof=recover_conditional_farkas(inequalities.FarkasDual,equations.FarkasDual,matrix,(~valid).astype(int),selected)
                        if proof is not None:
                            trial['exact_row_contradiction']=proof
                    report['trials'].append(trial)
                    if model.SolCount:
                        for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                            cert=verify_and_extend(tuple(map(int,candidate)),values,weights)
                            if cert is not None:
                                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began)
                                return report
                        trial['real_coefficients']=q.X.tolist()
                        report['status']='real_chart_found_integer_recovery_pending';break
                if proof is None:
                    report['status']='unknown_subproblem_without_exact_cut';break
                trial['new_geometry_cuts']=add_geometry(proof,dict(trial=iteration))
                if not trial['new_geometry_cuts']:
                    raise AssertionError('zero-closure contradiction failed to remove current zero set')
            else:
                report['stop_reason']='iteration_budget'
    report['seconds']=time.monotonic()-began
    report['distinct_decoder_labels']=len({tuple(t['decoder_labels']) for t in report['trials']})
    return report


def verify_and_extend(q, labels, weights):
    if len(q) != 79 or any(type(v) is not int for v in q) or max(map(abs, q)) > 10**6:
        return None
    _bits, matrix, valid, groups = decoder_table(labels, weights)
    if any(not group for group in groups) or not nonzero_inverse_ports(labels):
        return None
    energy = matrix @ np.asarray(q, dtype=np.int64)
    if np.any(energy < 0) or np.any(energy[~valid] < 1) or any(np.min(energy[g]) != 0 for g in groups):
        return None
    full, full_matrix, prefix_energy = complete_geometry()
    extra = full_matrix @ np.asarray(q, dtype=np.int64)
    outside = prefix_energy > 0
    weight = max(1, int(((1-extra[outside]+prefix_energy[outside]-1)//prefix_energy[outside]).max()))
    assembled = tuple(map(int, np.asarray(q)+weight*np.asarray(prefix_coefficients())))
    combined = full_matrix @ np.asarray(assembled, dtype=np.int64)
    if np.any(combined < 0) or np.any(combined[outside] < 1):
        raise AssertionError('merged penalty extension failed exact integer audit')
    decoder = tuple(labels) + tuple(weights)
    zeros = np.flatnonzero(combined == 0)
    covered = set()
    for word in zeros:
        row = full[word]
        a,b,c,d,e,f,g = map(int, row[:7])
        s,t,u,v = 1-2*a,b+c-1,d+e-1,f+g-1
        target = s*(2*t*u+3*u*u+6*t*v)
        if prefix_energy[word] or (decoder[0]+np.asarray(decoder[1:])@row-target) % 9:
            raise AssertionError('invalid merged-cell integer zero')
        covered.add((a,t,u,v))
    if len(covered) != 54:
        raise AssertionError('merged-cell semantic coverage incomplete')
    return dict(status='sat', variables=12, raw_input_variables=7, exposed_state_ports=5,
                hidden_auxiliaries=0, decoder_modulus=9, decoder_coefficients=decoder,
                coefficients=assembled, conditional_coefficients=q, prefix_penalty_weight=weight,
                max_abs_coefficient=max(map(abs,assembled)),
                nonzero_coefficients=sum(v != 0 for v in assembled), coefficient_l1=sum(map(abs,assembled)),
                verification=dict(assignments=4096, semantic_shared_trit_groups=54,
                                  raw_zero_words=zeros.tolist(), exact_integer_cube_verified=True),
                candidate_affine_243_variables=23, uniform_linear_recurrence_proved=False)


def search(seconds=60, weights=(3,3), resume=None, symmetries=True, seed_only=False, iterations=256):
    import gurobipy as gp
    if not 0 < seconds <= 120 or not 1 <= iterations <= 1024:
        raise ValueError('bounded single-thread window probe required')
    decoder_table(tuple(map(int,EXACT_SEED)), weights)  # Validate exact domains.
    began = time.monotonic()
    inputs, target, features, _rhs, groups = prefix_table()
    _bits, matrix, _groups = conditional_geometry()
    mappings = prefix_symmetry_maps() if symmetries else [tuple(range(len(matrix)))]
    report = dict(format='cryptoqubo.merged-weighted-ternary-inverse-cell.v1', status='unknown',
                  trials=[], certificates=[], geometry_cuts=[], output_weights=weights,
                  scope='Fixed22-zero ANY prefix; ALL9^11 affine labels and ANY54 shared trit representatives',
                  coefficient_LP_has_no_artificial_box=True, zero_radix_ports_excluded=True,
                  uniform_linear_recurrence_proved=False)
    seen = set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0); env.setParam('ThreadLimit',1); env.start()
        with gp.Model('merged_full_decoder_master',env=env) as master:
            master.Params.Threads=1; master.Params.SoftMemLimit=2
            master.Params.FeasibilityTol=1e-9; master.Params.IntFeasTol=1e-9
            labels=master.addMVar(11,lb=0,ub=8,vtype=gp.GRB.INTEGER)
            chosen=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            first=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            second=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            carry=master.addMVar(len(inputs),lb=-16,ub=16,vtype=gp.GRB.INTEGER)
            for group in groups:
                master.addConstr(chosen[group].sum()==1)
            for i in range(len(inputs)):
                master.addGenConstrIndicator(chosen[i],True,
                    features[i].astype(float)@labels+weights[0]*first[i]+weights[1]*second[i]-int(target[i])==9*carry[i])
            # Nonzero decoder weights in the final 23-port inverse interface.
            master.addConstr(labels[9]>=1); master.addConstr(labels[10]>=1)
            for index, excluded in ((8,3),(6,1),(7,1)):
                branch=master.addVar(vtype=gp.GRB.BINARY)
                master.addGenConstrIndicator(branch,True,labels[index]<=excluded-1)
                master.addGenConstrIndicator(branch,False,labels[index]>=excluded+1)
            if seed_only:
                master.addConstr(labels==EXACT_SEED)
            labels.Start=EXACT_SEED; master.setObjective(0)

            def add_geometry(proof, origin):
                if not verify_moment_identity(proof,matrix):
                    raise AssertionError('nonexact coefficient geometry cannot prune the master')
                added=0
                for orbit, mapping in enumerate(mappings):
                    transformed=transport_proof(proof,mapping)
                    positive, zeros=cut_support(transformed)
                    if (positive,zeros) in seen or not possible_zero_support(zeros):
                        continue
                    if not verify_moment_identity(transformed,matrix):
                        raise AssertionError('transported quadratic moment identity failed')
                    seen.add((positive,zeros))
                    different=0
                    for row in zeros:
                        i,code=divmod(row,4)
                        different += 1-chosen[i]
                        different += 1-first[i] if code&1 else first[i]
                        different += 1-second[i] if code&2 else second[i]
                    active=master.addVar(vtype=gp.GRB.BINARY)
                    master.addConstr(active>=1-different)
                    for row in positive:
                        i,code=divmod(row,4)
                        quotient=master.addVar(lb=-16,ub=16,vtype=gp.GRB.INTEGER)
                        master.addGenConstrIndicator(active,True,
                            features[i].astype(float)@labels+weights[0]*(code&1)+weights[1]*(code>>1)-int(target[i])==9*quotient)
                    report['geometry_cuts'].append(dict(origin=origin,orbit=orbit,**transformed))
                    added+=1
                return added

            if resume is not None:
                source=json.loads(Path(resume).read_text())
                for index,trial in enumerate(source['trials']):
                    if 'exact_row_contradiction' in trial:
                        add_geometry(trial['exact_row_contradiction'],dict(resume=str(resume),trial=index))
                report['resumed_geometry_cuts']=len(report['geometry_cuts'])
            for iteration in range(iterations):
                remaining=seconds-(time.monotonic()-began)
                if remaining<=2:
                    report['stop_reason']='wall_budget'; break
                master.Params.TimeLimit=min(5,remaining-1); master.optimize()
                if not master.SolCount:
                    report['master_status']=int(master.Status)
                    report['status']=('numeric_no_chart_in_specified_grammar_not_exact_UNSAT'
                                      if master.Status==gp.GRB.INFEASIBLE else 'unknown_master_limit')
                    break
                values=tuple(map(int,np.rint(labels.X)))
                selected_inputs=np.flatnonzero(chosen.X>.5)
                selected=[4*int(i)+int(round(first.X[i]))+2*int(round(second.X[i])) for i in selected_inputs]
                _bits,matrix,valid,_semantic=decoder_table(values,weights)
                if len(selected)!=54 or not np.all(valid[selected]) or not nonzero_inverse_ports(values):
                    raise AssertionError('modular master witness failed exact audit')
                with gp.Model('unbounded_merged_separator',env=env) as model:
                    model.Params.Threads=1; model.Params.Method=1; model.Params.SoftMemLimit=2
                    model.Params.TimeLimit=.5; model.Params.FeasibilityTol=1e-9; model.Params.InfUnbdInfo=1
                    q=model.addMVar(79,lb=-gp.GRB.INFINITY)
                    inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(54))
                    model.setObjective(0); model.optimize(); proof=None
                    trial=dict(iteration=iteration,decoder_labels=values,selected_rows=selected,lp_status=int(model.Status))
                    if model.Status==gp.GRB.INFEASIBLE:
                        proof=recover_conditional_farkas(inequalities.FarkasDual,equations.FarkasDual,matrix,(~valid).astype(int),selected)
                        if proof is not None:
                            trial['exact_row_contradiction']=proof
                    report['trials'].append(trial)
                    if model.SolCount:
                        for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                            cert=verify_and_extend(tuple(map(int,candidate)),values,weights)
                            if cert is not None:
                                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began)
                                return report
                        trial['real_coefficients']=q.X.tolist()
                        report['status']='real_chart_found_integer_recovery_pending'; break
                if proof is None:
                    report['status']='unknown_subproblem_without_exact_cut'; break
                trial['new_geometry_cuts']=add_geometry(proof,dict(trial=iteration))
                if not trial['new_geometry_cuts']:
                    raise AssertionError('exact contradiction failed to remove the present witness')
            else:
                report['stop_reason']='iteration_budget'
    report['seconds']=time.monotonic()-began
    report['distinct_decoder_labels']=len({tuple(t['decoder_labels']) for t in report['trials']})
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--weights',type=int,nargs=2,default=(3,3))
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--no-symmetries',action='store_true')
    parser.add_argument('--seed-only',action='store_true')
    parser.add_argument('--iterations',type=int,default=256)
    parser.add_argument('--zero-closure',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.zero_closure:
        if args.seed_only:
            parser.error('zero-closure releases all decoder labels; --seed-only is not applicable')
        result=search_zero_closure(args.seconds,tuple(args.weights),args.resume,not args.no_symmetries,args.iterations)
    else:
        result=search(args.seconds,tuple(args.weights),args.resume,not args.no_symmetries,args.seed_only,args.iterations)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds')})
