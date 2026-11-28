#!/usr/bin/env python3
"""Small exact relation probes and safe port placement for the finite r12 chart.

Port placement does not change a decoder or zero chart: equality already
identifies the two raw ports. State merging uses order-two radix weights,
so their sum is their Boolean parity modulo the modulus. A replacement
cell is accepted only after an integer audit of its ENTIRE local cube.
Failed LPs are restricted-cell negatives, not modular radix infeasibility.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path
import random
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features, rational_integer_candidate, score
from sat_qubo.modular_qubo import _assemble_coefficients, qubo_energy
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree

GATES = ((0,1,2), (0,1,3), (0,1,4), (0,1,5), (0,1,6),
         (0,2,3), (0,2,5), (1,2,4), (3,4,'m0'),
         (0,1,7), (0,2,6), (0,3,5), (0,3,'m8'))


def polynomial(nodes):
    linear = [1]*11 + [3]*13 + [1]*11
    pairs = {(i,24+i): -2 for i in range(11)}
    for gate, inputs in enumerate(nodes):
        output = 11+gate
        for a,b in itertools.combinations(inputs,2):
            edge = tuple(sorted((a,b)))
            pairs[edge] = pairs.get(edge,0)+1
        for a in inputs:
            edge = tuple(sorted((a,output)))
            pairs[edge] = pairs.get(edge,0)-2
    return _assemble_coefficients(35,0,linear,pairs,0)


def placement_score(nodes):
    q = polynomial(nodes)
    maximum,nnz,l1 = score(q)
    degree = [0]*35
    position = 35
    for a,b in itertools.combinations(range(35),2):
        if q[position]:
            degree[a]+=1; degree[b]+=1
        position+=1
    return maximum,nnz,l1,max(degree)


def place_ports(restarts=24):
    randomizer = random.Random(126)
    choices = [list(itertools.product(*[
        (i,24+i) if isinstance(i,int) else (11+int(i[1:]),)
        for i in gate])) for gate in GATES]
    best = [choices[i][-1] for i in range(13)]
    before = placement_score(best)
    best_score = before
    for restart in range(restarts):
        current = list(best) if restart == 0 else [randomizer.choice(c) for c in choices]
        current_score = placement_score(current)
        for _ in range(30):
            changed = False
            order = list(range(13)); randomizer.shuffle(order)
            for gate in order:
                winner = current[gate]
                for alternative in choices[gate]:
                    candidate = list(current); candidate[gate]=alternative
                    value = placement_score(candidate)
                    if value < current_score:
                        current_score=value; winner=alternative; changed=True
                current[gate]=winner
            if not changed:
                break
        if current_score < best_score:
            best_score=current_score; best=current
    problem, source = direct_power_two_majority_dag_qubo_r12_auxfree()
    q=polynomial(best)
    expected={(a,pow(a,-1,4096)) for a in range(1,4096,2)}
    if {semantic for semantic,_word,_aux in source.zero_witnesses} != expected:
        raise AssertionError('source chart does not cover all unit pairs')
    for semantic,word,aux in source.zero_witnesses:
        if aux or qubo_energy(q,word) or problem.residues(word) != semantic:
            raise AssertionError('placement lost a required unit zero')
    # Quadratic interpolation and local nonnegativity form a whole-cube proof.
    supports=[(),*((i,) for i in range(35)),*itertools.combinations(range(35),2)]
    for support in supports:
        bits=tuple(int(i in support) for i in range(35))
        energy=sum((bits[i]-bits[24+i])**2 for i in range(11))
        for gate,inputs in enumerate(best):
            a,b,c=(bits[i] for i in inputs); m=bits[11+gate]
            energy+=a*b+a*c+b*c-2*m*(a+b+c)+3*m
        if energy != qubo_energy(q,bits):
            raise AssertionError('whole polynomial interpolation failed')
    for a,b,c,m in itertools.product((0,1),repeat=4):
        e=a*b+a*c+b*c-2*m*(a+b+c)+3*m
        if e < 0 or (e==0) != (m==int(a+b+c>=2)):
            raise AssertionError('local majority relation failed')
    return dict(status='sat',modulus=4096,target=1,left_offset=1,right_offset=1,
        left_basis=problem.left_basis,right_basis=problem.right_basis,
        coefficients=q,auxiliary_bits=0,existing_variables=35,
        before_score=before,after_score=best_score,cell_input_nodes=best,
        complete_semantic_zero_states=2048,compositional_integer_proof=True,
        covered_boolean_assignments=1<<35,interpolation_rows=len(supports),
        optimality_claimed=False,uniform_recurrence_proved=False,
        selected_words=[sum(bit<<i for i,bit in enumerate(word))
                        for _semantic,word,_aux in source.zero_witnesses])


def cell_relation(removed, retained):
    """Dependency-closed window with surviving outputs available for reuse."""
    chosen=set(removed)|set(retained)
    # Close ancestors so that the local input truth table imposes genuine
    # known relations rather than treating an earlier state as arbitrary.
    while True:
        extra={int(s[1:]) for i in chosen for s in GATES[i] if isinstance(s,str)}
        enlarged=chosen|extra
        if enlarged==chosen:
            break
        chosen=enlarged
    kept=sorted(chosen-set(removed))
    raw=sorted({s for i in chosen for s in GATES[i] if isinstance(s,int)})
    width=len(raw)+len(kept)+1
    if width>13:
        raise ValueError('local relation cube capped at13 variables')
    words=np.arange(1<<width,dtype=np.uint64)
    bits,matrix=features(words,width)
    valid=np.zeros(len(words),dtype=bool)
    for raw_word in range(1<<len(raw)):
        values={signal:(raw_word>>i)&1 for i,signal in enumerate(raw)}
        states={}
        for gate in sorted(chosen):
            inputs=[values[s] if isinstance(s,int) else states[int(s[1:])] for s in GATES[gate]]
            states[gate]=int(sum(inputs)>=2)
        parity=sum(states[i] for i in removed)%2
        word=raw_word | sum(states[i]<<(len(raw)+j) for j,i in enumerate(kept)) | parity<<(width-1)
        valid[word]=True
    return raw,kept,bits,matrix,valid


def merge_probe(removed,retained):
    import gurobipy as gp
    started=time.monotonic()
    raw,kept,bits,matrix,valid=cell_relation(removed,retained)
    report=dict(removed_states=removed,retained_states=kept,raw_inputs=raw,
        local_variables=bits.shape[1],status='unknown',
        scope='one fully specified dependency-closed multi-output relation only',
        minimum_variable_saving=len(removed)-1,full_local_cube_rows=len(bits))
    # Explicit one-thread solver: an unconstrained native HiGHS pool can
    # reserve all128 worker stacks and abort under our4GiB address-space cap.
    # Do not weaken the safety cap to accommodate that pool.
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0); env.start()
        with gp.Model(env=env) as model:
            model.Params.OutputFlag=0; model.Params.Threads=1
            model.Params.SoftMemLimit=.5; model.Params.TimeLimit=5; model.Params.Method=1
            coefficients=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            model.addMConstr(matrix[~valid],coefficients,gp.GRB.GREATER_EQUAL,np.ones((~valid).sum()))
            model.addMConstr(matrix[valid],coefficients,gp.GRB.EQUAL,np.zeros(valid.sum()))
            model.optimize(); report['lp_status']=int(model.Status)
            if model.SolCount:
                q=rational_integer_candidate(coefficients.X)
                if q is not None and np.all(matrix@np.asarray(q,dtype=np.int64)>= (~valid).astype(int)) and np.all(matrix[valid]@np.asarray(q,dtype=np.int64)==0):
                    report.update(status='sat',coefficients=q,score=score(q),integer_cube_verified=True)
            elif model.Status==gp.GRB.INFEASIBLE:
                # A floating LP status is diagnostic, not an exact certificate.
                report['status']='lp_infeasible_numeric'; report['exact_unsat_certificate']=False
    report['seconds']=time.monotonic()-started
    return report


def probe():
    placement=place_ports()
    print('verified port placement:',placement['before_score'],'->',placement['after_score'],flush=True)
    merges=[]
    # Equal order-two weights at gates9..12 can be replaced by parity.
    for size in (2,3,4):
        for removed in itertools.combinations(range(9,13),size):
            # Add known low states sharing raw dependencies, not unrelated
            # new auxiliaries. This provides side information to resynthesis.
            raw=set(s for i in removed for s in GATES[i] if isinstance(s,int))
            compatible=[i for i in range(9) if all(not isinstance(s,int) or s in raw for s in GATES[i])]
            contexts=[(),tuple(compatible)]
            seen=set()
            for retained in contexts:
                try:
                    relation=cell_relation(removed,retained)
                except ValueError:
                    continue
                key=(tuple(relation[0]),tuple(relation[1]))
                if key in seen:
                    continue
                seen.add(key)
                result=merge_probe(removed,retained)
                print('state merge:',removed,result['retained_states'],result['status'],flush=True)
                merges.append(result)
    return dict(format='cryptoqubo.finite-majority-state-compression.v1',
        placement=placement,merges=merges,
        original_decoder_feasibility_constructive=True,
        uniform_recurrence_proved=False,physical_auxiliaries_added=0)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,probe())


if __name__=='__main__':
    main()
