#!/usr/bin/env python3
"""Independent compositional certificate for the finite31-variable2048 leaf."""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.majority_radix_qubo import (
    direct_power_two_majority_dag_qubo_r11_auxfree,
    direct_power_two_zero_offset_majority_qubo_r11,
)
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.modular_qubo import qubo_energy
from scripts.polish_streaming_fixed_leaf import atomic_json, score
from scripts.wrap_affine_unit_leaf import restriction_vectors


def certify():
    source_problem, source = direct_power_two_majority_dag_qubo_r11_auxfree()
    problem, leaf = direct_power_two_zero_offset_majority_qubo_r11()
    nodes = ((0,1,2),(0,20,3),(19,1,4),(19,20,5),(0,1,6),
             (19,2,3),(19,21,5),(20,21,4),(22,23,10))
    for a,b,c,m in itertools.product((0,1), repeat=4):
        value = a*b+a*c+b*c-2*m*(a+b+c)+3*m
        if value < 0 or (value == 0) != (m == int(a+b+c >= 2)):
            raise AssertionError('local majority predicate failed exact audit')
    supports = [(), *((i,) for i in range(29)), *itertools.combinations(range(29), 2)]
    for support in supports:
        bits = tuple(int(i in support) for i in range(29))
        energy = sum((bits[i]-bits[19+i])**2 for i in range(10))
        for gate, inputs in enumerate(nodes):
            a,b,c = (bits[i] for i in inputs)
            m = bits[10+gate]
            energy += a*b+a*c+b*c-2*m*(a+b+c)+3*m
        if energy != qubo_energy(source.coefficients, bits):
            raise AssertionError('complete quadratic interpolation identity failed')
    for (a,b), vector in restriction_vectors(leaf.coefficients, 19, 29).items():
        if vector != (*source.coefficients[:-1], source.coefficients[-1]+1-a*b):
            raise AssertionError('wrapper restriction polynomial mismatch')
    expected = {(a,pow(a,-1,2048)) for a in range(1,2048,2)}
    actual = set()
    zeros = []
    for semantic, original, auxiliary in leaf.zero_witnesses:
        if auxiliary or problem.residues(original) != semantic or qubo_energy(leaf.coefficients, original):
            raise AssertionError('semantic source zero failed')
        actual.add(semantic)
        zeros.append(sum(bit << index for index, bit in enumerate(original)))
    if actual != expected or len(zeros) != 1024:
        raise AssertionError('functional source zero table is incomplete')
    for basis in (problem.left_basis, problem.right_basis):
        residues = {0}
        for weight in basis:
            residues |= {(value+weight) % 2048 for value in tuple(residues)}
        if residues != set(range(2048)):
            raise AssertionError('full residue interface missing')
    # An invalid assignment of energy1 makes the certified >=1 gap sharp.
    bits = list(leaf.zero_witnesses[0][1]); bits[0] = 0
    if problem.is_valid(bits) or qubo_energy(leaf.coefficients,bits) != 1:
        raise AssertionError('sharp invalid-gap witness failed')
    constant, linear, pairs = _zero_auxiliary_terms(leaf.coefficients,31)
    h = [value/2 for value in linear]
    degree = [0]*31
    for (a,b), value in pairs.items():
        h[a] += value/4; h[b] += value/4
        if value:
            degree[a] += 1; degree[b] += 1
    maximum, nnz, l1 = score(leaf.coefficients)
    return dict(status='sat', mode='product', modulus=2048, target=1,
        left_basis=problem.left_basis, right_basis=problem.right_basis,
        coefficients=leaf.coefficients, auxiliary_bits=0, existing_variables=31,
        selected_words=zeros, max_abs_coefficient=maximum,
        nonzero_coefficients=nnz, coefficient_l1=l1,
        coefficient_solver_used=False, structural_solver_used=False,
        uniform_recurrence_proved=False, optimality_claimed=False,
        construction='nine majority cells and ten copy relations on coefficient-balanced existing ports; two exact affine decoder ports',
        local_cell_inputs=nodes,
        verification=dict(status='verified', compositional_integer_proof=True,
            covered_boolean_assignments=1<<31, interpolation_rows=len(supports),
            local_truth_table_rows=16, complete_semantic_zero_states=1024,
            acyclic_state_outputs=list(range(10,19)),
            all_four_wrapper_restrictions_exact=True, full_residue_interfaces_verified=True,
            minimum_invalid_energy=1, sharp_gap_word=bits,
            complete_cube_feature_matrix_allocated=False),
        logical_Ising_metrics=dict(max_abs_h=max(map(abs,h)),
            max_abs_J=max(map(abs,pairs.values()))/4,
            edges=sum(bool(value) for value in pairs.values()), maximum_degree=max(degree)),
        constant=constant)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,certify())


if __name__=='__main__':
    main()
