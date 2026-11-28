import copy
import pytest
from compiler.affine_count_circuit import CountBuilder, expression, verify
from compiler.promised_terminal_relation import (local_cell, context, care_for, construct, audit,
    complement_obstruction, verify_complement_obstruction)


def test_local_promised_completion_keeps_all_unseen_energies_nonnegative():
    report = local_cell(2, {0: 0, 1: 1, 2: 1})
    cell = report['candidate']
    assert cell and cell['global_local_nonnegativity_proved']
    assert cell['all_local_assignments_checked'] == 8
    # XOR on the missing11 is NOT silently forced: it is a don't-care.
    assert len(cell['care']) == 3


def test_exact_source_composition_and_independent_whole_native_proof():
    b = CountBuilder(5)
    incoming = [expression(0, [(i, 1)]) for i in range(3)]
    b.majority(incoming); b.majority(incoming)
    source = dict(modulus=64, target=1, variables=7, auxiliary_bits=0,
        coefficients=b.coefficients(), affine_count_dag=b.proof_program(),
        left_offset=1, right_offset=1, left_weights=[42, 12, 56, 48, 32, 32, 32],
        right_weights=[2, 4, 8, 16, 32, 0, 0])
    assert verify(source)['unit_pairs'] == 32
    case = context(source, (5, 6)); axes = case['base_axes']
    cell = local_cell(len(axes), care_for(case, axes))['candidate']
    point = construct(source, case, axes, cell)
    assert point['variables'] == 6 and audit(source, point)['unit_pairs'] == 32
    bad = copy.deepcopy(point); bad['coefficients'][0] += 1
    with pytest.raises(ValueError, match='whole polynomial'):
        audit(source, bad)
    gauged = local_cell(len(axes), care_for(case, axes, 1))['candidate']
    gauged['output_affine_gauge'] = 1
    assert audit(source, construct(source, case, axes, gauged))['unit_pairs'] == 32


@pytest.mark.parametrize('size', [3, 4])
def test_larger_terminal_groups_keep_the_exact_half_weight_parity_identity(size):
    b = CountBuilder(5); raw = [expression(0, [(i, 1)]) for i in range(3)]
    for j in range(size):
        incoming = [raw[0], expression(1, [(0, -1)]), expression(0)] if size == 3 and j == 2 else raw
        b.majority(incoming)
    source = dict(modulus=64, target=1, variables=5 + size, auxiliary_bits=0,
        coefficients=b.coefficients(), affine_count_dag=b.proof_program(),
        left_offset=1, right_offset=1, left_weights=[42, 12, 56, 48, 32, *([32] * size)],
        right_weights=[2, 4, 8, 16, 32, *([0] * size)])
    verify(source)
    case = context(source, tuple(range(5, 5 + size))); axes = case['base_axes']
    cell = local_cell(len(axes), care_for(case, axes))['candidate']
    point = construct(source, case, axes, cell)
    assert point['variables'] == 6
    assert audit(source, point)['unit_pairs'] == 32


def test_exact_complement_pair_obstruction_and_an_affine_gauge_escape():
    care = {w: (w.bit_count() & 1) for w in range(4)}  # XOR2 is even, nonconstant.
    proof = complement_obstruction(2, care)
    assert proof and verify_complement_obstruction(2, care, proof)
    assert local_cell(2, care)['status'] == 'exact_complement_pair_quadratic_output_obstruction'
    # XOR an existing input: XOR2 XOR x0 = x1, a legal one-output relation.
    shifted = {w: v ^ (w & 1) for w, v in care.items()}
    assert complement_obstruction(2, shifted) is None
    assert local_cell(2, shifted)['candidate'] is not None
    broken = dict(proof, identical_affine_pair_sum_lower_bound=0)
    with pytest.raises(ValueError):
        verify_complement_obstruction(2, care, broken)
