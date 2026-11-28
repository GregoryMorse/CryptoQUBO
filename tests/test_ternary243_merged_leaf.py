import json
from pathlib import Path

import numpy as np
import pytest

from scripts.compile_ternary243_merged_leaf import compile_leaf,verify_full_cell
from sat_qubo.modular_qubo import qubo_energy


def source_cell():
    path=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round174/seed.json'
    return json.loads(path.read_text())['certificates'][0]


def test_complete_integer_cell_and_affine243_composition():
    cell=source_cell();q=tuple(cell['coefficients']);decoder=tuple(cell['decoder_coefficients'])
    audit,_=verify_full_cell(q,decoder)
    assert len(audit['raw_zero_words'])==64 and audit['semantic_shared_trit_groups']==54
    for target in (1,2,242):
        row=compile_leaf(q,decoder,target)
        assert row['variables']==23 and row['auxiliary_bits']==0
        assert row['left_offset']==124 and all(row['left_basis']) and all(row['right_basis'])
        for word in row['expected_raw_zero_words']:
            assert qubo_energy(row['coefficients'],tuple(word>>i&1 for i in range(23)))==0
    with pytest.raises(ValueError,match='unit target'):
        compile_leaf(q,decoder,3)


def test_forged_full_cell_coefficients_and_missing_ports_rejected():
    cell=source_cell();decoder=tuple(cell['decoder_coefficients'])
    with pytest.raises(AssertionError,match='energy separation'):
        verify_full_cell((0,)*79,decoder)
    bad=list(decoder);bad[10]=0
    with pytest.raises(ValueError,match='nonzero-port'):
        verify_full_cell(tuple(cell['coefficients']),tuple(bad))


def test_public_solver_free_constructor_matches_independently_verified_formula():
    from sat_qubo.ternary_radix_qubo import (direct_power_three_affine_unit_product_qubo,
        direct_ternary243_merged_affine_unit_product_qubo,TERNARY243_MERGED_CORRECTION_CELL,
        TERNARY243_MERGED_CORRECTION_DECODER,ternary243_merged_correction_zero_bits,
        direct_power_three_affine_unit_product_qubo_q2,direct_ternary243_recharted_affine_unit_product_qubo)
    row=compile_leaf(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)
    assert len(ternary243_merged_correction_zero_bits())==64
    for target in (1,2,242):
        problem,encoding=direct_ternary243_merged_affine_unit_product_qubo(target)
        generic,generic_encoding=direct_power_three_affine_unit_product_qubo(5,target)
        preferred,preferred_encoding=direct_ternary243_recharted_affine_unit_product_qubo(target)
        assert problem.left_basis==generic.left_basis and generic_encoding.coefficients==preferred_encoding.coefficients
        assert generic.right_basis==preferred.right_basis and max(map(abs,generic_encoding.coefficients))==12
        assert tuple(encoding.coefficients)==tuple(row['coefficients'])
        assert encoding.nsubs==0 and problem.n==23 and len(encoding.zero_witnesses)==256
        assert len({semantic for semantic,_,_ in encoding.zero_witnesses})==162
        assert max(map(abs,encoding.coefficients))==16
    with pytest.raises(ValueError,match='maxQ2'):
        direct_power_three_affine_unit_product_qubo_q2(5)


def test_published_affine243_record_and_gadget_are_directly_usable():
    from sat_qubo.ternary_radix_qubo import direct_ternary243_recharted_affine_unit_product_qubo
    directory=Path(__file__).resolve().parents[1]/'sat_qubo/data'
    rows=json.loads((directory/'qubo_mod_n_eq_k_affine_ternary_compact.json').read_text())['entries']
    assert [r['modulus'] for r in rows]==[81,243]
    record=rows[1];problem,encoding=direct_ternary243_recharted_affine_unit_product_qubo()
    assert tuple(record['coefficients'])==tuple(encoding.coefficients)
    assert tuple(record['left_basis'])==problem.left_basis and tuple(record['right_basis'])==problem.right_basis
    assert record['verification']['assignments']==8388608 and record['verification']['covered_semantics']==162
    assert record['max_abs_coefficient']==12 and record['logical_Ising_metrics']['max_abs_h']==0
    assert not record['uniform_linear_recurrence_proved'] and not record['zero_offset_alternative']['primary_cache_eligible']
    assert 'n=243 k=1' in (directory/'qubo_mod_n_eq_k_affine_ternary_compact.txt').read_text()
    cells=json.loads((directory/'qubo_ternary_mixed_digit_cells.json').read_text())['entries']
    assert len(cells)==5 and cells[-1]['new_exposed_ports']==2
    assert cells[-1]['verification']['assignments']==4096


def test_canonical_next_lift_target_covers_every729_unit_but_is_not_a_qubo_claim():
    from sat_qubo.ternary_radix_qubo import direct_ternary243_merged_affine_unit_product_qubo
    problem,encoding=direct_ternary243_merged_affine_unit_product_qubo()
    covered=set()
    for _semantic,bits,_aux in encoding.zero_witnesses:
        x0=problem.left_offset+sum(w*b for w,b in zip(problem.left_basis,bits[:9]))
        y0=problem.right_offset+sum(w*b for w,b in zip(problem.right_basis,bits[9:]))
        assert (x0*y0-1)%243==0
        sign=1-2*bits[0]
        assert x0%3==y0%3==sign%3
        correction=(-sign*((x0*y0-1)//243))%3
        for new_trit in (-1,0,1):
            x=(x0+243*new_trit)%729
            y=(y0-243*new_trit+243*correction)%729
            assert x*y%729==1
            covered.add((x,y))
    assert len(covered)==486
    # This proves the arithmetic target and coverage, not a two-port
    # quadratic separator, coefficient bound or uniform recurrence.


def test_copy_aware_lex_refinement_matches_archived_whole_cube_proof_without_changing_chart():
    from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER
    directory=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    archive=json.loads((directory/'round187/polished243.json').read_text())['best_certificate']
    assert tuple(archive['merged_cell_coefficients'])==TERNARY243_MERGED_CORRECTION_CELL
    assert tuple(archive['decoder_coefficients'])==TERNARY243_MERGED_CORRECTION_DECODER
    assert archive['verification']['assignments']==8388608
    assert archive['verification']['covered_semantics']==162
    old=json.loads((directory/'round175/ternary243_affine_certificate.json').read_text())
    assert archive['verification']['all_zero_words']==old['verification']['all_zero_words']
    assert (archive['max_abs_coefficient'],archive['nonzero_coefficients'],archive['coefficient_l1'])==(16,85,289)
    assert old['coefficient_l1']==293
