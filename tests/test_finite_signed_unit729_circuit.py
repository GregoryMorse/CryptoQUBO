from sat_qubo.ternary_unit_chart import (
    canonical_unit27_parent_leaf,signed_trit_product_states,signed_trit_square_product_state,
    _unit729_unverified_record,encode_unit729,coupled_signed_trit_products_cell,_unit729_coupled_unverified_record)
from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.shared_inverse_leaf import residues,metrics,compile_shared_inverse_leaf,restrict_coefficients,complement_shared_leaf,inverse_leaf_fingerprint


def test_new_square_product_carry_is_one_MAJ3_and_has_exact_mod3_readout():
    for word in canonical_unit27_parent_leaf()['verification']['all_zero_words']:
        bits=[word>>i&1 for i in range(5)];a,b,c,d,e=bits
        h,i,C=signed_trit_product_states(bits);G=signed_trit_square_product_state(bits)
        assert G==int(a+b+e>=2)
        assert((c-b)**2*(d+e-1)-(-1+a-b+c+e-h-i+C+G))%3==0


def test_finite729_all_unit_witnesses_and_inverse_series_are_constructive():
    # This is a witness/domain check, NOT the independent whole-cube audit.
    leaf=_unit729_unverified_record();seen=set()
    for a in range(729):
        if a%3==0:continue
        bits=encode_unit729(a);seen.add(bits)
        assert residues(leaf,bits)==(a,pow(a,-1,729))
        assert qubo_energy(leaf['coefficients'],bits)==0
    assert len(seen)==486
    assert leaf['variables']==22 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxh']==0 and metrics(leaf)['quadratic_terms']==72
    assert 'verification'not in leaf


def test_coupled_product_cell_reproduces_the_verified243_source_restriction():
    cell=coupled_signed_trit_products_cell();source=compile_shared_inverse_leaf(243,coefficient_cap=3)
    aliases=[(i,0,1)for i in range(7)]+[(None,0,0),(None,0,0),(7,0,1),(8,0,1),(9,0,1),(10,1,-1),(11,0,1)]
    assert tuple(cell['coefficients'])==restrict_coefficients(source['coefficients'],aliases,12)
    assert len(cell['all_zero_words'])==54 and cell['full_cube_assignments_checked']==4096


def test_promised_majority_resubstitution_and_coupled729_witnesses():
    leaf=_unit729_coupled_unverified_record()
    for value in range(729):
        if value%3==0:continue
        b=encode_unit729(value)
        assert b[21]==int(b[1]+b[4]+b[13]>=2)
        assert qubo_energy(leaf['coefficients'],b)==0
        assert residues(leaf,b)==(value,pow(value,-1,729))


def test_published729_Q5_variant_is_preserved_and_reproducible_without_a_solver():
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_variant, shared_inverse_portfolio
    prior=shared_inverse_portfolio(include_adapter_variants=True)[729].values()
    leaf=compile_shared_inverse_variant(next(e for e in prior if e['variables']==22),coefficient_cap=5)
    raw=_unit729_coupled_unverified_record()
    expected=complement_shared_leaf(raw,leaf['selected_complement_gauge_word'])
    assert inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(expected)
    assert leaf['variables']==22 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==5 and metrics(leaf)['maxh']==0
    assert metrics(leaf)['quadratic_terms']==74
    assert leaf['verification']['complete_cube_assignments']==4194304
    assert leaf['verification']['unit_pairs']==486


def test_previous729_collective_precision_leaf_is_preserved():
    from sat_qubo.ternary_unit_chart import _unit729_precision21_unverified_record,collective_ternary_precision_cell
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_variant, shared_inverse_portfolio
    candidates=shared_inverse_portfolio(include_adapter_variants=True)[729].values()
    leaf=compile_shared_inverse_variant(next(e for e in candidates if e['variables']==21))
    expected=complement_shared_leaf(_unit729_precision21_unverified_record(collective_ternary_precision_cell()),leaf['selected_complement_gauge_word'])
    assert inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(expected)
    assert leaf['variables']==21 and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==8 and metrics(leaf)['maxh']==0
    assert metrics(leaf)['quadratic_terms']==78
    assert leaf['verification']['complete_cube_assignments']==2097152
    assert leaf['verification']['unit_pairs']==486


def test_compact729_unit_target_scaling_preserves_offsets_and_all_inverse_pairs():
    import pytest
    parent=compile_shared_inverse_leaf(729);scaled=compile_shared_inverse_leaf(729,2)
    assert scaled['coefficients']==parent['coefficients']
    assert scaled['right_offset']==2*parent['right_offset']%729
    pairs={residues(scaled,[(word>>i)&1 for i in range(parent['variables'])])
           for word in parent['verification']['all_zero_words']}
    assert pairs=={(a,2*pow(a,-1,729)%729)for a in range(729)if a%3}
    with pytest.raises(ValueError,match='unit targets'):compile_shared_inverse_leaf(729,3)
