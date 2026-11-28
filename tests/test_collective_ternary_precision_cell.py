import numpy as np
import pytest
from scripts.probe_collective_ternary_precision_cell import (
    precision_basis,candidates,conditional_table,parent_coefficients,extend_and_verify)
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.ternary_unit_chart import (
    encode_unit729,collective_ternary_precision_bits,_unit729_precision21_unverified_record,encode_unit729_precision21)
from sat_qubo.shared_inverse_leaf import residues


def test_collective_precision_basis_and_exact_mod9_readouts():
    B,values=precision_basis();assert B.shape==(54,15)and len(set(values))==54
    family,enumeration=candidates()
    assert enumeration['Boolean_functions_enumerated']==1242
    assert enumeration['Boolean_functions_up_to_NOT']==621
    assert enumeration['output_pairs_up_to_NOT_and_swap']==7599
    assert len(family)==enumeration['nonredundant_conditional_LP_cases']
    assert len(family)<=enumeration['distinct_mod9_readouts']
    for record in family[:10]:
        bits,F,valid,words=conditional_table(record)
        assert bits.shape==(216,13)and F.shape==(216,92)
        assert valid[record['required_conditional_rows']].all()


def test_coarse_parent_is_nonnegative_and_has_exactly54_times4_zeroes():
    bits,F=features(range(8192),13);E=F.astype(np.int64)@np.asarray(parent_coefficients())
    assert E.min()==0 and np.count_nonzero(E==0)==216


def test_bad_precision_separator_does_not_pass_the_conditional_oracle():
    family,_=candidates()
    with pytest.raises(ValueError):extend_and_verify(family[0],(0,)*92)


def test_three_carries_have_a_boolean_two_coordinate_precision_readout():
    for value in range(81):
        if value%3==0:continue
        b=encode_unit729(value);P,Q=collective_ternary_precision_bits(b[:7])
        assert P==b[13]and Q==1+b[13]-b[16]-b[21]and Q in(0,1)
        assert(-b[13]+6*b[16]-3*b[21]-(6+5*P+3*Q))%9==0


def test_twenty_one_port_decoder_assembly_only_not_a_feasibility_claim():
    family,_=candidates();cell=dict(family[0],coefficients=[0]*92)
    leaf=_unit729_precision21_unverified_record(cell)
    assert leaf['variables']==21 and leaf['auxiliary_bits']==0 and 'verification'not in leaf
    for value in range(729):
        if value%3==0:continue
        bits=encode_unit729_precision21(value,cell)
        assert len(bits)==21 and residues(leaf,bits)==(value,pow(value,-1,729))


def test_compiled_collective_precision_cell_is_complete_and_has_no_retired_carries():
    from sat_qubo.ternary_unit_chart import collective_ternary_precision_cell
    cell=collective_ternary_precision_cell()
    assert len(cell['coefficients'])==92 and len(cell['all_zero_words'])==54
    assert cell['hidden_coordinates']==0 and cell['full_cube_assignments_checked']==8192
    leaf=_unit729_precision21_unverified_record(cell)
    for value in range(729):
        if value%3==0:continue
        bits=encode_unit729_precision21(value,cell)
        from sat_qubo.modular_qubo import qubo_energy
        assert qubo_energy(leaf['coefficients'],bits)==0
