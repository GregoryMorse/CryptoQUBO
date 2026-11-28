import pytest
from compiler.modular_arithmetic_basis import prepare,quotient,proposals


def fixture():
    # x2=x0 XOR x1, so modulo2 it is an affine dependency even though it
    # is NOT a real-affine dependency. This is an arithmetic, not QUBO, test.
    return dict(modulus=2,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=1,
        left_weights=[1,0,1],right_weights=[0,1,1],mapped_source_zero_words=[0,3,5,6],
        arithmetic_only_NOT_a_QUBO=True)


def test_modular_basis_reconstructs_the_full_literal_care():
    chart=fixture();p=prepare(chart)
    assert p['basis_variables']==2 and p['every_source_coordinate_reconstructed_modulo_m']
    q=quotient(chart,p)
    assert q['proposed_variables']==2 and q['energy_identity_claimed']is False
    assert 'coefficients'not in q


def test_prime_power_torsion_is_not_silently_divided_out():
    chart=fixture();chart['modulus']=4
    with pytest.raises(ValueError,match='nonunit torsion'):prepare(chart)


def test_redundant_coordinate_portfolio_is_explicitly_bounded():
    chart=fixture();p,points,complete=proposals(chart,maximum=1)
    assert len(points)==1 and complete is False
    with pytest.raises(ValueError):quotient(chart,p,[0])
