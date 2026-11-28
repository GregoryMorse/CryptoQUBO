import itertools

import pytest
import numpy as np

from sat_qubo.integer_qubo_rechart import integer_coordinate_pullback,boolean_coordinate_gauge,permute_qubo_coordinates
from sat_qubo.modular_qubo import qubo_energy
from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL as Q
from scripts.rechart_ternary243_state_window import solver_free_integer_state_shear


@pytest.mark.parametrize('signs,offset',[((1,-1),0),((1,1),-1),((-1,-1),1),((-1,1),0)])
def test_arbitrary_width_signed_integer_pullback_is_nonnegative_and_has_exact_boolean_zero_preimage(signs,offset):
    # Q=(x0-x1)^2+(x1-x2)^2+(x2-x3)^2, encoded multilinearly.
    q=(1,2,2,1,-2,0,0,-2,0,-2,0)
    transformed,proof=integer_coordinate_pullback(q,1,((0,signs[0]),(3,signs[1])),offset)
    for bits in itertools.product((0,1),repeat=4):
        old=list(bits);old[1]=bits[1]-signs[0]*bits[0]-signs[1]*bits[3]-offset
        energy=qubo_energy(transformed,bits)
        assert energy>=0
        if old[1] not in (0,1):assert energy>=1
        else:assert energy==qubo_energy(q,old)
        assert (energy==0)==(old[1] in (0,1) and qubo_energy(q,old)==0)
    assert proof['variables_added']==0 and not proof['coefficient_solver_used']


def test_general_compiler_exactly_reproduces_verified_twelve_port_special_case():
    old,_=solver_free_integer_state_shear(Q,(10,2,7))
    generic,_=integer_coordinate_pullback(Q,10,((2,1),(7,-1)))
    assert generic==old


def test_boolean_gauge_and_permutation_preserve_every_energy_exactly():
    q=(1,2,2,1,-2,0,0,-2,0,-2,0);mask=(1,0,1,0);order=(3,1,0,2)
    gauged=boolean_coordinate_gauge(q,mask);permuted=permute_qubo_coordinates(q,order)
    for bits in itertools.product((0,1),repeat=4):
        assert qubo_energy(gauged,bits)==qubo_energy(q,tuple(a^b for a,b in zip(bits,mask)))
        old=[0]*4
        for i,j in enumerate(order):old[j]=bits[i]
        assert qubo_energy(permuted,bits)==qubo_energy(q,old)


def test_non_integer_coefficients_and_noninvertible_coordinate_requests_rejected():
    with pytest.raises(ValueError,match='integer'):
        integer_coordinate_pullback((1.,1,1,0,0,0,0),0,((1,1),(2,-1)))
    with pytest.raises(ValueError,match='distinct'):
        integer_coordinate_pullback((1,1,1,0,0,0,0),0,((1,1),(1,-1)))
    with pytest.raises(ValueError,match='permutation'):
        permute_qubo_coordinates((1,1,1,0,0,0,0),(0,0,2))


def test_prime_census_retained_charts_match_entire_integer_cube_and_complete_semantics(tmp_path):
    from scripts.census_catalog_integer_recharts import census
    from scripts.polish_streaming_fixed_leaf import separate,side_residues
    report=census(5,tmp_path/'census.json')
    assert report['source_verification']['covered_semantics']==4
    assert not report['primary_catalog_mutated'] and not report['coefficient_solver_used']
    assert report['distinct_charts']>0
    for row in report['retained_candidates']:
        lv=(side_residues(row['left_basis'],5)+row['left_offset'])%5
        rv=(side_residues(row['right_basis'],5)+row['right_offset'])%5
        bad,audit=separate(row['coefficients'],lv,rv,5,1,exact=True)
        assert not bad and audit['status']=='verified' and audit['covered_semantics']==4
        assert audit['all_zero_words']==row['expected_raw_zero_words']
        assert all(row['left_basis']) and all(row['right_basis'])
        if row['primary_zero_offset_eligible']:
            assert row['left_offset']==row['right_offset']==0
            assert set(map(int,lv))==set(map(int,rv))==set(range(5))
