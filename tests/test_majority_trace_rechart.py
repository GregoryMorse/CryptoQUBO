from itertools import product
import numpy as np
from scripts.search_majority_trace_rechart import rewritten_trace,proposals,majority_case
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality


def test_two_majority_coordinate_identities_are_exact_integer_equalities():
    for a,b,c in product((0,1),repeat=3):
        maj=int(a+b+c>=2)
        assert b*c==maj+2*a*b*c-a*b-a*c
        assert 2*a*b*c==a*b+a*c+b*c-maj


def test_uniform_quarter_half_block_replaces_three_product_states_by_two_majorities():
    for half in (2,4,8,64):
        modulus=2*half
        for a,b,c,d in product((0,1),repeat=4):
            low=int(a+b+d>=2);high=int(a*b+c+d>=2)
            for ab_weight,ad_weight in ((0,0),(1,3),(half//2,half+1),(2*half-1,half-1)):
                old=ab_weight*a*b+ad_weight*a*d+(half//2)*b*d+half*c*d+half*a*b*c
                new=(ab_weight-half//2)*a*b+(ad_weight-half//2)*a*d+(half//2)*low+half*high
                assert old%modulus==new%modulus


def test_all_fifty_majority_recharts_keep_complete_units_and_honest30_or31_ports():
    expected={'pair_two':(15,30),'pair_three':(25,31),'cubic_two':(10,31)}
    guaranteed_seeds=0
    for mode,(count,width) in expected.items():
        choices=proposals(mode);assert len(choices)==count
        for variant,partition in choices:
            case=majority_case(variant,partition);leaf=compile_leaf(case['problem'])
            assert copied_quality(leaf)[0]==width
            assert verify_sector_witnesses(case['problem'],leaf)['unit_pairs']==1024
            if 'known_cell_q' in case:
                guaranteed_seeds+=1
                energy=case['integerF']@np.asarray(case['known_cell_q'])
                assert np.all(energy>=(~case['valid']).astype(np.int64))
                assert not np.any(energy[case['selected']])
                assert (variant,partition)==('pair',((0,3,4),(1,),(2,)))
    assert guaranteed_seeds==1  # The other49 arithmetic-valid graphs are NOT feasible seeds.
