from itertools import product
from scripts.search_trace_product_polarities import polarity_case,polarity_classes
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality


def test_exact_product_corner_decoder_identity_on_every_boolean_assignment():
    for a,b,c,d in product((0,1),repeat=4):
        z=(a^c)*(b^d)
        assert a*b==(1-2*c)*(1-2*d)*z+d*a+c*b-c*d


def test_all128_product_corner_classes_are_distinct_and_preserve_exact_26_ports():
    rows=polarity_classes()
    assert len(rows)==len(set(rows))==128
    for corners in rows:
        case=polarity_case(corners)
        leaf=compile_leaf(case['problem'])
        assert copied_quality(leaf)[0]==26
        assert verify_sector_witnesses(case['problem'],leaf)['unit_pairs']==512
