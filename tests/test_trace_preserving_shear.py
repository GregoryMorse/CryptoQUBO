from itertools import product

from compiler.quotient_witness_separator import word_labels
from compiler.trace_preserving_shear import covering_deltas,prepare,shear


def test_one_and_two_literal_arithmetic_shear_masks_match_complete_brute_force():
    decoder=dict(variables=2,modulus=5,left_offset=4,right_offset=4,left_weights=[4,3],right_weights=[3,4])
    geometry=prepare(decoder)
    for axes in ((0,),(1,),(0,1)):
        for flips in range(1<<len(axes)):
            expected={d for d in product(range(5),repeat=len(axes))
                      if set(word_labels(shear(decoder,axes,flips,d)))>={1,2,3,4}}
            assert set(covering_deltas(geometry,axes,flips))==expected
            assert (0,)*len(axes) in expected
