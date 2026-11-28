from itertools import product
import numpy as np
from compiler.bridge_count_band import reduction_table, bridge_parity, verify_centered_form
from compiler.non_dyadic_count_packets import zero_codes


def test_all_scalar_complement_cases_reduce_or_are_the_centered_exception():
    rows = reduction_table()
    assert len(rows) == 26
    exceptions = []
    for row in rows:
        support = row['scalar_support']
        for s in support:
            assert bridge_parity(s) ^ bridge_parity(row['complement_sum']-s) == row['complement_difference']
        if row['kind'] == 'canonical_carry_geometry':
            f = row['transform']
            for s in support:
                t = f['sign']*s+f['shift']
                assert t % f['divisor'] in (0, 1)
                assert ((t//f['divisor']) & 1) ^ f['output_flip'] == bridge_parity(s)
        elif row['kind'] == 'centered_bridge_only_unexcluded_case':
            exceptions.append((row['complement_sum'], row['complement_difference']))
        else:
            assert len({bridge_parity(s) for s in support}) <= 1
    assert exceptions == [(6, 0)]


def test_six_input_centered_relation_has_correct_parity_and_all_safe_aliases():
    B = np.asarray(list(product((0, 1), repeat=6)), dtype=np.int64)
    target = ((B.sum(axis=1) >= 2) & (B.sum(axis=1) <= 4)).astype(np.int64)
    assert verify_centered_form(B, target, [0, *([1]*6)])
    for values, t in zip(B, target):
        codes = zero_codes(int(values.sum()), (2, 3))
        assert codes and all(code.bit_count() % 2 == t for code in codes)
    assert not verify_centered_form(B, 1-target, [0, *([1]*6)])
