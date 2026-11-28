from itertools import product
import pytest
from compiler.ambiguous_counter_majority import scalar_parities, signature, blocks
from compiler.sequential_count_block_lift import construct


def test_every_native_cell_zero_has_the_claimed_parity_including_both_aliases():
    for S, w in product(range(7), range(2)):
        expected = int(S >= 2) ^ (int(2 <= S <= 4)*w)
        declared = scalar_parities(S, w)
        native = []
        for u, v, z in product(range(2), repeat=3):
            r, t = S-2*u-3*v, u+v+w-2*z
            E = r*(r-1)//2+t*(t-1)//2
            assert E >= 0
            if not E:
                native.append((u, v, z, u ^ v ^ z))
        assert set(native) == set(declared)
        assert {row[-1] for row in native} == {expected}
        assert len(native) == (2 if S == 3 else 1)


def test_packed_signature_matches_all_counts_and_both_wire_values():
    rows = list(product(range(4), repeat=2))
    packed = lambda values: sum(v << i for i, v in enumerate(values))
    G, D = signature(*(packed((row[j] >> b) & 1 for row in rows)
                        for j in range(2) for b in range(2)), (1 << len(rows))-1)
    for i, (a, b) in enumerate(rows):
        for w in range(2):
            assert {r[-1] for r in scalar_parities(a+b, w)} == {(G >> i & 1) ^ ((D >> i & 1)*w)}
    with pytest.raises(ValueError):
        signature(2, 0, 0, 0, 1)


def test_ambiguous_blocks_are_not_accepted_by_the_unique_binary_verifier():
    parent = dict(variables=1, modulus=4, target=1)
    program = blocks(1, [0, 3], [0, 1], [[0, 2]])
    assert program == [dict(form=[0, 3], weights=[2, 3]),
                       dict(form=[0, 1, 1, 1], weights=[2]),
                       dict(form=[0, 2, 0, 0, 0], weights=[2])]
    with pytest.raises(ValueError, match='binary'):
        construct(parent, program, [0, 1])


def test_majority_only_output_and_reflection_keep_every_alias():
    for a, b in product(range(4), repeat=2):
        for include in (False, True):
            G, D = signature(a & 1, a >> 1, b & 1, b >> 1, 1,
                             include_counter_parity=include)
            for w in range(2):
                values = {r[-1] if include else r[2] for r in scalar_parities(a+b, w)}
                reflected = {r[-1] if include else r[2] for r in scalar_parities(6-a-b, 1-w)}
                assert values == {G ^ (D*w)}
                assert reflected == {1 ^ v for v in values}
    with pytest.raises(ValueError):
        signature(0, 0, 0, 0, 1, include_counter_parity=1)
