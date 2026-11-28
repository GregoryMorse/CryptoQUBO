from itertools import product
from compiler.binary_counter_signature import signature, blocks


def test_every_native_binary_counter_code_and_packed_signature():
    rows = list(product(range(4), repeat=2)); pack = lambda seq: sum(v << i for i, v in enumerate(seq))
    G, D = signature(*(pack(row[j] >> b & 1 for row in rows) for j in range(2) for b in range(2)), 65535)
    for i, (a, b) in enumerate(rows):
        for w in range(2):
            zeros = []
            for u, v in product(range(2), repeat=2):
                r = a+b+w-2*u-4*v; E = r*(r-1)//2
                assert E >= 0
                if E == 0:
                    zeros.append((u, v))
                    assert u ^ v == (G >> i & 1) ^ ((D >> i & 1)*w)
            assert len(zeros) == 1


def test_binary_reflection_changes_wire_not_output_parity():
    for a, b in product(range(4), repeat=2):
        g, d = signature(a & 1, a >> 1, b & 1, b >> 1, 1)
        reflected_g, reflected_d = signature((3-a) & 1, (3-a) >> 1, (3-b) & 1, (3-b) >> 1, 1)
        assert reflected_g == g ^ d and reflected_d == d


def test_two_counter_outputs_are_both_counted_without_a_gate():
    assert blocks(1, [0, 3], [0, 1], [[0, 2]]) == [
        dict(form=[0, 4], weights=[2, 4]), dict(form=[0, 2, 0, 0], weights=[2])]
