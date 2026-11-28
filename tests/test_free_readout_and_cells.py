from itertools import product
import numpy as np
from compiler.free_readout_and_cells import cells, form
from compiler.costed_cell_cosets import best_exchange
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def pack(values):
    return sum(int(v) << i for i, v in enumerate(values))


def test_AND_root_is_globally_nonnegative_and_has_exact_native_graph():
    for a, b, z in product(range(2), repeat=3):
        r = a+b-2*z; E = r*(r-1)//2
        assert E >= 0 and (E == 0) == (z == a*b)


def test_readout_polarities_preserve_quotient_but_not_count_center():
    B = np.asarray(list(product(range(2), repeat=2)), dtype=np.int64)
    wires = [dict(form=[0, 1, 0], truth=pack(B[:, 0])), dict(form=[0, 0, 1], truth=pack(B[:, 1]))]
    A = np.column_stack((np.ones(4, dtype=np.int64), B)); affine = BinarySpan((15, *map(pack, B.T)))
    bank = list(cells(wires, 2, 15)); assert len(bank) == 3
    canonical = wires[0]['truth'] & wires[1]['truth']
    for phase in range(4):
        S = A @ np.asarray(form(wires, [0, 1], phase=phase))
        assert 2*form(wires, [0, 1], phase=phase)[0]+sum(form(wires, [0, 1], phase=phase)[1:]) == 2
        truth = pack(S//2)
        assert affine.reduce(truth ^ canonical)[0] == 0


def test_real_free_readout_AND_pair_cancels_outside_cosets_and_retires_three():
    B = np.asarray([[w >> j & 1 for j in range(4)] for w in range(16)], dtype=np.int64)
    a, b, c, d = B.T
    wires = [dict(form=[0]+[int(i == j) for j in range(4)], truth=pack(B[:, i])) for i in range(4)]
    first, second, target = a*b*c, a*b*d, (a*b) ^ (c*d)
    old = [pack(first), pack(second), pack(target ^ first ^ second)]
    affine = [(1 << 16)-1, *map(pack, B.T)]; span = BinarySpan(tuple([*affine, *old]))
    assert span.reduce(pack(a*b))[0] and span.reduce(pack(c*d))[0]
    result = best_exchange(affine, old, cells(wires, 4, (1 << 16)-1))
    assert result['iterator_completed'] and result['best_variable_gain'] == 1
    assert result['best']['retired'] == 3 and result['best']['output_cost'] == 2
