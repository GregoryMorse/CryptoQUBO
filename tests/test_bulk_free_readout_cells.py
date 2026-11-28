from itertools import combinations, combinations_with_replacement, product
import random
from compiler.bulk_free_readout_cells import product_labels, best_exchange, truth_for
from compiler.costed_cell_cosets import best_exchange as direct_join
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def source():
    physical = [sum((r >> j & 1) << r for r in range(16)) for j in range(4)]
    affine = [65535, *physical]; a, b, c, d = physical
    first, second = a & b & c, a & b & d
    old = [first, second, (a & b) ^ (c & d) ^ first ^ second]
    return affine, old, physical


def test_compressed_labels_match_every_complete_native_cell():
    affine, old, wires = source(); labels = product_labels(affine, old, wires)
    span = BinarySpan(tuple([*affine, *old]))
    q, c = labels['q'], labels['c']; by_compressed = {}
    for kind, indices in [('AND', p) for p in combinations_with_replacement(range(4), 2)]+[
            ('MAJ', p) for p in combinations(range(4), 3)]:
        truth = truth_for(dict(kind=kind, wire_indices=indices), wires)
        rem, coord = span.reduce(truth)
        i, j = indices[:2]; compressed, expected_coord = q[i][j], c[i][j]
        if kind == 'MAJ':
            k = indices[2]; compressed ^= q[i][k] ^ q[j][k]; expected_coord ^= c[i][k] ^ c[j][k]
        assert expected_coord == coord
        if compressed in by_compressed:
            assert by_compressed[compressed] == rem
        by_compressed[compressed] = rem
    assert len(set(by_compressed.values())) == len(by_compressed)


def test_bulk_exact_sorted_join_matches_direct_truth_join_for_random_old_bases():
    affine, initial, wires = source(); rng = random.Random(2168)
    for trial in range(30):
        old = initial if trial == 0 else [rng.randrange(65536) for _ in range(3)]
        if len(BinarySpan(tuple([*affine, *old])).basis) != 8:
            continue
        descriptions = [dict(kind='AND', wire_indices=p) for p in combinations_with_replacement(range(4), 2)]
        descriptions += [dict(kind='MAJ', wire_indices=p) for p in combinations(range(4), 3)]
        direct = direct_join(affine, old, [(truth_for(v, wires), 1, v) for v in descriptions])
        bulk = best_exchange(affine, old, wires, seconds=2)
        assert bulk['iterator_completed'] and bulk['cells_filled'] == 14
        assert bulk['best_variable_gain'] == direct['best_variable_gain']
        if trial == 0:
            assert bulk['best_variable_gain'] == 1
    limited = best_exchange(affine, initial, wires, maximum_records=1)
    assert not limited['iterator_completed'] and limited['best'] is None


def test_MAJ_native_graph_and_all_literal_polarities_are_same_affine_coset():
    bits = list(product(range(2), repeat=3))
    physical = [sum(row[j] << i for i, row in enumerate(bits)) for j in range(3)]
    span = BinarySpan(tuple([255, *physical])); base = truth_for(dict(kind='MAJ', wire_indices=[0, 1, 2]), physical)
    for phase in range(8):
        wires = [p ^ (255 if phase >> j & 1 else 0) for j, p in enumerate(physical)]
        assert span.reduce(base ^ truth_for(dict(kind='MAJ', wire_indices=[0, 1, 2]), wires))[0] == 0
    for a, b, c, z in product(range(2), repeat=4):
        r = a+b+c-2*z; E = r*(r-1)//2
        assert E >= 0 and (E == 0) == (z == int(a+b+c >= 2))
