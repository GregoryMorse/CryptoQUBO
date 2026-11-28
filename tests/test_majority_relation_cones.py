import itertools
import numpy as np
from compiler.majority_cell_orientation import cell_coefficients
from scripts.polish_majority_relation_cones import local_features, recover


def test_exact_local_certificate_accepts_rational_cells_and_rejects_rounding():
    F = local_features(); z = np.asarray([(w >> 3) == int((w & 7).bit_count() >= 2) for w in range(16)])
    q = cell_coefficients(4, 3, [0, 1, 2], 0)
    proof = recover([np.asarray(q, dtype=float)], q, [list(range(11))], [z], [F])
    assert proof['denominator'] == 1 and proof['coefficientwise_global_assembly_exact']
    bad = q.copy(); bad[0] += 1
    assert recover([np.asarray(q, dtype=float)], bad, [list(range(11))], [z], [F]) is None


def test_joint_six_coordinate_cube_matches_the_conjunction():
    F = local_features(6)
    assert F.shape == (64, 22)
    for word, row in enumerate(F):
        bits = [word >> i & 1 for i in range(6)]
        assert list(row[:6]) == bits
        assert list(row[6:-1]) == [bits[i] * bits[j] for i, j in itertools.combinations(range(6), 2)]
