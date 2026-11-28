from itertools import product
import numpy as np
import pytest
from compiler.threshold_trade_cache import check, recover, TradeCache, equal_class_means


def source():
    B = np.asarray(list(product((0, 1), repeat=2)), dtype=np.int64)
    return B, np.column_stack((np.ones(len(B), dtype=np.int64), B))


def test_XOR_trade_is_exact_and_cannot_reject_AND_labels():
    B, A = source(); H = B[:, 0] ^ B[:, 1]
    certificate = check(A, H, [0, 1, 2, 3], [1, 1, 1, 1])
    assert certificate['signed_coefficients'] == [1, -1, -1, 1]
    assert certificate['exact_strict_separator_contradiction']
    assert check(A, B[:, 0]*B[:, 1], [0, 1, 2, 3], [1, 1, 1, 1]) is None


def test_a_new_nonlinear_coordinate_can_break_an_old_certificate():
    B, A = source(); H = B[:, 0] ^ B[:, 1]
    assert check(A, H, [0, 1, 2, 3], [1]*4) is not None
    augmented = np.column_stack((A, B[:, 0]*B[:, 1]))
    assert check(augmented, H, [0, 1, 2, 3], [1]*4) is None
    # Here H=a+b-2*ab is exactly affine after adding the new port.
    assert np.array_equal(augmented @ np.asarray([0, 1, 1, -2]), H)


def test_native_ray_is_only_a_candidate_until_exact_recovery():
    B, A = source(); H = B[:, 0] ^ B[:, 1]
    exact = recover(A, H, np.asarray([1, -1, -1, 1], dtype=float)/3)
    assert exact['weights'] == [1]*4
    assert recover(A, B[:, 0]*B[:, 1], [1, -1, -1, 1]) is None
    with pytest.raises(ValueError):
        check(A, H, [0, 1, 2, 3], [1, 1, 0, 1])


def test_cache_rechecks_new_features_and_changed_labels():
    B, A = source(); H = B[:, 0] ^ B[:, 1]; cache = TradeCache()
    cache.set_features(A); proof = check(A, H, [0, 1, 2, 3], [1]*4)
    cache.add(('example', 0), proof)
    assert cache.find(H, ('example', 0)) is not None
    assert cache.find(1-H, ('example', 0)) is not None
    assert cache.find(B[:, 0], ('example', 0)) is None
    cache.set_features(np.column_stack((A, B[:, 0]*B[:, 1])))
    assert cache.find(H, ('example', 0)) is None


def test_dense_class_centroid_certificate_replays_literal_integer_weights():
    B, A = source(); H = B[:, 0] ^ B[:, 1]
    columns = [sum(int(v) << i for i, v in enumerate(col)) for col in A.T]
    labels = sum(int(v) << i for i, v in enumerate(H))
    proof = equal_class_means(columns, labels, len(B))
    assert proof['class_sizes'] == [2, 2]
    weights = np.where(H == 0, proof['signed_row_weight_by_label'][0], proof['signed_row_weight_by_label'][1])
    assert not np.any(weights @ A)
    assert int(weights.sum()) == 0
    extra = sum(int(v) << i for i, v in enumerate(B[:, 0]*B[:, 1]))
    assert equal_class_means([*columns, extra], labels, len(B)) is None


def test_unbalanced_antipodal_classes_also_have_equal_feature_means():
    B = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64)
    H = np.asarray([int(sum(row) in (0, 3)) for row in B], dtype=np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    columns = [sum(int(v) << i for i, v in enumerate(col)) for col in A.T]
    labels = sum(int(v) << i for i, v in enumerate(H))
    proof = equal_class_means(columns, labels, len(B))
    assert proof['class_sizes'] == [6, 2]
    assert not np.any(np.where(H == 0, 2, -6) @ A)
