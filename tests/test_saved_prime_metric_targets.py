import numpy as np
import pytest
from scripts.repair_saved_prime_metric_targets import choose_target, rank_targets, replay_targets, reference_chart_mode
from compiler.inequality_lattice_metric import embedded_target, nearest_coordinates


def test_low_norm_target_precedes_high_norm_target_with_fewer_violations():
    F = np.array([[1, 0, 0], [0, 1, 0]])
    h = np.array([1, 1])
    low = (0, 0, 999)
    high = (10, 10, 0)
    ranked = rank_targets([high, low, low], F, h, 10)
    assert len(ranked) == 2
    assert ranked[0] == ((0, 2, 2), low)
    assert rank_targets([high], F, h, 9) == []


def test_saved_trial_stream_is_replayed_and_corruption_is_rejected():
    B = np.eye(2, dtype=np.int64)
    A = np.array([[1, 1]], dtype=np.int64)
    C = np.c_[B, (A @ B.T).T]
    point = np.array([.2, .7]); old = np.array([1., 2.])
    qr = np.linalg.qr(C.T.astype(float), mode='reduced')
    rng = np.random.default_rng(7); records = []; expected = []
    for sample in range(4):
        target = embedded_target(point, A, 1)
        q = tuple(map(int, nearest_coordinates(C, target, qr,
                      None if sample == 0 else rng) @ B))
        expected.append(q)
        records.append(dict(blend=0, scale=1, sample=sample, maxQ=max(map(abs, q))))
    assert replay_targets(B, C, A, 1, point, old, records, 7) == expected
    records[2]['maxQ'] += 1
    with pytest.raises(ValueError, match='not exactly reproducible'):
        replay_targets(B, C, A, 1, point, old, records, 7)


def test_deficit_policy_never_escapes_the_coefficient_budget():
    ranked = [((350, 74, 80), (1,)), ((380, 20, 20), (2,)),
              ((478, 2, 2), (3,))]
    assert choose_target(ranked, 384, 'budget-deficit')[1] == (2,)
    assert choose_target(ranked, 384, 'norm-first')[1] == (1,)
    assert choose_target(ranked, 349, 'budget-deficit') is None


def test_off_chart_benchmark_needs_explicit_reference_mode_and_zero_blends():
    with pytest.raises(ValueError, match='reference-only'):
        reference_chart_mode({'records': []}, False)
    assert reference_chart_mode({'source_integer_is_reference_only': True,
                                 'records': [{'blend': 0.}]}, False)
    with pytest.raises(ValueError, match='mixed'):
        reference_chart_mode({'source_integer_is_reference_only': True,
                              'records': [{'blend': .125}]}, False)
