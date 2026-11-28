from itertools import product
import time

from compiler.ternary_phase_cells import PHASES, PAIR_MONOMIALS, transform_pair
from compiler.ternary_shifted_series import _cells, _scalar_quadratic
from scripts.scan_ternary_pair_readouts import exact_chart_floor, fits, semantic_states
from scripts.search_two_state_ternary_mod9 import replay_all
import json
from pathlib import Path


def test_all_phase_interpolations():
    coefficients = (2, -3, 5, 6)
    signs = (-1, 1, 0)
    for p, q, swap in product(PHASES, PHASES, (False, True)):
        T = transform_pair(coefficients, p, q, swap, 27)
        for i, j in product(range(3), repeat=2):
            t, u = signs[i], signs[j]
            v, w = signs[p[i]], signs[q[j]]
            if swap:
                v, w = w, v
            assert (sum(c*t**a*u**b for (a,b), c in T.items())
                    - sum(c*v**a*w**b for c, (a,b) in zip(coefficients, PAIR_MONOMIALS))) % 27 == 0


def test_joint_readout_search_recovers_separable_and_shared_weights():
    # Two independent full-rank weighted readouts on a planted section.
    words = (1, 0, 2, 0, 0, 0, 3, 0, 2)
    tables = [[(a*(w & 1)+b*(w >> 1)+i-2*j) % 27
               for (i, j), w in zip(product(range(3), repeat=2), words)]
              for a, b in ((2, 3), (1, 4))]
    found = dict((tuple(w), weights) for w, weights in fits(tables, 3))
    assert found[words] == [[2, 3], [1, 4]]
    _, valid = semantic_states(tables, words, found[words], 27)
    assert valid == set(enumerate(words))


def test_three_state_upper_bound_exposes_exact_signed_product():
    nae, core, maj = _cells()

    def energy(q, *bits):
        return _scalar_quadratic(q, len(bits), sum(b << i for i, b in enumerate(bits)))

    zeros = set()
    for a, b, c, d, e, h, k, carry in product((0, 1), repeat=8):
        u = energy(nae, a,b,c) + energy(nae, a,d,e)
        V = u + energy(core, a,b,c,1-d,e,h,k) + energy(maj, a,1-c,e,carry)
        assert V >= 0
        if V == 0:
            assert u == 0
            assert -1-a+c-e-h+k+3*carry == (2*a-1)*(c-b)*(e-d)
            zeros.add((a,b,c,d,e))
    assert len(zeros) == 18


def test_exact_mod9_negative_receipt():
    root = Path(__file__).resolve().parents[1]
    path = root / 'research_results/compact_campaign_20261001/round2816/two_state_mod9_exact_duals.json'
    assert replay_all(json.loads(path.read_bytes())) == 282


def test_fixed_chart_floor_replays_without_solver():
    root = Path(__file__).resolve().parents[1]
    folder = root / 'research_results/compact_campaign_20261001/round2816'
    receipt = json.loads((folder / 'exact_scaled_private_pair_floor_r11.json').read_bytes())
    actual = exact_chart_floor(11, folder / 'two_state_mod9_exact_duals.json', saved=receipt)
    assert json.loads(json.dumps(actual)) == receipt
    assert actual['total_variables'] == 76
    assert len(actual['scaled_mod9_proofs']) == 7


def test_open_routing_integer_control_has_an_exact_incumbent():
    import numpy as np
    from compiler.projective_qubo import lift_matrix
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, complement_shared_leaf
    from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
    from scripts.optimize_projective_leaf import half_rows
    from scripts.search_joint_radix_cap import open_integer_fit

    source = compile_shared_inverse_leaf(17)
    w = min(source['verification']['all_zero_words'])
    chart = complement_shared_leaf(source,w)
    n = chart['variables']
    root = n-1
    L, subset = lift_matrix(n,root)
    active = set(range(1 << root))
    zeros = {x ^ w for x in source['verification']['all_zero_words']} & active
    Z, _ = half_rows(chart,root,zeros)
    seed = np.asarray(chart['coefficients'])[subset]
    assert np.array_equal(L @ seed, chart['coefficients'])
    oracle = GrayHalfCubeOracle(dict(chart,width=n))
    y, stats, _ = open_integer_fit(chart,root,L,Z,active,seed,16,time.monotonic()+10,oracle,(0,))
    assert np.array_equal(y,seed)
    assert stats['incumbents'] == 1
