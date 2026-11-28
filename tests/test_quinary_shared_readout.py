import json
from pathlib import Path

from scripts.probe_quinary_shared_readout import census
from scripts.probe_quinary_shared_separator import chart
from scripts.probe_quinary_sign_switch import axes


def test_exact_three_bit_shared_radix_obstruction():
    result = census(3, seconds=10, limit=1)
    assert result["status"] == "exhausted"
    assert result["weight_multisets"] == 455
    assert result["full_difference_masks"] == 10
    assert result["arbitrary_shift_charts"] == 0


def test_four_bit_top_sign_switch_has_no_eligible_arithmetic_chart():
    assert list(axes(4)) == []


def test_saved_separator_duals_replay_without_optimization_solver():
    path = (Path(__file__).resolve().parents[1] /
            "research_results/compact_campaign_20261001/round2776")
    points = json.loads((path/"readouts.json").read_bytes())["records"][-1]["solutions"]
    records = json.loads((path/"exact_separators.json").read_bytes())["records"]
    assert len(records) == len(points) == 10
    for point, out in zip(points, records):
        _, a, b, groups = chart(point)
        assert out["forced_rows"] == [g[0] for g in groups if len(g) == 1]
        eq = a[out["forced_rows"]]
        proof = out["dual"]
        inequalities, equalities = proof["inequality_weights"], proof["equality_weights"]
        assert all(w >= 0 for _, w in inequalities)
        assert sum(int(b[i])*w for i, w in inequalities) == proof["positive_rhs"] > 0
        assert all(sum(int(a[i, j])*w for i, w in inequalities)
                   + sum(int(eq[i, j])*w for i, w in equalities) == 0 for j in range(a.shape[1]))
