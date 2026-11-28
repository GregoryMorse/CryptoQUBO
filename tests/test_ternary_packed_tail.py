import json
from pathlib import Path

import pytest

from scripts.analyze_ternary_packed_tail import partition, verify_refutation


ROUND = (Path(__file__).resolve().parents[1] / "research_results"
         / "compact_campaign_20261001" / "round2788")


def test_complete_five_bit_tail_refutation_uses_exact_integer_duals():
    report = json.loads((ROUND / "packed_tail5_exact_dual.json").read_bytes())
    assert report["radix_charts"] == 351
    assert verify_refutation(report) == 900

    first = report["certificates"][0]
    groups, bad = partition(first["columns"], first["shifts"])
    assert len(groups) == 27 and all(groups) and bad
    first["nonnegative"][0][1] += 1
    with pytest.raises(ValueError, match="exact Farkas contradiction"):
        verify_refutation(report)


def test_replay_rejects_a_partial_census():
    with pytest.raises(ValueError, match="not fully refuted"):
        verify_refutation(dict(width=5, certificates=[]))


def test_three_trit_eight_bit_arithmetic_chart_covers_all_slopes():
    report = json.loads((ROUND / "packed_tail8_first_chart.json").read_bytes())
    columns = report["columns"]
    assert len(columns) == 8
    pts = [tuple(sum(c[j] for k,c in enumerate(columns) if word>>k&1)%m
                 for j,m in enumerate((27,9))) for word in range(256)]
    assert len(report["runs"]) == 32
    for case in report["runs"]:
        for t,shift in enumerate(case["shifts"]):
            assert {d for d,a in pts if (a-t*d)%9==shift} == set(range(27))
