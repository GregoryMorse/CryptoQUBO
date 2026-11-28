from pathlib import Path
from scripts.probe_cached_zero_chart_choice import cached_choices
from sat_qubo.modular_cache import load_modular_cache


def test_prime79_has_exactly_four_actual_cached_choices_two_antipodal():
    root=Path(__file__).resolve().parents[1];entry=load_modular_cache(root/'research_results/compact_campaign_20261001/round952/catalog_after_carry_improvement.json')[79,1,False]
    pairs,charts,ambiguous=cached_choices(entry,79)
    assert len(charts)==4 and len(pairs)==78 and set(ambiguous)=={(67,46),(12,33)}
    mask=(1<<(entry[0]+entry[1]))-1
    assert sum({w^mask for w in chart}==set(chart) for chart in charts)==2
    actual={a+(b<<entry[0]) for a,b,c in entry[5]}
    assert all(set(chart)<=actual and len(set(chart))==78 for chart in charts)
