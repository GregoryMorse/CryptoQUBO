from pathlib import Path
import json
import numpy as np
import pytest
from sat_qubo.modular_cache import load_modular_cache
from scripts.complement_consistent_transversals import source_complement_charts
from scripts.regularize_modular_catalog_coefficients import chosen_semantic_zeros
from scripts.polish_streaming_fixed_leaf import side_residues,features


def test_p59_gain_replaces_an_inconsistent_60zero_chart_with_a_58zero_chart():
    root=Path(__file__).resolve().parents[1]
    old=load_modular_cache(root/'research_results/compact_campaign_20261001/round578/published_main_catalog.json')[59,1,False]
    chosen=set(chosen_semantic_zeros(old,side_residues(old[2],59),side_residues(old[3],59)))
    mask=(1<<18)-1
    assert sum(mask^w not in chosen for w in chosen)==2
    charts=source_complement_charts(old,59)
    assert len(charts)==2
    for chart in charts:
        assert len(chart)==58 and all(mask^w in chart for w in chart)
        assert not np.any(features(chart,18)[1].astype(np.int64)@np.asarray(old[6]))
    current=json.loads((root/'research_results/compact_campaign_20261001/round602/prime59_proof.json').read_text())['legacy_entry']
    assert len(current[5])==58 and len(source_complement_charts(current,59))==1


@pytest.mark.parametrize('modulus',[61,67,73])
def test_three_other_outliers_have_only_two_complete_source_zero_sign_charts(modulus):
    root=Path(__file__).resolve().parents[1]
    entry=load_modular_cache(root/'research_results/compact_campaign_20261001/round578/published_main_catalog.json')[modulus,1,False]
    charts=source_complement_charts(entry,modulus)
    assert len(charts)==2
    n=entry[0]+entry[1];mask=(1<<n)-1
    for chart in charts:
        assert len(chart)==modulus-1 and all(mask^w in chart for w in chart)
        assert not np.any(features(chart,n)[1].astype(np.int64)@np.asarray(entry[6]))
