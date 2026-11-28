import copy
from pathlib import Path

import pytest

import scripts.probe_enriched_dyadic_windows as enriched
from scripts.probe_dyadic_coordinate_windows import run as windows


def test_enriched_window_pipeline_keeps_real_parent_and_counts_visible_bits(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(enriched,'ROOT',tmp_path)
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    windows(8,Path('source.json'),parent=parent,seconds=5,maximum=4,per_window=0)
    report=enriched.run(Path('source.json'),Path('enriched.json'),[dict(kind='majority3',axes=[0,1,2])],
        seconds=5,maximum=4,extra_columns=16)
    result=enriched.replay(report)
    assert result['integer_positive_leaves']>=1
    for row in report['records']:
        if row['candidate']is not None:
            assert row['candidate']['variables']<parent['variables']
            assert row['candidate']['auxiliary_bits']==0
    bad=copy.deepcopy(report);bad['enrichment_plans'][0]['dictionary_metadata']['additional_source_basis_dictionary_indices']=[]
    with pytest.raises(ValueError,match='inventory changed'):enriched.replay(bad)
