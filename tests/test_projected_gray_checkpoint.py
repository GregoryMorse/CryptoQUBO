from pathlib import Path
import pytest
from scripts.search_projected_gray_count_master import ROOT, checkpoint_name


def test_relative_and_absolute_checkpoint_metadata_names_are_identical(monkeypatch):
    monkeypatch.chdir(ROOT)
    name = 'research_results/compact_campaign_20261001/round2104/gray32768.json'
    assert checkpoint_name(Path(name)) == checkpoint_name(ROOT/name) == name


def test_checkpoint_metadata_cannot_escape_workspace():
    with pytest.raises(ValueError):
        checkpoint_name(ROOT.parent/'outside-checkpoint.json')
