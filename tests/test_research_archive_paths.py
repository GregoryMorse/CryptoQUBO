import pytest
from scripts.archive_collective_relation_evidence import relative_archive_name


def test_archive_names_resolve_relative_paths(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path)
    from pathlib import Path
    assert relative_archive_name(Path('round/a.json'),tmp_path)=='round/a.json'


def test_archive_names_reject_outside_workspace(tmp_path):
    with pytest.raises(ValueError):relative_archive_name(tmp_path.parent/'outside',tmp_path)
