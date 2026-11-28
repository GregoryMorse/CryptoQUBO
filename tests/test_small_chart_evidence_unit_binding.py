import pytest
import scripts.archive_small_chart_evidence as archive


def test_archiver_checks_reported_unit_date_not_hardcoded_earlier_date(monkeypatch):
    seen = []
    def command(args, **kwargs):
        seen.append(args)
        return 'inactive\n'
    monkeypatch.setattr(archive.subprocess, 'check_output', command)
    report = dict(limits=dict(path='/sys/fs/cgroup/app.slice/cryptoqubo-compact-20261028-r1728.service'))
    assert archive.require_terminal_campaign(report, 1728) == 'cryptoqubo-compact-20261028-r1728.service'
    assert seen[0][3] == 'cryptoqubo-compact-20261028-r1728.service'


def test_archiver_rejects_live_handle_even_if_report_claims_completion(monkeypatch):
    monkeypatch.setattr(archive.subprocess, 'check_output', lambda *args, **kwargs: 'active\n')
    report = dict(status='complete', limits=dict(path='/x/cryptoqubo-compact-20261028-r1728.service'))
    with pytest.raises(ValueError, match='not terminal'):
        archive.require_terminal_campaign(report, 1728)


def test_archiver_rejects_rebinding_to_a_different_round():
    report = dict(limits=dict(path='/x/cryptoqubo-compact-20261028-r1728.service'))
    with pytest.raises(ValueError, match='requested systemd unit'):
        archive.require_terminal_campaign(report, 1724)
