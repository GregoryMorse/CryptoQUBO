import json
import scripts.probe_ternary_high_phase_parent_lifts as portfolio


def test_portfolio_records_paths_without_confusing_relative_and_absolute_roots(tmp_path,monkeypatch):
    def fake_lift(parent,path,**options):
        result=dict(status='unresolved',stages=[],test_stub_NOT_a_solver_result=True)
        path.write_text(json.dumps(result))
        return result
    monkeypatch.setattr(portfolio,'lift',fake_lift)
    output=tmp_path/'phase.json'
    portfolio.run('balanced',output,seconds=80)
    result=json.loads(output.read_text())
    assert result['phases_tested']==result['phases_available']==15
    assert result['best_certificate']is None and not result['global_infeasibility_proved']
    assert all(r['result'].endswith('.json')for r in result['records'])
