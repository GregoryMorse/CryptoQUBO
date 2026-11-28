import hashlib
import json
import pytest


def test_partial_replay_accepts_json_array_roundtrip_but_rejects_coefficient_changes(tmp_path,monkeypatch):
    from scripts import audit_wire_retirement_slices as module
    original=tmp_path/'source.json';reference=tmp_path/'reference.json';source=tmp_path/'wires.json'
    original.write_text(json.dumps(dict(cases=[dict(case=dict(width=2))])));reference.write_text('{}')
    wire=dict(case_index=0,axis=0,phase=0,matched_zero_words=(0,3),partial_coefficients=(1,1,-2,0),missing_inherited_words=0)
    source.write_text(json.dumps(dict(source=str(original),reference=str(reference),
        source_sha256=hashlib.sha256(original.read_bytes()).hexdigest(),
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),slices=[wire])))
    monkeypatch.setattr(module,'rebuild',lambda *args:dict(slices=[wire]))
    class Oracle:
        def __init__(self,case):pass
        def scan(self,q,exact):
            assert exact and q==[1,1,-2,0]
            return [],dict(status='verified',all_zero_words=(0,3))
    monkeypatch.setattr(module,'HalfCubeOracle',Oracle)
    result=module.run(source,tmp_path/'audit.json')
    assert result['audits'][0]['complete_leaf'] is False
    assert not result['public_catalog_mutated']
    wire['partial_coefficients']=(1,2,-2,0)
    with pytest.raises(ValueError,match='coefficients or required witnesses changed'):
        module.run(source,tmp_path/'audit_bad.json')
