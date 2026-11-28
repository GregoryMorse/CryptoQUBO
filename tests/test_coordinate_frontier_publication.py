import hashlib,json
import pytest
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
import scripts.publish_verified_coordinate_frontiers as publisher


def test_wrong_reviewed_cap_result_fails_before_any_catalog_write(tmp_path,monkeypatch):
    leaf=free_signed_unit9_leaf();payload=dict(entries=[leaf])
    shared=tmp_path/'shared.json';profile=tmp_path/'Q2.json'
    encoded=json.dumps(payload).encode();shared.write_bytes(encoded);profile.write_bytes(encoded)
    monkeypatch.setattr(publisher,'SHARED_CATALOG',shared)
    monkeypatch.setattr(publisher,'SHARED_MAXQ2_CATALOG',profile)
    review=tmp_path/'review.json'
    review.write_text(json.dumps(dict(source_shared_sha256=hashlib.sha256(encoded).hexdigest(),
        source_shared_maxQ2_sha256=hashlib.sha256(encoded).hexdigest(),primary_results={},maxQ2_results={},
        API_checks=[dict(modulus=9,cap=2,variables=999,maxQ=999)])))
    output=tmp_path/'promotion.json'
    with pytest.raises(ValueError,match='before any catalog mutation'):
        publisher.run(review,[],[],output)
    assert shared.read_bytes()==encoded and profile.read_bytes()==encoded
    assert not output.exists() and not(tmp_path/'catalog_before_coordinate_frontiers').exists()
