import json

from scripts.refresh_verified_feasibility_tree import refresh


def test_refresh_audits_the_source_and_does_not_invent_a_root_path(tmp_path):
    source=tmp_path/'before.json'
    source.write_text(json.dumps(dict(nodes=[],edges=[],status='partial',
                                     scope={'grammar':'test','maximum_recorded_modulus':3})))
    output=tmp_path/'after.json'
    exports=tmp_path/'leaves'
    result=refresh(source,output,[3],leaf_output_directory=exports)
    payload=json.loads(output.read_text())
    assert result['nodes']==1 and result['status']=='partial'
    assert not result['all_root_linked']
    assert payload['nodes'][0]['verification']['covered_semantics']==2
    assert payload['nodes'][0]['lineage_status']=='unlinked-verified-certificate'
    assert output.with_suffix('.txt').exists()
    assert json.loads((exports/'mod3_k1.json').read_text())['verification']['covered_semantics']==2
