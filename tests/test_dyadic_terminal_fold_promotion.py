import json
from scripts.promote_dyadic_terminal_fold_cell import promote
from sat_qubo.modular_cache import save_modular_cache,load_modular_cache


def test_finite_compositional_promotion_never_calls_generic_cube_verifier(tmp_path,monkeypatch):
    import scripts.construct_leaf_gap_tree as generic
    def forbidden(*_args,**_kwargs):
        raise AssertionError('36-bit generic cube verification must not run')
    monkeypatch.setattr(generic,'verify_existential_modular_multiplication_qubo',forbidden)
    cache=tmp_path/'cache.json';tree=tmp_path/'tree.json'
    save_modular_cache(cache,{})
    tree.write_text(json.dumps(dict(status='partial',scope={},nodes=[],edges=[])))
    report=promote(cache,tree)
    entry=load_modular_cache(cache)[4096,1,False]
    assert report['selected'] and report['tree_nodes']==1 and report['tree_status']=='partial'
    assert entry[0]+entry[1]==36 and not entry[7] and max(map(abs,entry[6]))==8
    assert len(entry[5])==2048 and not report['root_ancestry_invented']
    published=json.loads(tree.read_text())['nodes'][0]
    assert published['lineage_status']=='unlinked-verified-certificate'
    assert published['verification']['global_assignments_proved']==1<<36
