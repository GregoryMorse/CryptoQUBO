from scripts.publish_verified_tree_refresh import logical_tree


def test_tree_comparison_ignores_only_checkpoint_locations_not_certificates():
    a=dict(source='remote',nodes=[dict(coefficients=[1,2])],scope=dict(source_scope=dict(
        current_catalog_refresh=dict(source_sha256='catalog',resumed_exact_source_bound_audit_checkpoints={'3':'pathA'}))))
    b=dict(source='local',nodes=[dict(coefficients=[1,2])],scope=dict(source_scope=dict(
        current_catalog_refresh=dict(source_sha256='catalog',resumed_exact_source_bound_audit_checkpoints={'3':'pathB'}))))
    assert logical_tree(a)==logical_tree(b)
    b['nodes'][0]['coefficients'][0]=3
    assert logical_tree(a)!=logical_tree(b)
