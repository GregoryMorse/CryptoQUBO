import json
import numpy as np
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics
from scripts.derive_dyadic_contextual_gate_lift import apply_core_gauge
from scripts.dyadic_parent_portfolio import canonical_description,canonical_leaf,descriptor,verify_lift_safe_equivalence,build


def test_canonical_class_is_invariant_under_every_single_coordinate_complement():
    parent=compile_shared_inverse_leaf(512);key,_=canonical_description(parent)
    for i in range(12):
        changed=apply_core_gauge(parent,1<<i);ck,aliases=canonical_description(changed)
        assert ck==key
        proof=verify_lift_safe_equivalence(changed,ck,aliases)
        assert proof['full_semantic_words']==512 and proof['canonical_unit_pairs']==256


def test_new_equal_weight_output_exchange_is_exactly_lift_safe():
    parent=compile_shared_inverse_leaf(512);aliases=tuple((10 if i==9 else 9 if i==10 else i,0,1) for i in range(12))
    changed=canonical_leaf(parent,descriptor(parent,aliases))
    a,_=canonical_description(parent);b,proof_map=canonical_description(changed)
    assert a==b
    assert verify_lift_safe_equivalence(changed,b,proof_map)['full_semantic_bijection_verified']


def test_stale_or_unsupported_interface_cannot_be_pruned():
    parent=compile_shared_inverse_leaf(512)
    bad=dict(parent,left_weights=(*parent['left_weights'][:10],128,parent['left_weights'][11]))
    with pytest.raises(ValueError,match='exchange'):canonical_description(bad)
    with pytest.raises(ValueError):canonical_description(compile_shared_inverse_leaf(256))


def test_complete_finite_portfolio_preserves_all_raw_certificates(tmp_path):
    path=tmp_path/'portfolio.json';record=build(path)
    assert record['raw_realizations']==32 and len(record['entries'])==32
    assert 1<=record['distinct_lift_safe_gauge_classes']<=32
    assert sum(row['raw_realizations'] for row in record['representatives'])==32
    assert record['all_child_affine_phase_equivalences_verified']
    assert not record['global_minimality_proved'] and not record['public_catalog_mutated']
    assert path.with_suffix('.txt').is_file()
    assert all(row['certificate']['variables']==12 and row['certificate']['auxiliary_bits']==0 for row in record['entries'])
    assert min(metrics(row['certificate'])['maxQ'] for row in record['representatives'])==2
    assert json.loads(path.read_text())['raw_realizations']==32
