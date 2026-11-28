from pathlib import Path
import copy
import json
import pytest
from scripts.probe_lowerQ_parent_lookahead import validate_variant,raw_variant,VARIANT_FP,PARENT_FP
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def source():
    p=Path(__file__).resolve().parents[1]/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    data=json.loads(p.read_bytes())
    return next(e for e in data['coefficient_frontier_variants'] if inverse_leaf_fingerprint(e)==VARIANT_FP)


def test_preserved_variant_has_same_verified35_port_parent_but_distinct_state_basis():
    leaf=source()
    assert validate_variant(leaf,PARENT_FP)
    assert leaf['variables']==43 and len(leaf['affine_port_lift']['forms'])==7


def test_changed_parent_or_polynomial_cannot_be_silently_reused():
    leaf=source()
    with pytest.raises(ValueError):validate_variant(leaf,'0'*64)
    changed=copy.deepcopy(leaf);changed['coefficients'][0]+=1
    with pytest.raises(ValueError):validate_variant(changed,PARENT_FP)


def test_reviewed_gauge_is_undone_before_inherited_parent_forms_are_reused():
    leaf=source();raw=raw_variant(leaf)
    assert raw['variables']==43 and raw['affine_port_lift']['coordinate_complement']==0
    assert inverse_leaf_fingerprint(raw)!=inverse_leaf_fingerprint(leaf)
    changed=copy.deepcopy(leaf);changed['affine_port_lift']['coordinate_complement']^=1
    with pytest.raises(ValueError):raw_variant(changed)
