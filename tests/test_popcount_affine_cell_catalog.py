import copy
import json
from pathlib import Path
import pytest
from compiler.popcount_affine_cell_catalog import build,verify


@pytest.fixture(scope='module')
def payload():return build()


def test_complete_signed_weighted_offset_family_has_verified_uniform_integer_maps(payload):
    checked=verify(payload)
    assert checked['raw_cells_covered']==896 and checked['verified_classes']==76
    assert checked['exact_integer_forward_reverse_maps']==1792
    assert all(e['variables']==6 and e['new_output_variables']==2 for e in payload['entries'])


def test_changed_coordinate_identity_or_graph_polynomial_is_rejected(payload):
    changed=copy.deepcopy(payload);changed['equivalence_witnesses'][0]['member_from_representative']['carry_matrix'][0][0]+=1
    with pytest.raises(ValueError):verify(changed)
    changed=copy.deepcopy(payload);changed['entries'][0]['coefficients'][-1]+=1
    with pytest.raises(ValueError):verify(changed)


def test_generated_catalog_replays_and_has_exactly_the_derived_class_set(payload):
    path=Path(__file__).resolve().parents[1]/'sat_qubo/data/qubo_popcount_relation_cells.json'
    stored=json.loads(path.read_bytes());verify(stored)
    assert stored['entries']==payload['entries']and stored['equivalence_witnesses']==payload['equivalence_witnesses']
