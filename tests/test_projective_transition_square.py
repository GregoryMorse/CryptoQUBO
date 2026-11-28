from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.census_arbitrary_projective_feature import binary_kernel, project
from scripts.fit_projective_transition_cells import Cell
from scripts.certify_transition_bank_exclusions import exact_circuit


def test_finite_field_projection_and_binary_kernel_against_exhaustion():
    M=np.array(((1,4),(3,1),(0,1),(2,2)),dtype=np.int64)
    p=5
    left,solve=project(M,p)
    weights=np.array((1,2,1,4),dtype=np.int64)
    rows,free=binary_kernel(left*weights%p,p,{})
    actual={tuple(map(int,x)) for x in rows}
    image={tuple(M@x%p) for x in product(range(p),repeat=M.shape[1])}
    expected={x for x in product((0,1),repeat=len(weights)) if tuple(np.array(x)*weights%p) in image}
    assert actual==expected
    for v in actual:
        b=np.array(v)*weights%p
        assert np.all((M@solve@b-b)%p==0)


def test_exact_farkas_cert_on_xor_bank():
    care={u:{u.bit_count()&1} for u in range(4)}
    fit=exact_circuit(Cell(2,1,care),care)
    assert fit['status']=='exact_contradiction' and fit['positive_floor']>0


def test_transition_typed_replay_matches_independent_full_cube():
    p=Path(__file__).resolve().parents[1]/'research_results'/'compact_campaign_20261001'/'round2822'
    case=json.loads((p/'transition529_control.json').read_bytes())
    leaf=case['leaf']; proof=verify_shared_leaf_certificate(leaf)
    assert leaf['auxiliary_bits']==0 and leaf['variables']==40
    assert proof['unit_pairs']==506
    assert case['independent']['assignments']==1<<40
    bad=dict(leaf,right_offset=leaf['right_offset']+1)
    with pytest.raises(ValueError,match='changed transition field'):
        verify_shared_leaf_certificate(bad)
