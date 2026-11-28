import itertools
import numpy as np
import pytest

from scripts.synthesize_affine_parity_relation_cell import audit_cell,cell_geometry,face_candidates
from scripts.probe_dyadic_one_state_chart_lift import embed_parent,phase_masks,restore_parent_penalty
from scripts.probe_dyadic_joint_orbit_lift import geometry,small_control,certificate


def test_any_parity_cell_allows_multiple_correct_zeros_but_no_false_zero():
    g=cell_geometry(0,1)
    # (s-t)^2: both00and11allowed; output XOR is0. Constant LAST.
    q=(0,1,1,0,0,-2,0)
    audit=audit_cell(g,(0,0),q)
    assert audit['zero_output_words']==[[0,3],[0,3]]
    assert audit['wrong_parity_gap']==1
    with pytest.raises(ValueError,match='wrong-parity'):
        audit_cell(g,(0,0),(0,)*7)


def test_affine_phase_changes_the_actual_relation_not_just_metadata():
    g=cell_geometry(0,1)
    # s=x,t=0; Q=(s-x)^2+t, so output parity equals x.
    q=(1,1,1,-2,0,0,0)
    assert audit_cell(g,(0,1),q)['zero_output_words']==[[0],[1]]
    with pytest.raises(ValueError):
        audit_cell(g,(0,0),q)


def test_face_candidates_choose_only_one_correct_witness_per_pattern():
    g=cell_geometry(56190271,5)
    for _name, selected in face_candidates(g):
        assert len(selected)==32 and len(set(map(int,selected)))==32
        assert np.all(g['patterns'][selected]==np.arange(32))
        assert np.all(g['parity'][selected]==g['carry'])


def test_phase_enumeration_is_complete_without_constant_complement_duplicates():
    for width in range(1,7):
        masks=list(phase_masks(width))
        assert sorted(masks)==list(range(1 << width))
        assert [m.bit_count() for m in masks]==sorted(m.bit_count() for m in masks)


def test_domain_restoration_exactly_repairs_negative_outside_values():
    # Verified8parent with two equal2weights: (z0-z1)^2 enforces z0=z1,
    # X=1+2*z0,Y=1+2*z1; zeros cover1and3only, so use a synthetic g solely
    # for the algebraic restoration test (not a certified inverse parent).
    parent=dict(variables=2,coefficients=(1,1,-2,0))
    g=dict(parent=parent,old=2,core=3,states=1)
    assert embed_parent(g)==(1,1,0,-2,0,0,0)
    bare=(-1,-1,0,2,0,0,0)  # negative of parent penalty
    restored,multiplier=restore_parent_penalty(g,bare)
    assert multiplier==2
    assert restored==embed_parent(g)


def test_small_orbit_control_survives_zero_parent_restoration():
    g=geometry(small_control(),1)
    bare=(-1,-1,2,1)
    restored,multiplier=restore_parent_penalty(g,bare)
    assert multiplier==0
    assert certificate(g,(1,1),restored)['verification']['unit_pairs']==4


def test_bad_width_and_unsafe_integer_points_are_rejected():
    with pytest.raises(ValueError):cell_geometry(256,3)
    with pytest.raises(ValueError):cell_geometry(0,6)
    g=geometry(small_control(),1)
    with pytest.raises(ValueError,match='safe integer'):
        restore_parent_penalty(g,(0.0,0,0,0))
