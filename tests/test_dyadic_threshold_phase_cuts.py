import numpy as np
import pytest
from scripts.scan_dyadic_threshold_phase_cuts import phase_labels,integer_threshold_ray,verify_threshold_certificate,covered_phases


def xor_case():
    affine=np.asarray(((1,0,0),(1,0,1),(1,1,0),(1,1,1)),dtype=np.int8)
    labels=np.asarray((0,1,1,0),dtype=np.int8)
    return affine,labels


def test_exact_xor_threshold_contradiction_has_no_floating_point_dependency():
    affine,labels=xor_case();proof=integer_threshold_ray(affine,labels,np.ones(4))
    assert proof is not None and verify_threshold_certificate(affine,proof)==4
    assert proof['weights']==[1,1,1,1]


def test_no_false_certificate_for_a_valid_and_threshold():
    affine,_=xor_case();labels=np.asarray((0,0,0,1),dtype=np.int8)
    assert integer_threshold_ray(affine,labels,np.ones(4)) is None


def test_phase_block_cover_is_exact_and_constant_complement_is_only_a_gauge():
    affine,carry=xor_case();masks,labels=phase_labels(affine,carry)
    assert list(masks)==[0,1,2,3]
    proof=integer_threshold_ray(affine,carry,np.ones(4))
    assert list(masks[covered_phases(labels,proof)])==[0]
    # Complementing the OUTPUT preserves threshold infeasibility; adding
    # BOTH input parity bits instead turns this XOR into constant0.
    assert integer_threshold_ray(affine,1-carry,np.ones(4)) is not None
    assert integer_threshold_ray(affine,labels[3],np.ones(4)) is None
    assert integer_threshold_ray(affine,labels[1],np.ones(4)) is None


def test_tampered_rays_never_become_negative_results():
    affine,labels=xor_case();proof=integer_threshold_ray(affine,labels,np.ones(4))
    for bad in (dict(proof,weights=[1,1,1,2]),dict(proof,labels=[0,0,1,0]),dict(proof,rows=[0,0,2,3]),
                dict(proof,weights=[1,-1,1,1])):
        with pytest.raises(ValueError):verify_threshold_certificate(affine,bad)


def test_exact_ray_can_cover_many_phases_without_solving_them():
    affine,carry=xor_case()
    # Add three repeated ZERO old coordinates: eight affine masks share the
    # same label pattern, all rejected by this one exact integer certificate.
    affine=np.column_stack((affine,np.zeros((4,3),dtype=np.int8)))
    masks,labels=phase_labels(affine,carry);proof=integer_threshold_ray(affine,carry,np.ones(4))
    assert covered_phases(labels,proof).sum()==8
