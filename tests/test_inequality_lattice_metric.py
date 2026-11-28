import numpy as np
from compiler.inequality_lattice_metric import embed,embedded_target,verify_transform,nearest_coordinates


def test_embedding_measures_actual_inequality_energy_movement():
    B=np.asarray([[1,-1,0],[0,1,-1]],dtype=np.int64)
    A=np.asarray([[1,0,0],[0,1,1]],dtype=np.int64)
    C=embed(B,A,4);z=np.asarray([2,-3])
    assert np.array_equal(z@C,embedded_target(z@B,A,4))
    U=np.asarray([[1,1],[0,1]],dtype=np.int64)
    assert np.array_equal(verify_transform(B,C,U,U@C,A,4),U@B)


def test_metric_transform_rejects_a_proper_sublattice():
    B=np.eye(2,dtype=np.int64);A=np.asarray([[1,1]],dtype=np.int64);C=embed(B,A,2)
    U=np.asarray([[2,0],[0,1]],dtype=np.int64)
    try:verify_transform(B,C,U,U@C,A,2)
    except ValueError:pass
    else:raise AssertionError('non-unimodular sublattice accepted')


def test_nearest_plane_recovers_an_exact_embedded_lattice_point():
    B=np.asarray([[1,-1,0],[0,1,-1]],dtype=np.int64)
    A=np.asarray([[1,0,0],[0,1,1]],dtype=np.int64);C=embed(B,A,4)
    Q,R=np.linalg.qr(C.T,mode='reduced');z=np.asarray([2,-3])
    assert np.array_equal(nearest_coordinates(C,z@C,(Q,R)),z)


def test_reviewed_native475_embedding_has_explicit_finite_dimensions():
    B=np.zeros((475,821),dtype=np.int64);A=np.zeros((64,821),dtype=np.int64)
    assert embed(B,A,4).shape==(475,885)
    try:embed(np.zeros((513,821),dtype=np.int64),A,4)
    except ValueError:pass
    else:raise AssertionError('native row guard silently widened beyond512')
