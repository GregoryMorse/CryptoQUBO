import numpy as np
from scripts.polish_streaming_fixed_leaf import side_residues
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair


def test_none_radius_reaches_a_valid_point_outside_the_old_coordinate_box():
    source=dict(modulus=2,left_basis=[1],right_basis=[1],target=1)
    left=side_residues([1],2);right=left.copy()
    basis=np.asarray([[1,1,-3,1]],dtype=np.int64)
    origin=-3*basis[0]
    bounded,status=integer_lattice_repair(source,left,right,basis,origin,set(range(4)),
        cap=9,radius=2,timeout=4,threads=1,cuts=0)
    assert bounded is None
    candidate,status=integer_lattice_repair(source,left,right,basis,origin,set(range(4)),
        cap=9,radius=None,timeout=4,threads=1,cuts=0,prefer_small_moves=True)
    assert candidate is not None
    assert candidate[0]>=1
