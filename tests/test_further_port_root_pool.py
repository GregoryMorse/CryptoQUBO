import numpy as np
import pytest

from scripts.search_port_root_master import exact_root_bounds,master_matrix
from scripts.enumerate_port_retirement_roots import root_point_case


def test_pool_points_replay_integer_root_and_complete_new_decoder_geometry():
    row=(1,1,-1)
    case=dict(width=3,modulus=16,left_offset=1,right_offset=1,left_weights=(8,8,0),right_weights=(8,8,0),
        selected=[w for w in range(8) if sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1)])
    spin,bounds,_=exact_root_bounds(case)
    A,b,lower,upper,choices,decode,_=master_matrix(case,spin,bounds,0,12,minimum_retired=1)
    point=tuple(int(value==row[axis]) for axis,value in choices)+(0,)
    form,records=root_point_case(case,0,point,A,b,lower,upper,decode,12)
    assert form==(0,row) and records
    assert all(r['case']['width']==2 and r['target_counted_variables']==12 for r in records)
    assert all(r['independent_decoder_replay']['both_full_residue_interfaces_DP_verified'] for r in records)
    invalid=list(point);invalid[0]=2
    with pytest.raises(ValueError,match='finite-box replay'):
        root_point_case(case,0,tuple(invalid),A,b,lower,upper,decode,12)
