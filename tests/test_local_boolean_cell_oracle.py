import numpy as np
import pytest
from scripts.local_boolean_cell_oracle import verify_local_cell
from scripts.polish_streaming_fixed_leaf import features


def test_full_local_cube_verifier_does_not_accept_only_sampled_nonnegativity():
    _,F=features(range(8),3);q=[0,0,0,1,0,0,0]
    assert verify_local_cell(q,F,[0,1,2,4],3)['wrong_pattern_energy']==1
    bad=list(q);bad[2]=-1
    with pytest.raises(ValueError):verify_local_cell(bad,F,[0,1,2],3)
