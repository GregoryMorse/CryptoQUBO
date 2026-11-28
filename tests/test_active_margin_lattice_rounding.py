"""The rounded coordinates are exact lattice points, regardless of metric."""

import numpy as np

from compiler.active_margin_lattice_rounding import candidates


def test_lattice_recovery_stays_on_integer_face():
    B=np.array([[1,-1,0],[1,1,-2]],dtype=np.int64)
    incumbent=np.array([4,4,1],dtype=np.int64)
    F=np.array([[1,0,1],[0,1,1],[0,0,1]],dtype=np.int64)
    rows=list(candidates(B,incumbent,[3.15,3.15,2.7],F,[4,4,1]))
    assert rows and len(set(rows))==len(rows)
    assert all(sum(q)==9 and q[-1]%2==1 for q in rows)
    assert (3,3,3) in rows
