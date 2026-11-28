from random import Random
import time
from scripts.probe_residual_rank_root_carry import gate_plane,descend_coset
from scripts.probe_carry_quadratic_rank import wedge,matrix_rows,rank


def test_majority_plane_uses_differences_not_only_one_product():
    roots=[(0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))]
    assert gate_plane(dict(kind='and',indices=(0,1)),roots,3)==wedge(1,2,3)
    value=gate_plane(dict(kind='majority',indices=(0,1,2)),roots,3)
    assert value==wedge(1,2,3)^wedge(1,4,3)^wedge(2,4,3)
    assert rank(matrix_rows(value,3))==2


def test_residual_can_change_global_form_after_gate_choice():
    # This care relation permits removing the remaining product. Restricting
    # all later gates to the initial global rowspace would miss the freedom.
    code=wedge(1,2,4);K=[matrix_rows(code,4)]
    chosen,rows,quality=descend_coset(code,K,[code],4,Random(1),time.monotonic()+1)
    assert chosen==0 and rows==(0,0,0,0) and quality==(0,0)
