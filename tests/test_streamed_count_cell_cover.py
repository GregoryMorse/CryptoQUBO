import numpy as np
import pytest
from compiler.count_cell_mixed_cover import best_cover,best_cover_streamed,count_distances,_count_distances
from compiler.integer_count_range import _prepare_affine
from compiler.streamed_count_context import PROFILE
from compiler.current_care_technology import pack
from compiler.bulk_free_readout_cells import product_labels,streamed_product_labels


def fixture():
    B=np.asarray([[w >> i & 1 for i in range(6)] for w in range(64)],dtype=np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    p=_prepare_affine(A);p['profile']=PROFILE
    labels=(B[:,:3].sum(axis=1)//2)^(B[:,3:].sum(axis=1)//2)
    c=dict(B=B,labels=labels,carry=pack(labels),problem=p)
    counts=[[0,1,1,1,0,0,0],[0,0,0,0,1,1,1]]
    wires=[[0]+[int(i==j) for i in range(6)] for j in range(6)]
    return c,counts,wires


def test_explicit_streamed_cover_matches_small_legacy_family_exactly():
    c,counts,wires=fixture()
    a=best_cover(c['B'],c['carry'],counts,wires,maximum_outputs=6,seconds=5)
    b=best_cover_streamed(c,counts,wires,maximum_outputs=6,seconds=5)
    assert a['best_output_cost']==b['best_output_cost']==2
    assert b['best']['full_care_count_and_cell_identity_verified']
    assert b['complete_iterator']


def test_twenty_dimensional_explicit_bfs_profile_does_not_change_small_costs():
    a,w=count_distances([1,2,3],2)
    b,z=_count_distances([1,2,3],2,maximum_dimension=20)
    assert np.array_equal(a,b) and np.array_equal(w,z)


def test_streamed_packed_product_entry_preserves_legacy_row_guard():
    # 16,384 literal rows; the former interface must still reject them.
    affine=((1 << 16384)-1,0b101,0b110)
    old=(0b1000,0b10000)
    with pytest.raises(ValueError,match='bounded'):
        product_labels(affine,old,(0b101,0b110))
    r=streamed_product_labels(affine,old,(0b101,0b110))
    assert r['products_replayed']==3


def test_changed_streamed_labels_are_not_silently_accepted():
    c,counts,wires=fixture()
    c['carry']^=1
    with pytest.raises(ValueError,match='changed'):
        best_cover_streamed(c,counts,wires,seconds=2)
