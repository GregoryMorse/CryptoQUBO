import numpy as np
from scripts.search_ternary_exact_product_window import relation_table,verify


def test_canonical_exact_window_has_complete_semantics():
    bits,matrix,valid,groups,triples=relation_table()
    assert bits.shape==(512,9)
    assert matrix.shape==(512,46)
    assert triples==((0,1,2),(0,3,4))
    assert len(groups)==18 and valid.sum()==28
    for zero_code in (0,1):
        _bits,_matrix,v,g,_triples=relation_table(zero_code=zero_code)
        assert v.sum()==18 and len(g)==18


def test_any_raw_aliases_cover_same_18_semantics():
    bits,matrix,valid,groups,_triples=relation_table('one_square',False)
    assert bits.shape==(256,8) and matrix.shape==(256,37)
    assert len(groups)==18 and valid.sum()==56


def test_zero_or_false_integer_candidates_never_pass():
    assert verify(tuple([0]*46)) is None
    assert verify(tuple([0]*45)) is None
    assert verify(tuple([0.0]*46)) is None


def test_exact_balanced_product_output_codes():
    bits,_matrix,valid,groups,_triples=relation_table('none',False)
    target=(1-2*bits[:,0])*(bits[:,1]+bits[:,2]-1)*(bits[:,3]+bits[:,4]-1)
    assert np.all(bits[valid,-2]+bits[valid,-1]-1==target[valid])
    assert set(target[valid])=={-1,0,1}
    assert all(len(g)>=1 for g in groups)
