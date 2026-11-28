from itertools import product
import numpy as np
from compiler.finite_field_support import selected_readouts
from scripts.probe_rank_two_coordinate_windows import (
    batch_two_column_span,batch_wide_two_column_span,compile_windows,select_windows,window_dictionary,run,replay)
from scripts.propose_minimum_support_dictionary import source_dictionary
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_batched_span_filter_matches_exact_field_solve_including_degenerate_columns():
    vectors=np.asarray(list(product(range(3),repeat=3)),dtype=np.int64)
    A=np.repeat(vectors,len(vectors),axis=0);B=np.tile(vectors,(len(vectors),1))
    for T in (np.zeros((3,2),dtype=np.int64),np.array([[1,2],[1,2],[0,0]]),np.array([[1,0],[0,1],[1,1]])):
        passed,ranks=batch_two_column_span(A,B,T,3)
        for i,(a,b)in enumerate(zip(A,B)):
            exact=selected_readouts(np.column_stack((a,b)),T,[0,1],3)
            assert bool(passed[i])==exact['feasible']
            assert ranks[i]==exact['selected_rank']


def test_known_minimum13_cell_has_no_false_smaller_geometry_survivor():
    parent=compile_shared_inverse_leaf(13);data=source_dictionary(parent)
    inventory,stats=compile_windows(parent,data,per_triple=1)
    assert inventory==[] and stats['native_triples']==10
    assert stats['all_native_triples_considered']


def test_prime_zero_quotas_exhaust_bounded_hits_without_false_minimum13_candidate():
    parent=compile_shared_inverse_leaf(13);data=source_dictionary(parent)
    inventory,stats=compile_windows(parent,data,per_triple=0,checks_per_triple=0)
    assert inventory==[]
    assert stats['per_triple_quota_stops']==stats['per_triple_check_limit_stops']==0
    assert stats['all_arithmetic_hits_geometry_checked']


def test_window_portfolio_prefers_variables_then_diversifies_native_triples():
    rows=[dict(selected_support=list(range(n)),removed_native_coordinates=list(group),local_geometry_survivor_index=level)
        for n,group,level in [(8,(0,1,2),1),(9,(0,1,2),0),(9,(1,2,3),0),(9,(0,1,2),1)]]
    selected=select_windows(rows,3)
    assert selected[0]==0 and set(selected[1:])=={1,2}


def test_wide_span_filter_matches_exact_four_five_and_six_row_systems():
    rng=np.random.default_rng(20261029)
    for rows in (4,5,6):
        A=rng.integers(0,5,size=(200,rows));B=rng.integers(0,5,size=(200,rows))
        A[:5]=0;B[:5]=0;B[5:10]=A[5:10];B[10:15]=0;A[15:20]=0
        rank_one=rng.integers(0,5,size=(rows,1));rank_one=np.column_stack((rank_one,2*rank_one))
        for T in (np.zeros((rows,2),dtype=np.int64),rank_one,rng.integers(0,5,size=(rows,2))):
            passed,ranks=batch_wide_two_column_span(A,B,T,5)
            for i,(a,b)in enumerate(zip(A,B)):
                exact=selected_readouts(np.column_stack((a,b)),T,[0,1],5)
                assert bool(passed[i])==exact['feasible'] and ranks[i]==exact['selected_rank']


def test_larger_source_rank_and_native_dense_memory_guards(monkeypatch):
    import pytest
    import scripts.probe_rank_two_coordinate_windows as module
    monkeypatch.setattr(module,'source_dictionary',lambda parent,maximum_rank:maximum_rank)
    assert window_dictionary(dict(variables=16))==20
    assert window_dictionary(dict(variables=14))==16
    with pytest.raises(ValueError,match='at most16'):compile_windows(dict(variables=18),None,removed_width=3)


def test_sixteen_variable_dense_oracle_keeps_feature_memory_bounded():
    import pytest
    from scripts.probe_small_NAE_merge_charts import cube
    chart=dict(variables=16,modulus=3,left_offset=1,right_offset=1,
        left_weights=[0]*16,right_weights=[0]*16)
    bits,F,X,valid=cube(chart)
    assert F.shape==(65536,137) and F.nbytes<=32*2**20 and valid.all()
    with pytest.raises(ValueError,match='limited to16'):cube(dict(chart,variables=17))
