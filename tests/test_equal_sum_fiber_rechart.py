import numpy as np
from scripts.search_equal_sum_fiber_rechart import matching_geometry
from scripts.search_balanced_shared_rechart import rechart_domain
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_matching_identity_and_census_are_exact():
    source=compile_shared_inverse_leaf(512);domain=rechart_domain(source,8)
    geometry=matching_geometry(domain,512)
    assert len(geometry['groups'])==14 and geometry['count']==5120
    assert max(map(len,geometry['groups']))==32
    assert np.all(geometry['row_matrix']@geometry['start']==1)
    assert np.all(geometry['column_matrix']@geometry['start']==1)
    assert np.all(geometry['target_matrix']@geometry['start']==0)


def test_nontrivial_fiber_permutations_keep_all_unit_inverse_pairs():
    source=compile_shared_inverse_leaf(512);domain=rechart_domain(source,8)
    geometry=matching_geometry(domain,512);y=domain['y'];new=y.copy()
    for rows in geometry['groups']:new[rows]=y[np.roll(rows,1)]
    trace=(domain['x']+y)%512
    assert set(map(int,new))==set(range(1,512,2))
    assert np.all(new*(trace-new)%512==1)
    assert np.all((new-y)%4==0)


def test_streamed_chart_never_calls_dense_full_cube_features(monkeypatch):
    import scripts.search_balanced_shared_rechart as module
    source=compile_shared_inverse_leaf(512)
    def forbidden(*args,**kwargs):raise AssertionError('full-cube feature allocation forbidden')
    monkeypatch.setattr(module,'features',forbidden,raising=False)
    domain=rechart_domain(source,8)
    assert domain['zero_chart_streamed_from_sparse_independent_audit']
    assert not domain['complete_quadratic_feature_matrix_allocated']
    assert domain['source_complete_cube_assignments']==4096
    assert domain['bits'].shape==(256,12)
