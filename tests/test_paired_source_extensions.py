import numpy as np
from scripts.search_source_coordinate_extensions import run as singles
from scripts.search_paired_source_extensions import run,replay,pullback_single_graph,to_canonical_coefficients
from scripts.polish_streaming_fixed_leaf import features


def test_pair_graph_construction_transports_canonical_complements_exactly(tmp_path):
    path=tmp_path/'singles.json'
    source=singles(13,path,seconds=20,polish_seconds=.2)
    points=[r for r in source['records']if r['feasibility']['candidate']is not None]
    assert len(points)>=2
    row=points[0];ordered=row['selected_support']
    raw=pullback_single_graph(row,ordered)
    assert to_canonical_coefficients(raw,row['chart'])==tuple(row['feasibility']['candidate']['coefficients'])


def test_small_pair_scan_starts_with_verified_unbounded_integer_seeds(tmp_path,monkeypatch):
    import scripts.search_paired_source_extensions as paired
    monkeypatch.setattr(paired,'ROOT',tmp_path)
    path=tmp_path/'singles.json';singles(13,path,seconds=20,polish_seconds=.2)
    result=run(path,tmp_path/'pairs.json',seconds=15,maximum_pairs=2)
    assert len(result['records'])==2
    assert all(r['full_cube_feasible_seed_verified']for r in result['records'])
    assert replay(result)['constructed_unbounded_integer_pair_seeds_replayed']==2
    single=run(path,tmp_path/'raw-single.json',seconds=15,maximum_pairs=2,arity=1)
    assert single['extension_arity']==1
    assert replay(single)['constructed_unbounded_integer_pair_seeds_replayed']==2


def test_source_word_construction_does_not_overflow_eight_bit_truth_columns(tmp_path,monkeypatch):
    import scripts.search_paired_source_extensions as paired
    monkeypatch.setattr(paired,'ROOT',tmp_path)
    path=tmp_path/'wide-singles.json'
    singles(23,path,seconds=10,maximum=2,polish_seconds=.2)
    result=run(path,tmp_path/'wide-pair.json',seconds=10,maximum_pairs=1)
    assert result['source_parent']['variables']==9
    assert len(result['records'])==1
    assert replay(result)['constructed_unbounded_integer_pair_seeds_replayed']==1
