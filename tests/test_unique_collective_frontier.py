from pathlib import Path
import copy,hashlib,json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
import scripts.search_unique_collective_frontier as search


def test_relative_paths_and_distinct_transversals_use_one_ANY_question(tmp_path,monkeypatch):
    p=compile_shared_inverse_leaf(9);identity=inverse_leaf_fingerprint(p)
    catalog=tmp_path/'catalog.json';catalog.write_text('{}')
    monkeypatch.setattr(search,'ROOT',tmp_path);monkeypatch.setattr(search,'SHARED_CATALOG',catalog)
    monkeypatch.chdir(tmp_path)
    base=dict(modulus=9,source_fingerprint=identity,source_variables=p['variables'],
        proposed_variables=p['variables'],left_offset=p['left_offset'],right_offset=p['right_offset'],
        left_weights=list(p['left_weights']),right_weights=list(p['right_weights']))
    a=dict(base,mapped_source_zero_words=list(p['verification']['all_zero_words']))
    b=dict(base,mapped_source_zero_words=[w for _,_,w in p['verification']['witnesses']])
    assert len(a['mapped_source_zero_words'])>len(b['mapped_source_zero_words'])
    source=Path('proposals.json');source.write_text(json.dumps(dict(
        source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        verified_candidate_parent_portfolio=[p],proposals=[a,b])))
    selected,stats,provenance=search.shortlist([source])
    assert len(selected)==1 and stats['duplicate_or_previously_attempted_geometries_skipped']==1
    assert provenance[selected[0][1]]['source_report']=='proposals.json'
    prior=Path('prior.json');prior.write_text(json.dumps(dict(records=[dict(chart=selected[0][0],status='timeout')])) )
    selected,stats,_=search.shortlist([source],[prior])
    assert selected==[] and stats['skipped_prior_timeouts_are_NOT_infeasibility']
