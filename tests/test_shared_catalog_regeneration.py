import json
import pytest
from pathlib import Path
from scripts.regenerate_shared_inverse_leaf_catalog import regenerate
from scripts.search_aggregate_inverse_radix import aggregate_case,known_small_source,embed
from scripts.search_free_parent_semantic_cell import exact_audit
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,binary_unit_decoder_ports


def test_old_census_cannot_downgrade_or_delete_better_published_points(tmp_path):
    previous=json.loads(SHARED_CATALOG.read_text())
    published=[e for e in previous['entries'] if e['modulus'] in (128,256)]
    assert len(published)==2 and metrics(published[0])['maxQ']==2
    output=tmp_path/'shared.json'
    output.write_text(json.dumps(dict(format=previous['format'],entries=published)))
    case=aggregate_case(7,());q=known_small_source(case)
    worse=embed(case,q,exact_audit(case,q));worse['source_variables']=15
    assert metrics(worse)['maxQ']==3
    census=tmp_path/'census.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[worse])))
    result=regenerate(census,output)
    assert [e['modulus'] for e in result['entries']]==[128,256]
    assert metrics(result['entries'][0])['maxQ']==2
    assert output.with_suffix('.txt').exists()
    assert result['better_existing_certificates_preserved_and_independently_reverified']


def test_new_shared2048_coefficient_gain_and_binary_controller_survive_regeneration(tmp_path):
    previous=json.loads(SHARED_CATALOG.read_text())
    published=next(e for e in previous['entries'] if e['modulus']==2048)
    assert published['variables']==19 and metrics(published)['maxQ']==2
    worse=dict(published,coefficients=[2*v for v in published['coefficients']])
    assert metrics(worse)['maxQ']==4
    output=tmp_path/'shared.json'
    output.write_text(json.dumps(dict(format=previous['format'],entries=[published])))
    census=tmp_path/'census.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[worse])))
    result=regenerate(census,output)
    assert len(result['entries'])==1
    selected=result['entries'][0]
    assert metrics(selected)['maxQ']==2
    assert len(binary_unit_decoder_ports(selected))==10
    assert selected['verification']['complete_cube_assignments']==1<<19


def test_new_shared4096_streamed_gain_and_binary_controller_survive_regeneration(tmp_path):
    previous=json.loads(SHARED_CATALOG.read_text())
    published=next(e for e in previous['entries'] if e['modulus']==4096)
    assert published['variables']==23 and metrics(published)['maxQ']==6
    worse=dict(published,coefficients=[2*v for v in published['coefficients']])
    output=tmp_path/'shared.json'
    output.write_text(json.dumps(dict(format=previous['format'],entries=[published])))
    census=tmp_path/'census.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[worse])))
    result=regenerate(census,output);selected=result['entries'][0]
    assert metrics(selected)['maxQ']==6 and len(binary_unit_decoder_ports(selected))==11
    assert selected['verification']['complete_cube_assignments']==1<<23
    # A stale census must not erase the later counted-core sparsity/L1 gain
    # merely because both the old and new formulas share maxQ6.
    fields=('maxQ','nnz','L1')
    assert tuple(metrics(selected)[k] for k in fields)<=tuple(metrics(published)[k] for k in fields)


def test_empty_and_information_optimal_ternary_points_survive_old_census(tmp_path):
    previous=json.loads(SHARED_CATALOG.read_text())
    selected=[e for e in previous['entries']if e['modulus']in(2,9,13,17,19,23,27,81)]
    output=tmp_path/'shared.json'
    output.write_text(json.dumps(dict(format=previous['format'],entries=selected)))
    census=tmp_path/'empty.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[])))
    result=regenerate(census,output)
    assert [(e['modulus'],e['variables'],metrics(e)['maxQ'])for e in result['entries']if e['modulus']in(2,9,27,81)]==[
        (2,0,0),(9,3,0),(27,5,1),(81,9,3)]
    assert {e['modulus']for e in result['entries']}=={2,9,13,17,19,23,27,81}


def test_coefficient_frontier_variant_survives_regeneration(tmp_path):
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
    small=compile_shared_inverse_leaf(81);low=compile_shared_inverse_leaf(81,coefficient_cap=2)
    output=tmp_path/'shared_variants.json'
    output.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',
        entries=[small],coefficient_frontier_variants=[low])))
    census=tmp_path/'empty.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[])))
    result=regenerate(census,output)
    assert len(result['coefficient_frontier_variants'])==1
    assert compile_shared_inverse_leaf(81,path=output,coefficient_cap=2)['variables']==10
    assert 'variant=coefficient-frontier n=81'in output.with_suffix('.txt').read_text()


@pytest.mark.parametrize('modulus,cap',[(29,4),(31,18),(37,10),(47,16)])
def test_new_high_prime_compaction_and_legacy_cap_fallback_survive_stale_census(tmp_path,modulus,cap):
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
    best=compile_shared_inverse_leaf(modulus);low=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
    output=tmp_path/'high_prime.json'
    output.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',
        entries=[best],coefficient_frontier_variants=[low])))
    census=tmp_path/'stale_legacy.json'
    census.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=[low])))
    regenerate(census,output)
    assert inverse_leaf_fingerprint(compile_shared_inverse_leaf(modulus,path=output))==inverse_leaf_fingerprint(best)
    assert inverse_leaf_fingerprint(compile_shared_inverse_leaf(modulus,path=output,coefficient_cap=cap))==inverse_leaf_fingerprint(low)
