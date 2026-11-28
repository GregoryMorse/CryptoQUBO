from itertools import product
import numpy as np
import pytest
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,wrap,rows
from sat_qubo.modular_cache import _zero_auxiliary_terms


@pytest.mark.parametrize('m,core,physical',[(1024,20,26),(2048,25,31)])
def test_counted_offset_seed_matches_existing_joint_wrapper_exactly(m,core,physical):
    case=offset_geometry(m);assert case['width']==core
    bad,audit=HalfCubeOracle(case).scan(case['seed'],exact=True)
    assert not bad and audit['assignments']==1<<core
    record=wrap_offset(case,case['seed'],audit)
    old=case['unpinned_case'];bad,old_audit=HalfCubeOracle(old).scan(old['seed'],exact=True)
    assert not bad
    previous=wrap(old,old['seed'],old_audit)
    assert record['coefficients']==previous['coefficients']
    assert record['left_basis']==previous['left_basis']
    assert record['right_basis']==previous['right_basis']
    assert record['verification']['all_zero_words']==previous['verification']['all_zero_words']
    assert record['existing_variables']==physical
    assert record['verification']['covered_semantics']==m//2
    assert record['auxiliary_bits']==0
    assert record['verification']['all_four_offset_faces_exhaustively_audited']
    c,l,p=_zero_auxiliary_terms(record['coefficients'],physical)
    for bits in np.random.default_rng(m).integers(0,2,size=(64,physical)):
        e=c+sum(int(v)*int(b) for v,b in zip(l,bits))
        e+=sum(int(v)*int(bits[i])*int(bits[j]) for (i,j),v in p.items())
        word=sum(int(bits[port])<<i for i,port in enumerate(record['core_ports']))
        _,F,_=rows(case,[word]);expected=int((F.astype(np.int64)@np.asarray(case['seed']))[0])
        expected+=sum(int(bits[a]!=bits[b]) for a,b in record['verification']['free_high_COPY_pairs'])
        assert e==expected


def test_wrong_offset_faces_are_invalid_on_entire_core():
    case=offset_geometry(1024);n=case['original_core_variables']
    for a,b in product((0,1),repeat=2):
        if a and b:continue
        sample=np.arange(1<<n,dtype=np.uint64)|(np.uint64(a)<<np.uint64(n))|(np.uint64(b)<<np.uint64(n+1))
        assert np.all(rows(case,sample)[2]==1)


def test_offset_cube_guards_and_incomplete_proofs_fail_closed():
    with pytest.raises(ValueError):offset_geometry(4096)
    case=offset_geometry(1024)
    with pytest.raises(ValueError):wrap_offset(case,case['seed'],{'status':'verification_timeout'})


@pytest.mark.parametrize('extra',['first','sign'])
def test_one_extra_counted_digit_and_free_offsets_keep_the_same_memory_ceiling(extra):
    case=offset_geometry(2048,extra_coordinates=extra)
    assert case['width']==26 and len(case['seed'])==352
    oracle=HalfCubeOracle(case)
    assert len(oracle.lb)==len(oracle.rb)==8192
    bad,audit=oracle.scan(case['seed'],exact=True)
    assert not bad and audit['assignments']==1<<26
    assert audit['maximum_half_cube_rows']==8192
    assert audit['maximum_energy_batch_rows']<=262144
    result=wrap_offset(case,case['seed'],audit)
    assert result['existing_variables']==32 and result['auxiliary_bits']==0
    assert result['verification']['covered_semantics']==1024
    assert result['verification']['all_four_offset_faces_exhaustively_audited']
    with pytest.raises(ValueError):offset_geometry(2048,extra_coordinates='both')
