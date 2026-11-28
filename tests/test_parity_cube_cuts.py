import itertools
import numpy as np
import pytest
from scripts.generate_dyadic_parity_cube_cuts import cube_completion,cube_context,checked_cube_proof,generate,verify_cube_record
from scripts.polish_streaming_fixed_leaf import features


@pytest.mark.parametrize('width',range(3,14))
def test_disjoint_block_cube_identity_for_every_quadratic_feature(width):
    directions=[sum(1<<i for i in range(width) if i%3==j) for j in range(3)]
    for origin in (0,(1<<width)-1,sum(1<<i for i in range(width) if i%2)):
        a,b,c=directions;zeros=(origin^a,origin^b,origin^c,origin^a^b^c)
        gap=cube_completion(zeros);assert gap is not None
        _,zm=features(np.asarray(zeros,dtype=np.uint64),width)
        _,gm=features(np.asarray(gap,dtype=np.uint64),width)
        assert np.array_equal(zm.astype(np.int64).sum(axis=0),gm.astype(np.int64).sum(axis=0))


def toy_case(semantic_words,invalid_words):
    semantic=np.asarray(semantic_words,dtype=np.uint64);invalid=np.asarray(invalid_words,dtype=np.uint64)
    _,sm=features(semantic,3);_,im=features(invalid,3)
    g=dict(core=3,words=semantic,matrix=sm,phase_matrix=np.ones((len(semantic),1),dtype=np.int8),
        carry=np.zeros(len(semantic),dtype=np.int8),parent_rows=np.arange(len(semantic)))
    return dict(g=g,groups={i:np.asarray([i]) for i in range(len(semantic))},transition=np.zeros(len(semantic),dtype=np.int8),
        d=1,control=False,case=dict(full=dict(care_words=np.arange(8,dtype=np.uint64)),
            reduced=dict(care_words=np.arange(8,dtype=np.uint64),invalid_matrix=im),physical_variables=4))


def test_four_zero_parity_half_generates_exact_obstruction(tmp_path):
    case=toy_case([1,2,4,7],[0,3,5,6]);parent={'toy':True}
    record=generate(parent,case,tmp_path/'cube.json',seconds=3,maximum_cuts=10,maximum_candidates=100)
    assert len(record['cuts'])==record['unconditional_cubes']==1
    proof=checked_cube_proof(cube_context(case),record['cuts'][0])
    assert proof['strict_integer_contradiction']==4
    assert verify_cube_record(parent,case,record)['exact_integer_cube_identities_replayed']==1


def test_harmless_plane_is_not_forbidden_as_sidon_would_do(tmp_path):
    assert cube_completion([0,1,2,3]) is None
    case=toy_case([0,1,2,3],[4,5,6,7])
    record=generate({'toy':True},case,tmp_path/'plane.json',seconds=3,maximum_cuts=10,maximum_candidates=100)
    assert not record['cuts']


def test_all_valid_cube_completion_is_harmless(tmp_path):
    case=toy_case(list(range(8)),[])
    record=generate({'toy':True},case,tmp_path/'valid.json',seconds=3,maximum_cuts=10,maximum_candidates=100)
    assert not record['cuts'] and record['counts']['harmless_cube_completions']>0


def test_corrupt_completion_phase_and_parent_fail_closed(tmp_path):
    case=toy_case([1,2,4,7],[0,3,5,6]);parent={'toy':True}
    record=generate(parent,case,tmp_path/'cube.json',seconds=3,maximum_cuts=10,maximum_candidates=100)
    bad=list(record['cuts'][0]);bad[4]=bad[5]
    with pytest.raises(ValueError):checked_cube_proof(cube_context(case),bad)
    bad=list(record['cuts'][0]);bad[8]=1
    with pytest.raises(ValueError,match='decoded-valid'):checked_cube_proof(cube_context(case),bad)
    with pytest.raises(ValueError,match='parent'):verify_cube_record({'toy':False},case,record)
