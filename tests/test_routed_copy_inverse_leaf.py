from itertools import product
import numpy as np
import pytest
from scripts.search_routed_copy_inverse_leaf import geometry,rows,HalfCubeOracle,wrap
from sat_qubo.modular_cache import _zero_auxiliary_terms


def test_odd_high_orbit_truth_on_whole_cube_not_only_valid_pairs():
    for m in (64,128):
        H=m//8
        for x,y in product(range(1,m,2),repeat=2):
            for d in range(0,m,H):
                assert (x*y%m==1)==((x-d)*(y+d)%m==1)


def test_half_cube_oracle_matches_direct_integer_and_numeric_features():
    case=geometry(1024);oracle=HalfCubeOracle(case,batch=8)
    rng=np.random.default_rng(389);q=tuple(map(int,rng.integers(-2,3,len(case['seed']))))
    _,F,bounds=rows(case,np.arange(1<<case['width'],dtype=np.uint64))
    energy=F.astype(np.int64)@np.asarray(q)
    bad,audit=oracle.scan(q,exact=True,batch=256)
    assert audit['minimum_energy']==int(energy.min())
    assert audit['minimum_invalid_energy']==int(energy[bounds!=0].min())
    assert audit['all_zero_words']==list(map(int,np.flatnonzero(energy==0)))
    assert all(energy[w]<bounds[w] for w in bad)
    numeric,naudit=oracle.scan(np.asarray(q,dtype=float),batch=256)
    assert naudit['minimum_energy']==audit['minimum_energy']
    assert set(numeric)==set(bad)
    assert audit['maximum_half_cube_rows']<=4096
    assert not audit['complete_feature_matrix_allocated']
    fractional=np.asarray(q,dtype=float)/3+.071
    expected=F@fractional
    _,fractional_audit=oracle.scan(fractional)
    assert fractional_audit['minimum_energy']==pytest.approx(float(expected.min()))
    assert fractional_audit['minimum_invalid_energy']==pytest.approx(float(expected[bounds!=0].min()))


@pytest.mark.parametrize('m,core,physical',[(1024,18,26),(2048,23,31)])
def test_seed_and_counted_wrapper_have_complete_exact_proofs(m,core,physical):
    case=geometry(m);assert case['width']==core
    bad,audit=HalfCubeOracle(case).scan(case['seed'],exact=True)
    assert not bad;assert audit['assignments']==1<<core
    result=wrap(case,case['seed'],audit)
    assert case['seed'][-1]==0
    assert 0 in case['selected']
    assert result['coefficients'][-1]==1
    assert result['existing_variables']==physical
    assert result['verification']['covered_semantics']==m//2
    assert result['auxiliary_bits']==0
    assert result['max_abs_coefficient']<=(4 if m==1024 else 3)
    assert result['verification']['compositional_integer_proof']
    # Check complete polynomial decomposition at random physical assignments,
    # including wrong offset faces and disagreement of the high COPY ports.
    n=physical;c,linear,pairs=_zero_auxiliary_terms(result['coefficients'],n)
    rng=np.random.default_rng(m)
    for bits in rng.integers(0,2,size=(128,n)):
        actual=c+sum(int(v)*int(b) for v,b in zip(linear,bits))
        actual+=sum(int(v)*int(bits[i])*int(bits[j]) for (i,j),v in pairs.items())
        coreword=sum(int(bits[p])<<i for i,p in enumerate(result['core_ports']))
        _,F,_=rows(case,[coreword]);expected=int((F.astype(np.int64)@np.asarray(case['seed']))[0])
        expected+=sum(int(bits[a]!=bits[b]) for a,b in result['verification']['free_high_COPY_pairs'])
        a,b=result['verification']['offset_one_ports']
        expected+=1-int(bits[a])*int(bits[b])
        assert actual==expected


def test_joint_offset_pin_reuses_existing_wrapper_and_legacy_replays():
    case=geometry(1024)
    bad,audit=HalfCubeOracle(case).scan(case['seed'],exact=True)
    assert not bad
    joint=wrap(case,case['seed'],audit)
    legacy=wrap(case,case['seed'],audit,'separate')
    assert joint['coefficients'][-1]+1==legacy['coefficients'][-1]
    assert joint['nonzero_coefficients']+1==legacy['nonzero_coefficients']
    assert joint['coefficient_l1']+2==legacy['coefficient_l1']
    assert joint['verification']['all_zero_words']==legacy['verification']['all_zero_words']
    with pytest.raises(ValueError):wrap(case,case['seed'],audit,'unverified')


def test_guards_and_incomplete_audits_fail_closed():
    with pytest.raises(ValueError):geometry(4096)
    case=geometry(1024)
    with pytest.raises(ValueError):HalfCubeOracle(case,batch=64)
    with pytest.raises(ValueError):wrap(case,case['seed'],{'status':'verification_timeout'})


def test_all_source_zero_origin_overrides_preserve_exact_geometry():
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    case=geometry(1024);relative=case['selected'][-1]
    other=geometry(1024,case['source'],case['verified_zero_origin_gauge']^relative)
    expected=restrict_coefficients(case['seed'],tuple((i,(relative>>i)&1,1-2*((relative>>i)&1))
        for i in range(case['width'])),case['width'])
    assert tuple(other['seed'])==tuple(expected)
    assert other['seed'][-1]==0
    sample=np.arange(1024,dtype=np.uint64)
    assert np.array_equal(rows(other,sample)[2],rows(case,sample^np.uint64(relative))[2])
    with pytest.raises(ValueError):geometry(1024,case['source'],1<<case['width'])


def test_integer_diagnostic_scores_are_plain_json_scalars():
    import json
    from scripts.polish_streaming_fixed_leaf import score
    trial=np.asarray([0,2,-2,1],dtype=np.int64)
    assert json.loads(json.dumps(score(tuple(map(int,trial)))))==[2,3,5]


@pytest.mark.parametrize('extra,additional',[('first',1),('sign',1),('sign2',2),('both',2)])
def test_even_weight_splits_and_copy_cycles_have_exact_complete_coverage(extra,additional):
    case=geometry(2048,extra_coordinates=extra)
    assert case['width']==23+additional
    assert len(case['extra_source_axes'])==additional
    assert all(v%2==0 for v in case['left_weights'])
    bad,audit=HalfCubeOracle(case).scan(case['seed'],exact=True)
    assert not bad and audit['status']=='verified'
    result=wrap(case,case['seed'],audit)
    assert result['existing_variables']==31+additional
    assert result['auxiliary_bits']==0
    assert result['verification']['covered_semantics']==1024
    assert audit['maximum_half_cube_rows']<=8192
    assert audit['maximum_energy_batch_rows']<=262144
    # Contract each exposed-copy cycle, then compare coefficientwise with
    # the independently gauged original source plus its ordinary COPY links.
    old=geometry(2048,case['source']);old_zero=case['verified_zero_origin_gauge']
    na=len(case['active_source_axes']);ne=additional
    raw=(old_zero&((1<<na)-1))+((old_zero>>(na+ne))<<na)
    old=geometry(2048,case['source'],raw)
    aliases=tuple((i,0,1) if i<na else
        (case['active_source_axes'].index(case['extra_source_axes'][i-na]),0,1) if i<na+ne else
        (i-ne,0,1) for i in range(case['width']))
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    assert restrict_coefficients(case['seed'],aliases,old['width'])==tuple(old['seed'])


def test_cycle_equality_is_integer_nonnegative_with_unit_gap():
    for n in (3,4):
        for bits in product((0,1),repeat=n):
            e=sum(bits)-sum(bits[i]*bits[(i+1)%n] for i in range(n))
            assert e>=0
            assert (e==0)==(len(set(bits))==1)
            if len(set(bits))>1:assert e>=1


def test_extended_geometry_guards_fail_closed():
    with pytest.raises(ValueError):geometry(2048,extra_coordinates='arbitrary')
    with pytest.raises(ValueError):HalfCubeOracle({'width':27})
