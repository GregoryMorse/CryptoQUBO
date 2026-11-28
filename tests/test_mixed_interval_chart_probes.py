import math
import numpy as np
import pytest

from scripts.generate_mixed_interval_chart_probes import canonical_unit_pair,candidate_decoders
from scripts.generate_centered_interval_chart_probes import centered_interval_decoder
from scripts.polish_streaming_fixed_leaf import side_residues
from scripts.probe_streaming_chart_benders import decoder_groups


def test_reciprocal_unit_side_and_port_equivalences_share_one_key():
    left=(1,2,4,8,8);right=(1,3,5,7,7)
    expected=canonical_unit_pair(23,left,right)
    for unit in range(1,23):
        a=tuple(w*unit % 23 for w in left)
        b=tuple(w*pow(unit,-1,23) % 23 for w in right)
        assert canonical_unit_pair(23,a[::-1],b)==expected
        assert canonical_unit_pair(23,b,a)==expected


def test_mixed_parent_generation_is_unique_and_all_words_keep_target_normalization():
    generated=list(candidate_decoders())
    keys=[canonical_unit_pair(d['modulus'],d['left_basis'],d['right_basis']) for d in generated]
    assert len(keys)==len(set(keys))
    assert any(len(d['left_basis']) != len(d['right_basis']) for d in generated)
    for d in generated:
        p=d['modulus'];k=d['origin_family']['original_target']
        assert math.gcd(k,p)==1 and not d['quadratic_feasibility_proved']
        x=side_residues(d['left_basis'],p);new_y=side_residues(d['right_basis'],p)
        assert set(map(int,x))==set(range(p))==set(map(int,new_y))
        assert sum(d['left_basis']) % p==sum(d['right_basis']) % p==0
        # Port sorting changes word labels but not the represented right value.
        old_y=(new_y*k) % p
        assert np.array_equal(x[:,None]*new_y[None,:] % p == 1,
                              x[:,None]*old_y[None,:] % p == k)


def test_larger_prime_power_requires_explicit_port_budget_and_streams_correct_groups():
    with pytest.raises(ValueError,match='port cap'):
        centered_interval_decoder(243,7,2)
    d=centered_interval_decoder(243,7,2,maximum_side_bits=10)
    assert len(d['left_basis'])==9
    *_,groups=decoder_groups(d,zero_field=True)
    assert len(groups)==81
    assert {a for a,b in groups} | {(-a) % 243 for a,b in groups}=={
        a for a in range(243) if math.gcd(a,243)==1}


def test_excluding_a_sampled_orbit_removes_duplicates_not_a_feasibility_claim():
    initial=list(candidate_decoders((23,)))
    key=canonical_unit_pair(23,initial[0]['left_basis'],initial[0]['right_basis'])
    fresh=list(candidate_decoders((23,),[key]))
    assert len(fresh)==len(initial)-1
    assert all(d['origin_family']['excluded_orbits_are_sampled_not_proved_infeasible'] for d in fresh)
