from copy import deepcopy
from pathlib import Path
import json
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.search_carry_aware_high_lifts import profile,check_shift_identity,parent_rechart,run


@pytest.mark.parametrize('modulus',(128,256,512))
def test_all_single_shared_odd_high_lifts_and_odd_migrations_preserve_actual_unit_orbits(modulus):
    source=compile_shared_inverse_leaf(modulus)
    base,g,D,shared,migrations,info=profile(source)
    assert info['D_affine_on_actual_parent_domain']
    assert len(info['all_single_shift_identities_and_unit_orbits_verified'])>=len(shared)
    shifts={i:allowed[0] for i,allowed in shared.items()}
    shifts.update({i:base['left_weights'][i]//(modulus//8) for i in migrations})
    new,changed,after,phase=check_shift_identity(source,base,g,D,shifts)
    assert new['coefficients']==source['coefficients']
    assert after['words']==g['words']


def test_small_joint_radix_carry_match_is_independently_counted_and_compiled(tmp_path):
    result=run(compile_shared_inverse_leaf(128),tmp_path/'small.json',seconds=15,include_migrations=True)
    assert result['status']=='verified_joint_gauge_leaf'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['disjoint_leaf']['auxiliary_bits']==0


def test_invalid_high_lift_is_rejected_not_treated_as_a_new_free_auxiliary():
    source=compile_shared_inverse_leaf(128);base,g,D,shared,migrations,info=profile(source)
    with pytest.raises(ValueError):parent_rechart(source,base,{base['width']:1})
