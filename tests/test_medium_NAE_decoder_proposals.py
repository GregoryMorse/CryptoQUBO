import pytest
from scripts.propose_signed_NAE_decoder_merges import proposals_for_parent,proposals_for_medium_parent
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
from scripts.probe_small_NAE_merge_charts import canonical_chart,canonical_medium_chart,cube,medium_cube
from tests.shared_inverse_ancestor_fixtures import ancestor17_Q2_10_variables


def test_explicit_medium_profile_matches_legacy_on_verified_small_control():
    source=free_signed_unit9_leaf()
    assert proposals_for_medium_parent(source)==proposals_for_parent(source)==[]


def test_old_guard_is_not_silently_widened_and_medium_profile_stays_bounded():
    source=dict(free_signed_unit9_leaf(),variables=15)
    with pytest.raises(ValueError,match='bounded'):proposals_for_parent(source)
    with pytest.raises(ValueError,match='bounded'):proposals_for_medium_parent(dict(source,variables=19))


def test_medium_chart_and_cube_profiles_replay_the_small_arithmetic_control_identically():
    import numpy as np
    parent=ancestor17_Q2_10_variables();proposal=proposals_for_parent(parent)[0]
    chart=canonical_chart(proposal);assert canonical_medium_chart(proposal)==chart
    assert all(np.array_equal(a,b) for a,b in zip(cube(chart),medium_cube(chart)))


def test_old_canonical_and_cube_width_caps_remain_unchanged():
    proposal=dict(proposed_variables=16,modulus=17)
    with pytest.raises(ValueError,match='bounded'):canonical_chart(proposal)
    with pytest.raises(ValueError,match='bounded'):cube(dict(variables=17))
    with pytest.raises(ValueError,match='bounded'):medium_cube(dict(variables=18))
