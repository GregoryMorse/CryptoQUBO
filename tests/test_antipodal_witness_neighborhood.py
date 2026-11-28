import numpy as np
import pytest
from compiler.antipodal_witness_neighborhood import (
    geometry, build_model, run_neighborhood, verify_half_candidate, is_zero_field)
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.exactify_fixed_modular_candidate import qubo_energies


@pytest.mark.parametrize('p', [3, 5, 7, 11, 19])
def test_complete_antipodal_orbits_include_mixed_radices(p):
    e = load_modular_cache()[p, 1, False]
    g = geometry(p, e[2], e[3], e[6])
    assert len(g['groups']) == (p - 1) // 2
    assert verify_half_candidate(g, tuple(e[6]))
    assert len(g['rhs']) == 1 << (g['n'] - 1)
    if p == 19:
        assert e[2] != e[3]


def test_local_budget_rejects_zero_release_but_accepts_one_needed_witness_change():
    import gurobipy as gp
    e = load_modular_cache()[5, 1, False]
    g = geometry(5, e[2], e[3], e[6]); n = g['n']
    aliases = [(i, 0, 1) for i in range(n)]
    aliases[0], aliases[1] = aliases[1], aliases[0]
    changed = restrict_coefficients(e[6], aliases, n)
    assert verify_half_candidate(g, changed)
    needed = sum(qubo_energies([g['bits'][w]], changed)[0] != 0 for w in g['care'])
    assert needed == 1
    for budget in (0, 1):
        model, q, maximum, active = build_model(g, 1, range(len(g['rhs'])), integer=True, release_budget=budget)
        with model:
            model.addConstr(q == np.asarray(changed)); model.Params.TimeLimit = 5
            model.optimize()
            assert model.Status == (gp.GRB.INFEASIBLE if budget == 0 else gp.GRB.OPTIMAL)


def test_lp_first_search_reduces_an_inflated_known_source():
    import json
    e = load_modular_cache()[5, 1, False]
    g = geometry(5, e[2], e[3], tuple(3 * v for v in e[6]))
    result = run_neighborhood(g, seconds=10)
    assert result['strict_peak_gain']
    assert verify_half_candidate(g, tuple(result['coefficients']))
    assert result['physical_score'][0] == 1
    assert isinstance(result['retired_source_orbits'], int)
    json.dumps(result)


def test_full_half_cube_mode_never_returns_a_partial_cube_incumbent():
    import json
    e = load_modular_cache()[5, 1, False]
    g = geometry(5, e[2], e[3], tuple(2 * v for v in e[6]))
    saved = []
    result = run_neighborhood(g, seconds=10, checkpoint=lambda r: saved.append(json.dumps(r)),
                              load_full_half_cube=True)
    assert result['strict_peak_gain'] and saved
    assert len(result['known_constraint_words']) == len(g['rhs'])
    assert result['all_half_cube_constraints_loaded_before_solve']
    assert all(r['violated_half_cube_rows'] == 0 for r in result['unverified_integer_candidates'])


def test_nonzero_field_or_uncentered_interfaces_are_not_silently_quotiented():
    e = load_modular_cache()[5, 1, False]
    bad = list(e[6]); bad[0] += 1
    assert not is_zero_field(bad, 6)
    with pytest.raises(ValueError):
        geometry(5, e[2], e[3], bad)
    with pytest.raises(ValueError):
        geometry(5, (1, 1, 2), e[3], e[6])
