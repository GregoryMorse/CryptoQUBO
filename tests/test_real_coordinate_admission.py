import copy
import pytest
from scripts.admit_real_coordinate_gains import audit, frontier
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def toy():
    # Three units of p=7 are not enough: use p=3 with both units and one
    # genuinely charged shared decoder wire. Q=0 is exactly valid here.
    return dict(modulus=3, target=1, variables=1, auxiliary_bits=0,
                left_offset=1, right_offset=1, left_weights=[1], right_weights=[1],
                coefficients=[0, 0])


def test_independent_admission_oracles_agree_on_complete_unit_coverage():
    vector, scalar = audit(toy())
    assert vector['unit_pairs'] == scalar['unit_pairs'] == 2
    assert vector['all_zero_words'] == [0, 1]


@pytest.mark.parametrize('kind', ['energy', 'decoder'])
def test_independent_admission_rejects_material_mutations(kind):
    point = toy()
    if kind == 'energy':
        point['coefficients'][-1] += 1
    else:
        point['right_offset'] += 1
    with pytest.raises(ValueError):
        audit(point)


def test_cap_frontier_keeps_more_variables_when_they_buy_lower_coefficients():
    compact = toy()
    compact['coefficients'] = [8, 0]
    low = copy.deepcopy(compact)
    low.update(variables=2, left_weights=[1, 1], right_weights=[1, 1], coefficients=[1, 0, 0, 0])
    dominated = copy.deepcopy(low)
    dominated['coefficients'] = [2, 0, 0, 0]
    options = frontier([compact, low, dominated])
    assert [p['variables'] for p in options] == [1, 2]
    assert {inverse_leaf_fingerprint(p) for p in options} == {
        inverse_leaf_fingerprint(compact), inverse_leaf_fingerprint(low)}
