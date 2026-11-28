import copy
import json
from pathlib import Path

import pytest
from compiler.arithmetic_lineage_certificate import replay, replay_seed
from compiler.arithmetic_unit_sections import paired_section
from compiler.inverse_witness_groups import census
from compiler.modular_arithmetic_basis import prepare, quotient
from compiler.signed_count_coordinates import project
from scripts.admit_real_coordinate_gains import audit
from scripts.admit_arithmetic_lineage_gains import unit_targets
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

ROOT = Path(__file__).resolve().parents[1]


def recorded49():
    directory = ROOT/'research_results/compact_campaign_20261001/round2472'
    source = json.loads((directory/'beams.json').read_bytes())
    point = json.loads((directory/'private49_0.json').read_bytes())
    parent = next(r['parent'] for r in source['parents'] if r['modulus'] == 49)
    seed = next(r['chart'] for r in source['seeds'] if r['id'] == point['arithmetic_coordinate_seed_id'])
    return point, seed, parent


def test_recorded_prime_power_arrow_replays_without_an_energy_restriction():
    point, seed, parent = recorded49()
    result = replay(point, seed, parent)
    assert result['arrows'][0]['child_variables'] == 13
    assert result['arrows'][0]['complete_unit_pairs'] == 42
    assert result['intermediate_energy_identity_claimed'] is False


@pytest.mark.parametrize('change', ['seed', 'proposal', 'decoder', 'care', 'kind', 'fake_QUBO'])
def test_lineage_rejects_material_or_scope_mutations(change):
    point, seed, parent = recorded49()
    if change == 'seed': seed['source_verified_parent_fingerprint'] = '0'*64
    elif change == 'proposal': point['arithmetic_coordinate_lineage'][0]['proposal']['root_denominator'] += 1
    elif change == 'decoder': point['right_offset'] += 1
    elif change == 'care': point['mapped_source_zero_words'] = point['mapped_source_zero_words'][1:]
    elif change == 'kind': point['arithmetic_coordinate_lineage'][0]['kind'] = 'unreviewed'
    else: seed['coefficients'] = [0]*106
    with pytest.raises(ValueError): replay(point, seed, parent)


def test_count_arrow_replays_from_a_complete_published_graph():
    parent = dict(modulus=8, target=1, variables=3, auxiliary_bits=0, left_offset=1,
                  right_offset=1, left_weights=[2,4,4], right_weights=[2,4,4], coefficients=[0]*7)
    parent['verification'], _ = audit(parent)
    seed = {k:copy.deepcopy(parent[k]) for k in ('modulus','target','variables','auxiliary_bits',
            'left_offset','right_offset','left_weights','right_weights')}
    seed.update(mapped_source_zero_words=list(range(8)), arithmetic_only_NOT_a_QUBO=True,
                source_verified_parent_fingerprint=inverse_leaf_fingerprint(parent),
                arithmetic_section_rule='published_complete_zero_graph')
    p = project(seed, [1,2], mode='binary')
    point = canonical_medium_chart(p)
    point['arithmetic_coordinate_lineage'] = [dict(kind='signed_count', proposal=p)]
    assert replay(point, seed, parent)['arrows'][0]['child_variables'] == 2


def test_modular_basis_arrow_replays_from_verified_seed():
    parent = dict(modulus=5,target=1,variables=3,auxiliary_bits=1,left_offset=1,right_offset=1,
        left_weights=[1,2,0],right_weights=[2,1,0],coefficients=[0,1,1,0,0,-2,0])
    parent['verification'], _ = audit(parent)
    seed = paired_section(parent, census(parent), 'verified_zero_section')
    p = quotient(seed, prepare(seed))
    point = canonical_medium_chart(p)
    point['arithmetic_coordinate_lineage'] = [dict(kind='modular_basis', proposal=p)]
    assert replay(point, seed, parent)['arrows'][0]['child_variables'] == 2


def test_prime_power_transport_does_not_silently_claim_nonunit_targets():
    assert len(unit_targets(49)) == 42
    assert 7 not in unit_targets(49)
    assert len(unit_targets(41)) == 40
