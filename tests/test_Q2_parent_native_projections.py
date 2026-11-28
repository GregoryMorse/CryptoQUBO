import copy
import pytest
from scripts.probe_Q2_parent_native_projections import projection_inventory,rank_one_exchange_inventory,run,replay
from scripts.propose_minimum_support_dictionary import source_dictionary
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_Q2_source_inventory_is_not_the_primary_source_dictionary():
    from tests.shared_inverse_ancestor_fixtures import ancestor23_Q2_12_variables
    parent=ancestor23_Q2_12_variables();data=source_dictionary(parent)
    literals,labels,inventory=projection_inventory(parent,data,[1,2])
    assert len(literals)==12 and data[1].shape[1]==320
    eligible=[r for r in inventory if r['arithmetic_feasible']and not r['geometric_conflicts']]
    assert sum(len(r['removed_native_coordinates'])==1 for r in eligible)==12
    assert sum(len(r['removed_native_coordinates'])==2 for r in eligible)==45


def test_unchanged_Q2_control_passes_full_feasibility_and_rejects_readout_tampering(tmp_path):
    result=run(13,tmp_path/'control.json',drops=[0],seconds=10,maximum_variants=1,polish_seconds=.2)
    assert result['independent_replay']['integer_positive_projections_replayed']==1
    changed=copy.deepcopy(result);changed['records'][0]['selected_readout_weights'][0][0]^=1
    with pytest.raises(ValueError,match='provenance'):replay(changed)


def test_exact_projective_window_filter_finds_the_47_frontier_without_a_MIP_master():
    # This is a historical geometry control, not today's moving Pareto point.
    from scripts.seed_verified_disjoint_inverse_parents import literal_parent
    from sat_qubo.modular_cache import load_modular_cache
    parent=literal_parent(47,load_modular_cache()[47,1,False]);data=source_dictionary(parent)
    literals,labels,inventory=rank_one_exchange_inventory(parent,data)
    assert len(literals)==14 and len(inventory)==69
    assert sum(not row['geometric_conflicts']for row in inventory)==28
    assert all(len(row['selected_support'])<14 for row in inventory)
