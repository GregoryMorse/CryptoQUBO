from scripts.search_collective_cell_rewrites import materialize_cell,has_zero_field,candidate_witness_rows
from scripts.verify_scalar_zero_face_exclusion import integer_energy


def test_weighted_six_materialization_is_exact_nonnegative_and_complement_invariant():
    cell=dict(kind='weighted6_count3or4',axes=[0,1,2,3,4,5],flips=[0,0,0,1,1,1],weights=[2,1,1,1,1,1])
    q=materialize_cell(cell,6)
    assert has_zero_field(q,6) and max(map(abs,q))==2
    for w in range(64):
        count=2*(w&1)+sum(((w>>i)&1)^cell['flips'][i] for i in range(1,6))
        expected=(count-3)*(count-4)//2
        assert integer_energy(q,w,6)==integer_energy(q,w^63,6)==expected>=0


def test_witness_capacity_filter_drops_impossible_and_duplicate_energy_conditions():
    assert candidate_witness_rows([[1,0],[1,0],[0,1],[1,1]],[1,1,2,3],1)==[0]
    assert candidate_witness_rows([[3,1],[1,0]],[8,7],3,maximum_multiplicity=3)==[0]
