from itertools import product
import numpy as np
from scripts.repair_carry_with_domain_cone import literal_atom_columns,termwise_atom_seed,verify_care_cell
from scripts.polish_streaming_fixed_leaf import features
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from random import Random
import pytest


def test_all_pair_triangle_atoms_are_nonnegative_and_unit_on_their_local_pattern_pairs():
    T,_,_=literal_atom_columns(4);_,F=features(range(16),4);values=F.astype(np.int64)@T
    assert np.isin(values,(0,1)).all()


def test_arbitrary_integer_cell_has_an_exact_feasible_termwise_domain_cone_seed():
    T,_,lookup=literal_atom_columns(5);rng=Random(875)
    for _ in range(5):
        q=[rng.randrange(-12,13)for _ in range(16)];lam,a=termwise_atom_seed(q,5,lookup,T.shape[1]);expected=np.asarray(q)
        expected[-1]+=lam-1
        assert np.array_equal(T@a,expected)and np.all(a>=0)


def test_domain_cone_replay_rejects_positive_teacher_offsets_and_truncated_floats():
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=2,outputs=1,
        input_words=[0,1,2,3],variants=[dict(output_codes=[0,0,0,1])])
    oracle=CareOutputOracle(data,0);q=[0,0,3,1,-2,-2,0]
    assert verify_care_cell(oracle,q).shape==(4,2)
    with pytest.raises(ValueError,match='teacher'):verify_care_cell(oracle,q[:-1]+[1])
    with pytest.raises(ValueError,match='integer'):verify_care_cell(oracle,list(map(float,q)))
