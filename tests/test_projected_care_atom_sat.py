from itertools import product
from random import Random
from compiler.sparse_care_atom_sat import SparseRelationAtom,synthesize_sparse_care_atoms
from compiler.projected_care_atom_sat import minimal_empty_core,synthesize_projected_care_atoms
import pytest


def test_empty_fiber_core_is_irredundant_and_excludes_only_an_impossible_intersection():
    assert minimal_empty_core([0b0011,0b1100,0b1111],0b1111)==[0,1]
    with pytest.raises(ValueError):minimal_empty_core([0b0011],0b1111)


def test_projected_full_adder_selects_its_own_complete_output_witness():
    atom=SparseRelationAtom(0,(0,1),tuple(1<<((w.bit_count()%2)|((w.bit_count()//2)<<1))for w in range(8)))
    result=synthesize_projected_care_atoms([[w]for w in range(8)],[atom],2,[int(w.bit_count()in(1,2))for w in range(8)],
        list(range(8)),input_count=3,joint_phase=False,seconds=5)
    assert result['status'].startswith('verified')and result['SAT_label_variables']==0
    assert result['solution']['labels']==[(w.bit_count()%2)|((w.bit_count()//2)<<1)for w in range(8)]


def test_projected_core_phase_guard_can_change_the_affine_phase():
    atom=SparseRelationAtom(0,(0,),(1,1))
    result=synthesize_projected_care_atoms([[0],[1]],[atom],1,[0,1],[0,1],input_count=1,joint_phase=True,seconds=5)
    assert result['status'].startswith('verified')and result['solution']['labels']==[0,0]
    assert result['solution']['affine_phase']==(0,1)


def test_projected_model_agrees_with_exact_label_model_on_random_scoped_catalogues():
    rng=Random(908);features=[[0,1],[1,0]]
    for trial in range(40):
        atoms=[SparseRelationAtom(j%2,(0,1)if j<2 else(j%2,),tuple(rng.randrange(1,16 if j<2 else 4)for _ in range(2)))for j in range(4)]
        carry=[rng.randrange(2),rng.randrange(2)];kwargs=dict(input_count=1,joint_phase=bool(trial%2),seconds=5,coverage_batch=1)
        explicit=synthesize_sparse_care_atoms(features,atoms,2,carry,[0,1],compatibility_batch=1,**kwargs)
        projected=synthesize_projected_care_atoms(features,atoms,2,carry,[0,1],**kwargs)
        assert projected['status'].startswith('verified')==explicit['status'].startswith('verified')
        assert projected['compatibility_clauses']==0 and projected['SAT_label_variables']==0
