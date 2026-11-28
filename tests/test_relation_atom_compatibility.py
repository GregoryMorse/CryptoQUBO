from itertools import product
from random import Random
import numpy as np
from pysat.solvers import Solver
from compiler.sparse_care_atom_sat import SparseRelationAtom
from compiler.projected_care_atom_sat import synthesize_projected_care_atoms
from compiler.relation_atom_compatibility import RelationAtomCompatibility


def test_overlap_projection_matches_all_joint_outputs_on_observed_correlated_inputs():
    rng=Random(911)
    for axes_a,axes_b in(((0,1,3),(1,2,3)),((0,1),(2,3)),((0,1),(0,1))):
        F=np.asarray([[x,x^1]for x in range(8)])
        atoms=[SparseRelationAtom(j//6,axes_a if j<6 else axes_b,tuple(rng.randrange(1,1<<(1<<len(axes_a if j<6 else axes_b)))for _ in range(8)))for j in range(12)]
        comp=RelationAtomCompatibility(F,atoms);block=comp.block(0,6)
        for ia,a in enumerate(block['atom_indices_A']):
            for ib,b in enumerate(block['atom_indices_B']):
                bad=False
                for i in range(len(F)):
                    valid=[]
                    for word in range(16):
                        valid.append(all(atoms[j].local_zero_masks[F[i,atoms[j].feature]]>>sum((word>>axis&1)<<k for k,axis in enumerate(atoms[j].output_axes))&1 for j in(a,b)))
                    bad|=not any(valid)
                assert bool(block['incompatible_columns_by_row'][ia]>>ib&1)==bad


def test_biclique_sat_helpers_preserve_exact_pair_conflicts():
    atoms=[SparseRelationAtom(0,(0,),(1,1))for _ in range(3)]+[SparseRelationAtom(1,(0,),(2,2))for _ in range(3)]
    comp=RelationAtomCompatibility([[0,0],[1,1]],atoms);counter=6
    with Solver(name='g4')as solver:
        def var():
            nonlocal counter
            counter+=1;return counter
        record=comp.compile(0,3,solver.add_clause,var)
        assert record['incompatible_pairs']==9 and record['SAT_only_biclique_helpers']==1
        for selected in product((0,1),repeat=6):
            actual=solver.solve(assumptions=[j+1 if selected[j]else-(j+1)for j in range(6)])
            assert actual==(not(any(selected[:3])and any(selected[3:])))


def test_block_compilation_does_not_invent_unobserved_input_combinations():
    atoms=[SparseRelationAtom(0,(0,),(1,2)),SparseRelationAtom(1,(0,),(1,2))]
    comp=RelationAtomCompatibility([[0,0],[1,1]],atoms)
    assert comp.block(0,1)['incompatible_pairs']==0


def test_integrated_pair_blocks_preserve_scoped_any_answers():
    rng=Random(913)
    for trial in range(30):
        atoms=[SparseRelationAtom(j%2,(0,1)if j<2 else(j%2,),tuple(rng.randrange(1,16 if j<2 else 4)for _ in range(2)))for j in range(4)]
        kwargs=dict(input_count=1,joint_phase=bool(trial%2),seconds=5,coverage_batch=2)
        carry=[rng.randrange(2),rng.randrange(2)]
        answers=[synthesize_projected_care_atoms([[0,1],[1,0]],atoms,2,carry,[0,1],compatibility_blocks=enabled,**kwargs)for enabled in(False,True)]
        assert answers[0]['status'].startswith('verified')==answers[1]['status'].startswith('verified')
