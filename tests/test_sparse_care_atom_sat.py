from itertools import product
from compiler.sparse_care_atom_sat import SparseRelationAtom,synthesize_sparse_care_atoms,verify_sparse_solution
import pytest


def test_any_labels_choose_full_adder_outputs_without_fixing_a_teacher():
    words=list(range(8));features=[[w]for w in words]
    # sum(a,b,c)=s+2carry;only one of the two allowed parity labels is zero.
    zero=tuple(1<<((w.bit_count()%2)|((w.bit_count()//2)<<1))for w in words)
    atom=SparseRelationAtom(0,(0,1),zero);target=[int(w.bit_count()in(1,2))for w in words]
    result=synthesize_sparse_care_atoms(features,[atom],2,target,words,input_count=3,joint_phase=False,seconds=5,
        label_hint=[0 if p==0 else 1 for p in target])
    assert result['status'].startswith('verified')and result['solution']['selected_atoms']==[0]
    assert result['solution']['labels']==[(w.bit_count()%2)|((w.bit_count()//2)<<1)for w in words]
    assert result['SAT_variables_NOT_QUBO_auxiliaries']


def test_joint_phase_coverage_guards_do_not_freeze_the_first_bad_parity():
    # A zero-output cell permits only y=0. The affine phase must absorb x.
    atom=SparseRelationAtom(0,(0,),(1,1))
    result=synthesize_sparse_care_atoms([[0],[1]],[atom],1,[0,1],[0,1],input_count=1,joint_phase=True,
        phase_hint=(0,0),label_hint=[0,1],seconds=5)
    assert result['status'].startswith('verified')and result['solution']['labels']==[0,0]
    assert result['solution']['affine_phase']==(0,1)


def test_incomplete_catalogue_cannot_falsely_accept_uncovered_wrong_codes():
    atom=SparseRelationAtom(0,(0,),(3,3)) # zero on both output labels
    result=synthesize_sparse_care_atoms([[0],[1]],[atom],1,[0,1],[0,1],input_count=1,joint_phase=False,seconds=5)
    assert not result['status'].startswith('verified')and result['scoped_only']


@pytest.mark.parametrize('features',[[[256],[0]],[[-1],[0]],[[0.5],[1.0]]])
def test_input_features_are_not_silently_cast_to_another_relation(features):
    with pytest.raises(ValueError):
        synthesize_sparse_care_atoms(features,[SparseRelationAtom(0,(0,),(1,1))],1,[0,1],[0,1],input_count=1,seconds=1)


def test_eager_and_lazy_compatibility_agree_on_the_full_adder_control():
    atom=SparseRelationAtom(0,(0,1),tuple(1<<((w.bit_count()%2)|((w.bit_count()//2)<<1))for w in range(8)))
    results=[synthesize_sparse_care_atoms([[w]for w in range(8)],[atom],2,[int(w.bit_count()in(1,2))for w in range(8)],
        list(range(8)),input_count=3,joint_phase=False,seconds=5,eager_compatibility=eager)for eager in(False,True)]
    assert all(r['status'].startswith('verified')for r in results)
    assert results[0]['solution']==results[1]['solution']
    assert results[0]['compatibility_clauses']<results[1]['compatibility_clauses']


@pytest.mark.parametrize('factor',[False,True])
def test_factored_cover_helpers_and_concurrent_cuts_preserve_any_feasibility(factor):
    # Duplicate cell placements exercise OR helpers,not only singleton selectors.
    atoms=[SparseRelationAtom(0,(0,),(1,2)),SparseRelationAtom(0,(0,),(1,2))]
    result=synthesize_sparse_care_atoms([[0],[1]],atoms,1,[0,1],[0,1],input_count=1,joint_phase=False,
        factor_coverage=factor,compatibility_batch=1,seconds=5)
    assert result['status'].startswith('verified')
    assert result['solution']['labels']==[0,1]
    assert result['coverage_factored_by_actual_feature_and_output_placement']==factor


def test_small_random_catalogues_agree_with_exhaustive_any_subset_and_phase_search():
    from random import Random
    rng=Random(902907);features=[[0,1],[1,0]];words=[0,1]
    for trial in range(24):
        atoms=[]
        for j in range(4):
            axes=(0,1)if j<2 else(j%2,)
            atoms.append(SparseRelationAtom(j%2,axes,tuple(rng.randrange(1,1<<(1<<len(axes)))for _ in range(2))))
        carry=[rng.randrange(2),rng.randrange(2)];joint=bool(trial%2);expected=False
        for bits in product((0,1),repeat=4):
            for phase in(product((0,1),repeat=2)if joint else[(0,0)]):
                valid=True
                for i in range(2):
                    allowed=[y for y in range(4)if all(not bits[j]or atoms[j].local_zero_masks[features[i][atoms[j].feature]]>>
                        sum((y>>axis&1)<<k for k,axis in enumerate(atoms[j].output_axes))&1 for j in range(4))]
                    target=carry[i]^phase[0]^(phase[1]*i)
                    valid&=bool(allowed)and all(y.bit_count()%2==target for y in allowed)
                expected|=valid
        for factor in(False,True):
            result=synthesize_sparse_care_atoms(features,atoms,2,carry,words,input_count=1,joint_phase=joint,
                factor_coverage=factor,compatibility_batch=1,coverage_batch=1,seconds=5)
            assert result['status'].startswith('verified')==expected
            if not expected:assert result['status'].startswith('scoped_catalog_UNSAT')
