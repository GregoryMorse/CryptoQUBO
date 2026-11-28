"""Synthetic selector clauses only; these toy rows are not Farkas proofs."""
from compiler.active_context_cuts import compact


def chart():
    return dict(modulus=4,target=1,variables=2,auxiliary_bits=1,left_offset=1,right_offset=1,
                left_weights=[2,0],right_weights=[2,0])


def cut(words):return dict(proof=dict(zero_rows=words))


def test_matching_tautologies_and_complement_duplicates_are_removed_exactly():
    result=compact(chart(),[cut([0,1]),cut([0]),cut([3]),cut([0,3])],paired=True,
                   unit_context_bits=[('left',1)])
    assert result['archived_conflicts']==4 and result['tautologies_removed']==1
    assert result['active_conflict_count']==1 and result['exact_remaining_rules']==1
    assert result['exact_combinatorial_equivalence_verified']
    assert result['native_Farkas_validation_performed_here']is False


def test_opposite_forbidden_choices_close_family_without_discarding_a_constraint():
    result=compact(chart(),[cut([0]),cut([1])],paired=True,unit_context_bits=[('left',1)])
    assert result['exact_remaining_rules']==0 and result['active_conflict_count']==2


def test_subsumed_forbidden_patterns_are_losslessly_redundant():
    result=compact(chart(),[cut([0]),cut([0,1]),cut([0,3]),cut([0,2])],context_axes=[0])
    assert result['active_conflict_count']==1 and result['exact_remaining_rules']==2


def test_random_synthetic_clause_banks_preserve_every_rule_not_just_the_count():
    import random
    rng=random.Random(2520)
    for paired in(False,True):
        for _ in range(30):
            bank=[cut(rng.sample(range(4),rng.randrange(5)))for _ in range(rng.randrange(1,18))]
            kwargs=dict(paired=paired,unit_context_bits=[('left',1)])if paired else dict(context_axes=[0])
            result=compact(chart(),bank,**kwargs)
            assert result['exact_combinatorial_equivalence_verified']
