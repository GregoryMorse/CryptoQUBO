from scripts.profile_carry_bank_quotients import profile


def test_exact_bank_rank_increase_does_not_imply_containment_or_function_inclusion():
    d=profile([1,2,3],[1,4,8],1)
    assert d['old_rank']==2 and d['new_rank']==3 and d['union_rank']==4
    assert not d['old_is_subspace_of_new'] and not d['new_is_subspace_of_old']
    assert d['old_functions_missing_as_individual_new_functions']==2
    d=profile([1,2,3],[1,2,4],3)
    assert d['old_is_subspace_of_new'] and d['old_functions_missing_as_individual_new_functions']==1
    assert d['target_in_both_spans']
