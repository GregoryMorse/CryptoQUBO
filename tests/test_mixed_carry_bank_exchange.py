from scripts.search_mixed_carry_bank_exchange import search


def test_mixed_pair_can_improve_even_when_neither_old_selected_subset_nor_new_root_alone_does():
    # Four independent old outputs. a=16is old-only,b=31is a new root.
    # a XOR b equals the whole target15:two new outputs replace four.
    result=search([1,2,4,8,16],[1,2,4,8,31],[0,1,2,3],15)
    assert result['candidate']['outputs']==2 and result['candidate']['old_only_bank_indices']==[4]
    assert result['candidate']['root_bank_indices']==[4]


def test_three_cell_exchange_is_searched_and_original_quotient_replayed():
    result=search([1,2,4,8,16,32],[1,2,4,8,63],[0,1,2,3],15,maximum_new=3)
    assert result['candidate']['outputs']==3 and len(result['candidate']['old_only_bank_indices'])==2
