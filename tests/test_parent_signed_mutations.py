from itertools import product

from scripts.probe_parent_signed_mutations import as_map,sign_row


def test_majority_reorientation_integer_transport_on_the_entire_cube():
    for a,b,c in product((0,1),repeat=3):
        x=(a,b,c)
        def z(mask):return sum(v^(mask>>i&1) for i,v in enumerate(x))//2
        for old,new in product(range(8),repeat=2):
            row=sign_row(4,3,(0,1,2),old,new)
            assert row[4] in (1,-1)
            assert sum(i*j for i,j in zip(row,(1,*x,z(old))))==z(new)


def test_unchanged_choice_cannot_be_combined_with_a_change_to_the_same_axis():
    assert as_map([((4,2),(6,None)),((7,1),(4,2))])=={4:2,6:None,7:1}
    assert as_map([((4,2),),((4,None),)]) is None


def test_incompatible_old_count_must_have_zero_weight():
    from scripts.probe_conditioned_even_rewrite import permitted_support
    assert permitted_support((1,0),[(0,0),(3,1)],1)==(1,2)
    assert permitted_support((1,0),[(0,0),(0,1)],1) is None
