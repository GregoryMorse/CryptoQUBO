from itertools import product
from compiler.count_word_join import old_cover_table,find_against,add


def test_two_word_join_keeps_inside_choices_and_matches_exhaustive_search():
    columns=[1,2,4,3];old=old_cover_table(columns,2);table={};points=[]
    for outside,inside in product(range(4),range(8)):
        point=dict(outside=outside,inside=inside,word=(outside,inside));points.append(point)
        assert add(table,point) and not add(table,dict(point))
    for a,b,c,d in product(range(4),range(8),range(4),range(8)):
        result=find_against(table,a,b,c,d,old,maximum_old=1)
        expect=any(a^p['outside']==c and (b^p['inside']^d) in old and
            old[b^p['inside']^d].bit_count()<=1 for p in points)
        assert (result is not None)==expect
    # Same outside with different inside keys MUST NOT be collapsed.
    assert len(table[1])==8


def test_original_truth_keys_are_not_truncated_to_machine_words():
    table={};point=dict(outside=(1 << 1000)|3,inside=5,word='wide')
    assert add(table,point)
    assert find_against(table,3,0,1 << 1000,5,{0:0},maximum_old=0)['other']==point
