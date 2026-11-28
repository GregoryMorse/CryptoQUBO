from compiler.square_root_pair_matching import pair_matching


def values(weights,p):
    return[sum(w*(i>>j&1)for j,w in enumerate(weights))%p for i in range(1<<len(weights))]


def test_binary_square_seven_has_a_genuine_Hall_obstruction():
    r=pair_matching(7,values([1,2,4],7),values([1,2,4],7))
    assert r['status']=='exact_pair_sum_Hall_obstruction'and r['Hall_left_count']>r['Hall_neighbor_count']


def test_known_square_thirteen_chart_passes_necessary_test():
    r=pair_matching(13,values([1,2,4,4,7],13),values([4,10,12],13))
    assert r['status'].startswith('pair_sum_matching_necessary_test_passed')
    assert len(r['matched_pairs'])==r['unique_output_square_classes']
    assert len({tuple(c['pair_signature'])for c in r['matched_pairs']})==len(r['matched_pairs'])
