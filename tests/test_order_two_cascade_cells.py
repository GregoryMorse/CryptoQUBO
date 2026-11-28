from scripts.search_order_two_cascade_cells import match_cascade,evaluate_cell,first_cells


def columns(n):
    return [sum(((w>>i)&1)<<w for w in range(1<<n))for i in range(n)]


def test_cascade_finds_a_cubic_function_no_parallel_quadratic_cells_can_match():
    C=columns(5);majority=(C[0]&C[1])^(C[0]&C[2])^(C[1]&C[2])
    target=(majority&C[3])^C[4]
    report=match_cascade(C,target,32,sample_rows=8)
    assert report['winner'] is not None
    q=report['winner']
    for w in range(32):
        bits=[(w>>i)&1 for i in range(5)]
        first=evaluate_cell(q['first_cell'],bits)
        second=[first]+[bits[i]for i in q['second_cell']['prefix_inputs']]
        value=int(all(second))if q['second_cell']['kind']=='and2'else int(sum(second)>=2)
        value^=q['affine_phase_constant']^(q['first_state_decoder_phase']&first)
        value^=sum(bits[i]for i in q['affine_phase_prefix_bits'])&1
        assert value==((target>>w)&1)


def test_first_cells_do_not_merge_affine_equivalent_internal_coordinates():
    C=columns(3);full=(1<<8)-1;cells=first_cells(C,full)
    assert min(C[0]&C[1],(C[0]&C[1])^full)in cells
    assert min((C[0]^full)&C[1],((C[0]^full)&C[1])^full)in cells


def test_complete_negative_is_scoped_to_the_two_state_cascade_family():
    C=columns(5);target=C[0]&C[1]&C[2]&C[3]&C[4]
    report=match_cascade(C,target,32,sample_rows=7)
    assert report['winner'] is None and report['exhausted']
    assert report['first_cells_visited']==report['distinct_first_cell_truths_up_to_output_complement']
