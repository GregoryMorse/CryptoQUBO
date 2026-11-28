from scripts.screen_collective_four_gate_codes import linear_code_maps,mapped_codes,popcount_codebooks
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def test_all_linear_four_to_three_parity_maps_modulo_true_output_permutations():
    triples=linear_code_maps();assert len(triples)==51 and len(set(triples))==51
    expanded=linear_code_maps(True);assert len(expanded)==136 and len(set(expanded))==136
    assert len(linear_code_maps(rank_deficient_only=True))==23
    assert len(linear_code_maps(True,rank_deficient_only=True))==52
    for rows in expanded:
        assert 1<=len(BinarySpan(rows).basis)<=3 and rows[0]^rows[1]^rows[2]==15
        for phase in (0,0xa594):
            codes=mapped_codes(list(range(16)),rows,phase)
            assert all(code.bit_count()%2==(p.bit_count()%2)^((phase>>p)&1) for p,code in enumerate(codes))


def test_symmetric_codebooks_include_degenerate_and_distinct_correct_parity_choices():
    books=popcount_codebooks();assert len(books)==len(set(books)) and books
    assert all(book[0]==0 and all(c.bit_count()%2==s%2 for s,c in enumerate(book)) for book in books)
    assert any(len(set(book))==5 for book in books)
    assert any(len(set(book))==2 for book in books)
