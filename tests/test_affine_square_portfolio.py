from scripts.run_affine_square_witness_portfolio import complete_bases,canonical,values


def test_complete_sequence_generator_has_no_gaps():
    bases=list(complete_bases(12,4))
    assert bases and len(bases)==len(set(bases))
    for b in bases:assert set(values(b,97))==set(range(13))


def test_square_pair_canonicalization_respects_scaling_and_literal_gauges():
    p=13;L=[1,2,4,4,7];R=[4,10,12]
    base=canonical(L,R,0,0,p)
    assert base==canonical([3*w%p for w in L],[9*w%p for w in R],0,0,p)
    assert base==canonical([-L[0],*L[1:]],R,L[0],0,p)
