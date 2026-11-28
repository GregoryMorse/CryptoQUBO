from scripts.synthesize_order_two_cell_syndrome import span_basis,reduce_word


def test_affine_syndrome_reduction_preserves_the_exact_representation():
    columns=[0b1100,0b1010,0b1111];basis=span_basis(columns)
    for word in range(16):
        residual,phase=reduce_word(word,basis)
        value=residual
        for i,column in enumerate(columns):
            if phase>>i&1:value^=column
        assert value==word
    assert reduce_word(columns[0]^columns[1],basis)[0]==0


def test_coset_reduction_eliminates_pivots_below_missing_high_bits():
    columns=[0b1000,0b0010];basis=span_basis(columns)
    assert reduce_word(0b0110,basis)[0]==reduce_word(0b0100,basis)[0]==0b0100
    for word in range(16):
        for column in columns:
            assert reduce_word(word^column,basis)[0]==reduce_word(word,basis)[0]
