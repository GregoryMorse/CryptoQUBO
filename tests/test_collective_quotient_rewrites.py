from scripts.probe_majority_quotient_rewrite import gf2_basis,reduce_column
from scripts.probe_reused_output_quotient import truth_columns


def test_exact_quotient_reconstruction_retains_original_column_labels():
    columns=[0b00110011,0b01010101,0b00001111]
    basis=gf2_basis(columns)
    for mask in range(8):
        column=0
        for index,value in enumerate(columns):
            if mask>>index&1:
                column^=value
        remainder,recovered=reduce_column(column,basis)
        assert remainder==0 and recovered==mask
    assert reduce_column(0b10000000,basis)[0]!=0


def test_majority_input_complement_is_an_existing_affine_quotient_term():
    a,b,c=0b10101010,0b11001100,0b11110000
    majority=(a&b)|(a&c)|(b&c)
    complement_a=255^a
    changed=(complement_a&b)|(complement_a&c)|(b&c)
    assert changed^majority == b^c
    assert reduce_column(changed^majority,gf2_basis([a,b,c,255]))[0]==0


def test_complete_truth_columns_match_all_eight_input_patterns():
    columns=truth_columns(0b10101010,0b11001100,0b11110000,255)
    # These input columns enumerate all8 words, so truth-code synthesis is
    # the identity on all256 scalar functions. It also tests NOT masking.
    assert columns==list(range(256))
