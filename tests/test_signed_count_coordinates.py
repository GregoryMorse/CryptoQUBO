from compiler.signed_count_coordinates import count_basis,encode_count,project


def test_bounded_count_code_is_exact_and_commutes_with_input_complement():
    for k in range(2,9):
        basis=count_basis(k,'bounded_paired');mask=(1<<len(basis))-1
        assert sum(basis)==k
        for word in range(1<<k):
            code=encode_count(word.bit_count(),k,'bounded_paired',word&1)
            opposite=encode_count(k-word.bit_count(),k,'bounded_paired',1-(word&1))
            assert sum(v*(code>>i&1)for i,v in enumerate(basis))==word.bit_count()
            assert code^opposite==mask


def test_signed_count_projection_preserves_all_cube_arithmetic_not_energy():
    chart=dict(modulus=17,target=1,variables=4,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,16,1,16],right_weights=[2,15,2,15],mapped_source_zero_words=list(range(16)),
        arithmetic_only_NOT_a_QUBO=True)
    for mode in('binary','bounded_paired'):
        p=project(chart,[0,1,2,3],mode=mode)
        assert p['proposed_variables']==3 and p['separator_constructed']is False
        assert len(p['mapped_source_zero_words'])>=5


def test_order_two_count_drops_unneeded_decoder_bits_without_hidden_auxiliaries():
    chart=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[4]*3,right_weights=[0]*3,mapped_source_zero_words=list(range(8)),arithmetic_only_NOT_a_QUBO=True)
    p=project(chart,[0,1,2],mode='binary')
    assert p['proposed_variables']==1 and p['left_weights']==[4]and p['right_weights']==[0]
    assert p['dropped_zero_decoder_columns']==[1]
