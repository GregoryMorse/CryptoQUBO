from compiler.signature_certificate_coarsening import terminal_count_coarsening,push_certificate
from scripts.prepare_multi_context_signature import descriptor


def test_forgetting_one_retained_bit_adds_it_to_the_count():
    fine=descriptor((33,34,36));coarse=descriptor((33,34));mapping=terminal_count_coarsening(fine,coarse)
    assert set(mapping)==set(range(28))
    for count in range(6):
        for context in range(8):
            assert mapping[context+8*count]==(context&3)+4*(count+(context>>2))


def test_pushing_merges_exact_integer_weights_and_removes_cancelled_zeros():
    source=dict(zero_word_weights=[(0,7),(4,-7)],inequality_word_weights=[(1,3),(5,2)])
    mapped=push_certificate(source,1,[0,1,0,1])
    assert mapped==dict(zero_word_weights=[],inequality_word_weights=[(1,5)])
