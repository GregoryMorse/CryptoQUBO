import numpy as np
from scripts.polish_dyadic_semantic_integer_cell import assembled_shifts,worst_invalid_words
from scripts.search_free_parent_semantic_cell import counter_control,dyadic_case
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.dyadic_terminal_fold_qubo import global_coefficients


def test_assembled_norm_bound_matches_all_eleven_copy_equalities():
    source=np.asarray(dyadic_case('original')['known_coefficients'])
    assert max(abs(source+assembled_shifts()))==max(map(abs,global_coefficients(tuple(map(int,source)))))


def test_gap_oracle_allows_valid_zeros_but_rejects_every_invalid_zero():
    case=counter_control();zero=np.zeros(case['coefficient_count'])
    words=worst_invalid_words(case,zero,limit=64)
    assert len(words)==24
    for word in words:
        assert not case['valid'][int(word)&7,int(word)>>3]


def test_known_integer_source_has_no_semantic_violations():
    case=dyadic_case('original')
    assert not len(worst_invalid_words(case,case['known_coefficients']))
