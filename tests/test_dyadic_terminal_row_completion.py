import numpy as np

from scripts.probe_dyadic_terminal_row_completion import parent_chart,parent_domain,embed_global,verify_domain_rows


def test_parent_domain_contains_both_terminal_output_values():
    words,zero,flipped,domain=parent_chart()
    assert zero.shape==(256,211) and flipped.shape==zero.shape
    assert not np.any(zero@np.asarray(domain)) and not np.any(flipped@np.asarray(domain))
    assert len(set(map(int,words)))==256 and len(domain)==211
    assert verify_domain_rows((0,)*211,zero,flipped) is False


def test_global_domain_embedding_does_not_double_count_copies():
    domain=parent_domain();zero=embed_global((0,)*211);embedded=embed_global(domain)
    assert len(zero)==596
    assert sum(v!=0 for v in zero)==33
    assert zero[-1]==0
    # Cell F is the last coordinate19, embedded at physical22; the parent
    # domain has no F slope and therefore must not constrain it.
    difference=np.asarray(embedded)-np.asarray(zero)
    assert difference[22]==0
