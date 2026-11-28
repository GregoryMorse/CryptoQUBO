from scripts.search_parent_grammar_feasibility_first import positive_violation_status


def test_positive_lp_incumbent_does_not_certify_infeasibility_at_timeout():
    assert positive_violation_status(2) == 'bounded_lp_infeasible'  # optimal
    for status in (9, 11, 12, 17):  # time, interrupt, numeric, memory limits
        assert positive_violation_status(status) == 'unknown'
