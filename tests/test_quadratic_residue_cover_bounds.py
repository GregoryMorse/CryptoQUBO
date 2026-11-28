from compiler.quadratic_residue_cover_bounds import is_prime,intersection_size,output_width_lower_bound


def test_character_intersection_formula_all_small_odd_primes_and_centers():
    for p in range(3,128,2):
        if not is_prime(p):continue
        A={x*x%p for x in range(p)}
        for t in range(p):assert intersection_size(p,t)==len(A&{(t-x)%p for x in A})


def test_cover_bound_beats_information_bound_where_appropriate():
    assert [output_width_lower_bound(p)for p in(7,23,31,47,59)]==[3,5,5,6,6]
    assert output_width_lower_bound(13)==3
    assert output_width_lower_bound(25)==4


def test_minus_three_moment_obstruction_scales_without_basis_enumeration():
    from compiler.quadratic_residue_cover_bounds import tight_minus_three_obstruction
    assert not tight_minus_three_obstruction(13)
    for p,k in((29,4),(61,5),(509,8),(1021,9),(4093,11)):
        assert tight_minus_three_obstruction(p)and output_width_lower_bound(p)>=k+1


def test_frontier_planner_does_not_enumerate_provably_too_short_outputs(monkeypatch):
    from scripts import plan_square_radix_frontier as planner
    def forbidden(*a,**kw):raise AssertionError('bound should reject before enumeration')
    monkeypatch.setattr(planner,'find_valid_bases',forbidden)
    assert planner.output_basis_count(23,4,100)==(0,False)
