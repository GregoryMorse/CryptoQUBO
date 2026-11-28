import pytest

from compiler.anchored_prime_square import construct as anchored_construct
from compiler.odd_prime_square import construct, verify
from compiler.prime_square_parent_lift import construct as parent_lift
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.analyze_mixed_projective_capacity import capacity_bound
from scripts.admit_odd_prime_squares import factorized_cube_audit
from scripts.probe_prime_square_parent_charts import antipodal_attachment_bound, audit_native_root_sections
from scripts.search_affine_prime_square_chart import census_ternary_split, search_split_ratio
from sat_qubo.shared_crt import carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, metrics, residues, scaled_target,
    verify_shared_leaf_certificate,
)


@pytest.mark.parametrize("p,n,q", [(5,9,3), (7,13,3), (11,25,6), (13,27,3), (17,35,3)])
def test_exact_prime_square_charts_and_unit_retargeting(p, n, q):
    point = construct(p)
    proof = verify(point)
    assert point["variables"] == n and not point["auxiliary_bits"]
    assert metrics(point)["maxQ"] == q
    assert proof["unit_pairs"] == p*(p-1)
    changed = scaled_target(point, 2)
    for word in proof["all_zero_words"]:
        a, b = residues(changed, tuple(word >> i & 1 for i in range(n)))
        assert a*b % (p*p) == 2
    with pytest.raises(ValueError, match="offset"):
        verify(dict(point, right_offset=point["right_offset"]+1))


@pytest.mark.parametrize("m,q,other,method", [
    (121, 3, 13, "integer_anchored_projective_prime_square"),
    (169, 3, 11, "integer_anchored_projective_prime_square"),
    (289, 3, 13, "integer_anchored_projective_prime_square"),
    (361, 4, 13, "integer_anchored_projective_prime_square"),
    (529, 5, 13, "integer_anchored_projective_prime_square"),
])
def test_live_prime_squares_bind_a_full_factor_box(m, q, other, method):
    loaded = compile_shared_inverse_leaf(m, coefficient_cap=q)
    assert loaded["verification"]["proof_method"] == method
    bqm, meta = carry_save_shared_crt_factoring_bqm(7*other, 3, 4, (m,),
                                                    coefficient_cap=16, binding="hybrid-carry")
    state = carry_save_shared_crt_witness(meta, 7, other)
    assert set(state) == set(bqm.variables)
    assert bqm.energy(state) == 0


def test_factorized_integer_audit_checks_entire_289_cube_and_rejects_changed_energy():
    point = construct(17)
    score = factorized_cube_audit(point["coefficients"], point["variables"])
    actual = verify(point)
    assert score["all_zero_words"] == actual["all_zero_words"]
    assert score["assignments"] == 1 << 35
    assert score["minimum_invalid_energy"] == 1
    assert score["conditional_branches"] <= 1 << 13
    coeff = list(point["coefficients"])
    coeff[0] -= 1
    with pytest.raises(ValueError, match="negative"):
        factorized_cube_audit(tuple(coeff), point["variables"])


def test_split_ratio_census_recovers_the_disjoint_compiler_chart_and_next_boundary():
    r = search_split_ratio(17)
    assert r["unordered_matches"] == 408
    assert len(r["disjoint"]) == 48
    assert any(t["left"] == (1,0,3,12) and t["right"] == (1,1,0,0)
               for t in r["disjoint"])
    assert census_ternary_split(19) == dict(prime=19, triples=28, ordered_grids=18,
                                            signed_labelings=4608, collinear=0)


@pytest.mark.parametrize("m,n,q,method,other", [
    (25,9,3,"integer_affine_inverse_square_slope",7),
    (49,12,3,"integer_anchored_projective_prime_square",5),
])
def test_live_small_prime_square_replacements_bind_factor_boxes(m,n,q,method,other):
    point = compile_shared_inverse_leaf(m,coefficient_cap=q)
    assert point["variables"]==n and point["verification"]["proof_method"]==method
    bqm, meta = carry_save_shared_crt_factoring_bqm(3*other,2,3,(m,),coefficient_cap=16,
                                                    binding="hybrid-carry")
    state = carry_save_shared_crt_witness(meta,3,other)
    assert set(state)==set(bqm.variables) and bqm.energy(state)==0


@pytest.mark.parametrize("p,n,q,c", [(7,15,3,3),(19,37,4,5),(23,44,5,6)])
def test_finite_field_parent_lift_has_independent_complete_zero_graph(p,n,q,c):
    parent = compile_shared_inverse_leaf(p)
    point = parent_lift(parent)
    result = verify_shared_leaf_certificate(point)
    assert len(point["prime_square_parent"]["active_columns"])==c
    assert point["variables"]==n and metrics(point)["maxQ"]==q
    assert result["unit_pairs"]==p*(p-1)
    audit = factorized_cube_audit(point["coefficients"],n)
    assert audit["assignments"]==1<<n and audit["all_zero_words"]==result["all_zero_words"]
    with pytest.raises(ValueError,match="right_offset"):
        verify_shared_leaf_certificate(dict(point,right_offset=point["right_offset"]+1))
    active = point["prime_square_parent"]["active_columns"]
    with pytest.raises(ValueError,match="projective"):
        parent_lift(parent,active[:-1])


def test_modulo19_antipodal_word_bound_and_exact_resection_certificates():
    from itertools import combinations

    parent = compile_shared_inverse_leaf(19)
    bound = antipodal_attachment_bound(parent)
    assert (bound["parent_antipodal"],bound["minimum_control_words"])==(9,17)
    assert (bound["minimum_antipodal_with_new_transversal"],bound["resectioned_lower_bound"])==(7,15)
    audit = audit_native_root_sections(parent)
    assert len(audit["records"])==16
    positive = [r for r in audit["records"] if r["status"]=="exact_integer_penalty"]
    assert len(positive)==1 and positive[0]["antipodal_classes"]==9
    q = positive[0]["coefficients"]

    def row(v):
        x = [v>>i&1 for i in range(7)]
        return (1,*x,*(x[i]*x[j] for i,j in combinations(range(7),2)))

    assert all(sum(x*h for x,h in zip(row(v),q))>=int(v not in positive[0]["words"])
               for v in range(128))
    assert all(sum(x*h for x,h in zip(row(v),q))==0 for v in positive[0]["words"])
    for r in audit["records"]:
        if r is positive[0]:
            continue
        assert r["status"]=="exact_infeasibility_of_this_section"
        c = r["dual"]
        good,bad = r["words"],c["bad_words"]
        assert set(bad)==set(range(128))-set(good)
        w = [(bad[i],v) for i,v in c["inequality_weights"]]
        assert all(v>=0 for _,v in w)
        assert sum(v for _,v in w)==c["positive_rhs"]>0
        weights = w+[(good[i],v) for i,v in c["equality_weights"]]
        assert all(sum(v*h for v,h in zip((v for _,v in weights),column))==0
                   for column in zip(*(row(j) for j,_ in weights)))


@pytest.mark.parametrize("m,n,gap",[(49,12,1),(121,21,1),(169,25,1),(289,32,1),(361,32,1),(529,40,1)])
def test_anchored_live_family_exact_components_and_off_domain_anchor(m,n,gap):
    leaf = compile_shared_inverse_leaf(m)
    assert leaf["variables"]==n and leaf["auxiliary_bits"]==0
    meta = leaf["prime_square_parent"]
    assert meta["version"]==2
    audit = component_cube_audit(leaf["coefficients"],n,meta["parent"]["variables"])
    assert audit["assignments"]==1<<n
    assert audit["all_zero_words"]==leaf["verification"]["all_zero_words"]
    assert audit["minimum_invalid_energy"]==gap
    changed = scaled_target(leaf,2)
    for w in audit["all_zero_words"]:
        a,b = residues(changed,[w>>i&1 for i in range(n)])
        assert a*b%m==2
    with pytest.raises(ValueError,match="changed anchored field"):
        verify_shared_leaf_certificate(dict(leaf,right_offset=(1+leaf["right_offset"])%m))


def test_a_common_boolean_vanishing_anchor_is_required_for_selector_elimination():
    parent = compile_shared_inverse_leaf(19)
    # The unaided five-support chart of the live parent has no such anchor.
    with pytest.raises(ValueError,match="no nonvanishing anchored"):
        anchored_construct(parent,(0,2,4,5,6))
    published = compile_shared_inverse_leaf(361)
    coefficients = list(published["coefficients"])
    coefficients[-1] -= 1
    with pytest.raises(ValueError,match="negative energy"):
        component_cube_audit(coefficients,32,7)


@pytest.mark.parametrize("p,expected",[(7,12),(29,49),(31,50)])
def test_mixed_bank_bound_has_an_exact_nonnegative_cover_dual(p,expected):
    point = compile_shared_inverse_leaf(p)
    report = capacity_bound(point)
    den = report["dual"]["denominator"]
    vals = report["dual"]["nonnegative_weights"]
    assert den>0 and all(v>=0 for v in vals)
    for code,cost in report["optimistic_masks"]:
        assert sum(v for i,v in enumerate(vals) if code>>i&1)<=cost*den
    need = report["banks_required_per_root"]*sum(vals)
    assert report["lower_bound"]==point["variables"]+(need+den-1)//den==expected
