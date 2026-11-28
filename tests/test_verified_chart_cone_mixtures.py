from scripts.probe_verified_chart_cone_mixtures import primitive_mixture,search_pair


def certificate(q):
    return dict(status='sat',mode='product',modulus=2,target=1,left_basis=[1],right_basis=[1],
                auxiliary_bits=0,coefficients=q,max_abs_coefficient=max(map(abs,q)))


def test_signed_primitive_combination_preserves_the_exact_polynomial():
    a,b = (-1,-1,0,2),(-2,-2,1,3)
    assert primitive_mixture(a,b,2,-1) == ((0,0,-1,1),1)
    assert primitive_mixture(a,a,1,-1) == (None,0)
    assert primitive_mixture(a,b,4,-2) == ((0,0,-1,1),2)


def test_solver_free_signed_mixture_finds_lower_height_and_checks_the_entire_cube():
    result = search_pair(certificate((-1,-1,0,2)),certificate((-2,-2,1,3)),
                         seconds=2,weight_bound=4,second_bound=2)
    assert result['status'] == 'sat' and result['best_score'][0] == 1
    output = result['certificates'][0]
    assert output['coefficients'] == (0,0,-1,1)
    assert output['verification']['minimum_invalid_energy'] == 1
    assert output['coefficient_solver_used'] is False
