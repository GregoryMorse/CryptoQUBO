from itertools import product
from scripts.scan_parent_lift_feasibility import append_options,fixed_chart


def test_wrapped_append_grammar_is_exact_not_an_interval_assumption():
    for p,basis in((7,(2,3)),(11,(1,3,7)),(13,(4,6,8))):
        actual={a for a,_ in append_options(basis,p)}
        expected=set()
        for a in range(1,p):
            weights=(*basis,a)
            values={sum(b*w for b,w in zip(bits,weights))%p for bits in product((0,1),repeat=len(weights))}
            if len(values)==p:expected.add(a)
        assert actual==expected


def test_complete_cube_LP_discovery_has_a_real_integer_positive_control():
    d=fixed_chart(2,(1,),(1,),seconds=8)
    assert d['status']=='integer_full_cube_verified_NEEDS_independent_audit'
    assert d['assignments']==4 and d['minimum_invalid_energy']>=1
    assert d['auxiliary_bits']==0
