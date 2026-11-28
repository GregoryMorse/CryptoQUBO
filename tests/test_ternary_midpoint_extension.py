from itertools import product
import random

from compiler.ternary_midpoint_extension import fit_extension, solve_ternary_rows
from compiler.ternary_shifted_series import _audit_assembly, _program, multiply, key, normal_form
from scripts.fit_ternary_shared_tail_state import care_rows


def test_valuation_pivots_match_bruteforce_on_small_nonunit_systems():
    rng=random.Random(19)
    for modulus,exponent in ((3,1),(9,2),(27,3)):
        for _ in range(20):
            a=[[rng.randrange(modulus) for _ in range(2)] for _ in range(3)]
            b=[rng.randrange(modulus) for _ in range(3)]
            got=solve_ternary_rows(a,b,exponent)
            def valid(v):return all((sum(x*y for x,y in zip(row,v))-r)%modulus==0 for row,r in zip(a,b))
            wanted=next((v for v in product(range(modulus),repeat=2) if valid(v)),None)
            assert (got is None)==(wanted is None)
            if got is not None: assert valid(got)


def test_pair_only_correction_has_an_explicit_unrepresented_quartet():
    r,pair=fit_extension(12,'oriented_raw')
    assert pair is None and r['status']=='exact_module_exclusion'
    assert [1,1,1,1,1,0,0,0,0,0,0,0] in r['first_unrepresented_keys']
    assert 2*3**11 in r['first_unrepresented_values']


def test_one_state_mod3_product_has_no_separable_selector():
    # For one fixed sign, even allow *arbitrary* univariate terms rather
    # than only the terms affine in a particular ternary raw encoding.
    arithmetic=0
    for f,g,d in ((f,g,d) for f in product(range(3),repeat=2) for g in product(range(3),repeat=3) for d in (1,2)):
        a=(0,*f)
        h=[[(i*j-a[i]-g[j])*d%3 for j in range(3)] for i in range(3)]
        if any(v==2 for row in h for v in row):
            continue
        arithmetic+=1
        sets=[{j for j,v in enumerate(row) if v} for row in h]
        assert any(not (x<=y or y<=x) for x,y in product(sets,repeat=2))
    assert arithmetic>0
    assert len(dict(care_rows()))==54


def test_two_exposed_mononomials_share_a_lifted_pair():
    n=12; m=3**n
    x,y=normal_form(n,5)
    assert multiply(x,y,m)=={key(n):1}
    trace=[]
    leaf,atoms,*_=_program(n,5,trace)
    assert leaf['variables']==116 and leaf['auxiliary_bits']==0
    assert [t[0] for t in trace].count('trit')==3
    assert [t[0] for t in trace].count('product')==2
    assert _audit_assembly(leaf,atoms)>0
