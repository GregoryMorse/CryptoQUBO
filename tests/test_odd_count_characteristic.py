from itertools import combinations
from pathlib import Path
import sys
import pytest
from compiler.odd_count_characteristic import prepare,representative,quotient_code,verify_class,enumerate_classes
from compiler.two_count_clique_linearization import pair_rows,clique


def fixture():
    q = [1 << i for i,_ in enumerate(combinations(range(6),2))]
    rows = pair_rows(q,6)
    return prepare(q,6,[],clique(rows,56),[3])


def test_quotient_norm_geometry_and_observables_match_every_physical_mask():
    p = fixture()
    assert p['quotient_variables'] == 5
    rows = pair_rows(p['quadratic'],p['width'])
    for mask in range(64):
        code = quotient_code(p,mask)
        rep = representative(p,code)
        assert p['frame'].reduce(mask^rep)[1] >> len(p['U']) == 0
        assert mask.bit_count()%2 == code.bit_count()%2
        assert p['K'].reduce(clique(rows,mask)^clique(rows,rep))[0] == 0


def test_complete_small_cnf_census_agrees_with_exhaustive_quotient_geometry():
    p = fixture()
    expected = []
    for code in range(1 << p['quotient_variables']):
        try:
            verify_class(p,code)
        except ValueError:
            continue
        expected.append(code)
    r = enumerate_classes(p,backend='cnf',seconds=3)
    assert r['complete']
    assert sorted(row['code'] for row in r['classes']) == expected


def test_representative_is_not_itself_a_range_or_qubo_certificate():
    p = fixture()
    code = quotient_code(p,56)
    assert verify_class(p,code) == 56
    r = enumerate_classes(p,backend='cnf',seconds=2)
    assert all(v['entire_2powerU_parity_coset_STILL_needs_integer_range'] for v in r['classes'])


def test_even_norm_and_changed_geometry_fail_closed():
    p = fixture()
    with pytest.raises(ValueError,match='odd'):
        verify_class(p,0)
    with pytest.raises(ValueError,match='original'):
        verify_class(p,1)


def test_native_quotient_census_agrees_with_independent_cnf_control():
    package = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'
    if sys.platform == 'win32' or not package.is_dir():
        pytest.skip('isolated Linux native XOR runtime unavailable')
    p = fixture()
    a = enumerate_classes(p,backend='cnf',seconds=2)
    b = enumerate_classes(p,package=package,seconds=2)
    assert b['complete'] and a['complete']
    assert {v['code'] for v in a['classes']} == {v['code'] for v in b['classes']}
