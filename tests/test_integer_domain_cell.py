from itertools import product
import pytest
from compiler.integer_domain_cell import certify, energy, extended_energy, substitute


AND = [0, 0, 3, 1, -2, -2, 0]


def test_one_integer_port_extension_is_nonnegative_and_strict_off_domain():
    c = certify(AND, 3, [0])
    assert c['padding_gamma'] == {'0': 3}
    for x in range(-12, 14):
        for y, z in product((0, 1), repeat=2):
            value = extended_energy(c, [x, y, z])
            assert value >= 0
            if x not in (0, 1):
                assert value > 0
            elif not value:
                assert z == x*y


def test_all_virtual_ports_satisfy_integer_domain_lemma():
    c = certify(AND, 3, [0, 1, 2])
    for values in product(range(-3, 5), repeat=3):
        value = extended_energy(c, list(values))
        assert value >= 0
        if not value:
            assert all(v in (0, 1) for v in values)
            assert values[2] == values[0]*values[1]


def test_three_input_and_composes_through_a_virtual_count_low_bit():
    # Physical a,b,c,u,g. Virtualr=a+b+c-2u;u=floor((a+b+c)/2).
    cell = certify(AND, 3, [0])
    forms = [[0, 1, 1, 1, -2, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]]
    coefficients = substitute(cell, forms)
    for values in product((0, 1), repeat=5):
        ports = [f[0]+sum(a*b for a, b in zip(f[1:], values)) for f in forms]
        e = energy(coefficients, values)
        assert e == extended_energy(cell, ports) and e >= 0
        if not e:
            a, b, c, u, g = values
            assert u == (a+b+c)//2 and g == a*b*c


def test_uncertified_padding_or_promised_nonvirtual_readout_is_rejected():
    c = certify(AND, 3, [0])
    bad = dict(c, padding_gamma={'0': 0})
    with pytest.raises(ValueError, match='modified'):
        substitute(bad, [[0, 1, 0], [0, 0, 1], [0, 1, 0]])
    with pytest.raises(ValueError, match='global Boolean literal'):
        substitute(c, [[0, 1, 0], [0, 1, 1], [0, 1, 0]])
