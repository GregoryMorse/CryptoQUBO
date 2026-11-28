from itertools import product
import pytest
from compiler.integer_gate_roots import integer_gate_roots,compose_gate_roots


@pytest.mark.parametrize('kind,n,expected',(('and',2,7),('majority',3,8)))
def test_complete_tiny_graph_roots_are_integer_Boolean_and_include_hidden_remainders(kind,n,expected):
    roots=integer_gate_roots(kind)
    assert len(roots)==expected
    for coefficients in roots:
        for bits in product((0,1),repeat=n):
            z=int(all(bits))if kind=='and'else int(sum(bits)>=2)
            value=coefficients[0]+sum(a*b for a,b in zip(coefficients[1:],(*bits,z)))
            assert value in(0,1)
    canonical=lambda f:min(f,(1-f[0],*(-v for v in f[1:])))
    if kind=='majority':
        for omitted in range(3):
            assert canonical((0,*(int(i!=omitted)for i in range(3)),-1))in roots
        assert canonical((0,1,1,1,-2))in roots
    else:assert canonical((0,1,1,-2))in roots


def test_root_library_composes_affine_inputs_with_actual_existing_output_without_new_states():
    forms=((1,(-1,0,0)),(0,(0,1,0)),(0,(0,0,1)))
    lifted=compose_gate_roots('majority',forms,3,4)
    assert len(lifted)==8
    for bits in product((0,1),repeat=3):
        inputs=(1-bits[0],bits[1],bits[2]);z=int(sum(inputs)>=2)
        assert all(c+sum(a*b for a,b in zip(row,(*bits,z)))in(0,1)for c,row in lifted)
