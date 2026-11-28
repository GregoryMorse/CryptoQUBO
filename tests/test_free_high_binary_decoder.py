import pytest
from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf
from sat_qubo.shared_inverse_leaf import (
    canonicalize_free_high_binary_decoder, binary_unit_decoder_ports, verify_shared_leaf,
)


def test_high_subgroup_inverse_transport_is_bidirectional_not_only_a_witness_identity():
    for m in (64,128,256):
        H=m//8
        for x in range(m):
            for y in range(m):
                for d in (-3,-1,0,1,3):
                    assert (x*y%m==1)==((x-H*d)*(y+H*d)%m==1)


@pytest.mark.parametrize('exponent',[7,8,9,10,11])
def test_direct_binary_decoder_transport_preserves_entire_cube_and_all_units(exponent):
    source=compile_leaf(class_problem(exponent,folded_high=True),gauge=0)
    leaf=canonicalize_free_high_binary_decoder(source)
    assert leaf['coefficients']==source['coefficients']
    assert leaf['variables']==source['variables']
    assert leaf['free_high_binary_decoder_transport']['extra_variables']==0
    assert len(binary_unit_decoder_ports(leaf))==exponent-1
    audit=verify_shared_leaf(leaf)
    assert audit['unit_pairs']==1<<(exponent-1)
    assert audit['complete_cube_assignments']==1<<leaf['variables']


def test_transport_rejects_energy_constrained_high_ports():
    source=compile_leaf(class_problem(9,folded_high=True))
    # Add a high-port linear coefficient, not an unrelated pair.
    q=list(source['coefficients']);q[source['variables']-1]=1
    with pytest.raises(ValueError,match='energy-free'):
        canonicalize_free_high_binary_decoder(dict(source,coefficients=tuple(q)))
