import itertools
import numpy as np
import pytest
from compiler.affine_count_circuit import CountBuilder,expression,value
from compiler.majority_polarity_ports import oriented_output,orbit_wires
from compiler.certified_cell_program import from_count_leaf
from compiler.affine_port_dyadic_lift import construct
from compiler.affine_port_lift_certificate import attach
from compiler.certified_cell_gauge import gauged_lift


@pytest.mark.parametrize('k',[2,3])
def test_entire_AND_and_majority_polarity_orbits_are_integer_affine_and_exact(k):
    inputs=[expression(0,[(i,1)])for i in range(k)]
    for bits in itertools.product((0,1),repeat=k):
        output=int(sum(bits)>=2);word=sum(v<<i for i,v in enumerate((*bits,output)))
        for phase in range(1<<k):
            form=oriented_output(inputs,expression(0,[(k,1)]),phase)
            expected=int(sum(v^(phase>>i&1)for i,v in enumerate(bits))>=2)
            assert value(form,word)==expected


def test_orbit_exposure_adds_no_physical_bit_and_replays_source_bound_definitions():
    b=CountBuilder(3);ports=[expression(0,[(i,1)])for i in range(3)];b.majority(ports)
    source=dict(modulus=8,target=1,variables=4,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[1]*4,right_weights=[1]*4,coefficients=b.coefficients(),affine_count_dag=b.proof_program())
    zeros=[w|(int(w.bit_count()>=2)<<3)for w in range(8)]
    available,added,report=orbit_wires(source,zeros)
    assert report['new_physical_variables']==0 and len(added)==3
    for p in added:
        assert all(value(p['form'],w)in(0,1)for w in zeros)
    # Tampering with a claimed zero does not become a new technology wire.
    with pytest.raises(ValueError):orbit_wires(source,[zeros[0]^8,*zeros[1:]])


def test_nested_untagged_lift_and_coordinate_complements_preserve_gate_polarities():
    # Positive count-program fixture only: this tests source-bound wire
    # extraction, not a claim that these toy decoders represent inverses.
    b=CountBuilder(3);inputs=[expression(0,[(i,1)])for i in range(3)];b.majority(inputs)
    parent=dict(modulus=8,target=1,variables=4,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[1]*4,right_weights=[1]*4,coefficients=b.coefficients(),affine_count_dag=b.proof_program())
    cell=dict(inputs=[inputs[0],inputs[1],expression(0,[(3,1)])],phase=2)
    raw=attach(parent,construct(parent,[cell],[0]*5));gauge=(1<<1)|(1<<4)
    transformed=gauged_lift(raw,gauge);zeros=[]
    for w in range(8):
        parent_word=w|(int(w.bit_count()>=2)<<3)
        z=int(sum(value(p,parent_word)^(cell['phase']>>i&1)for i,p in enumerate(cell['inputs']))>=2)
        zeros.extend((parent_word|(z<<4)|(v<<5))^gauge for v in(0,1))
    _,added,report=orbit_wires(transformed,zeros)
    assert report['definitions_checked']==2 and report['new_physical_variables']==0
    assert all(value(p['form'],w)in(0,1)for p in added for w in zeros)
