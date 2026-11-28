from itertools import product
import pytest
from compiler.affine_root_qubo import adjacent_root_penalty,affine_count_gate_penalty
from scripts.probe_affine_root_product_carry import affine_and_penalty
from scripts.probe_affine_root_majority_carry import affine_majority_penalty
from sat_qubo.modular_qubo import qubo_energy


@pytest.mark.parametrize('forms',[
    ((-1,(2,-1,1)),(0,(1,1,-1))),
    ((-1,(2,-1,1)),(0,(1,1,-1)),(1,(-1,0,0))),
    ((0,(1,0,0)),(0,(0,1,0))),
    ((0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))),
])
def test_global_nonnegativity_and_exact_care_graph_without_parent_multiplier(forms):
    width=4;output=3
    q=affine_count_gate_penalty(forms,output,width)
    old=affine_and_penalty(*forms,output,width) if len(forms)==2 else affine_majority_penalty(forms,output,width)
    repairs=[adjacent_root_penalty(c,(*row,0)) for c,row in forms]
    assert q==tuple(sum(v) for v in zip(old,*repairs))
    for bits in product((0,1),repeat=width):
        values=[c+sum(a*b for a,b in zip(row,bits)) for c,row in forms]
        t=sum(values)-2*bits[output]
        assert qubo_energy(q,bits)==t*(t-1)//2>=0
        if all(v in (0,1) for v in values):
            expected=int(all(values)) if len(values)==2 else int(sum(values)>=2)
            assert (qubo_energy(q,bits)==0)==(bits[output]==expected)


def test_fresh_output_cannot_be_hidden_inside_an_input_form():
    with pytest.raises(ValueError):affine_count_gate_penalty(((0,(1,0,1)),(0,(0,1,0))),2,3)
    with pytest.raises(ValueError):affine_count_gate_penalty(((0,(1,0)),),2,3)
