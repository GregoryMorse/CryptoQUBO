from copy import deepcopy
from itertools import product,permutations
import pytest
from scripts.compile_conditional_promoted_carry import direct_literal_gate_polynomial,verify_direct_gate_sum
from sat_qubo.modular_qubo import qubo_energy


@pytest.mark.parametrize('kind,ports,width',(('and',(0,1),3),('majority',(0,1,2),4)))
def test_gate_polynomial_is_invariant_under_unsorted_symmetric_input_ports(kind,ports,width):
    expected=direct_literal_gate_polynomial(kind,ports,(0,)*len(ports),width-1,width)
    for permuted in permutations(ports):
        assert direct_literal_gate_polynomial(kind,permuted,(0,)*len(ports),width-1,width)==expected


@pytest.mark.parametrize('output_phase',(0,1))
def test_nested_majority_then_AND_has_exact_nonnegative_DAG_proof_and_rejects_cycle(output_phase):
    gates=[dict(kind='majority',inputs=(0,1,2)),dict(kind='and',inputs=(0,3),output_phase=output_phase)]
    q1=direct_literal_gate_polynomial('majority',(0,1,2),(0,0,0),3,5)
    q2=direct_literal_gate_polynomial('and',(0,3),(0,0),4,5,output_phase=output_phase)
    q=tuple(a+b for a,b in zip(q1,q2));proof=verify_direct_gate_sum(q,3,2,gates)
    assert proof['global_nonnegativity_proved']
    for bits in product((0,1),repeat=5):
        assert qubo_energy(q,bits)>=0
        expected=(bits[3]==int(sum(bits[:3])>=2) and bits[4]==(bits[0]*bits[3]^output_phase))
        assert (qubo_energy(q,bits)==0)==expected
    bad=deepcopy(gates);bad[0]['inputs']=(0,1,4)
    with pytest.raises(ValueError,match='acyclic'):verify_direct_gate_sum(q,3,2,bad)
