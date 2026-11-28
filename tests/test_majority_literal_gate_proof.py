from itertools import product
import pytest
from scripts.compile_conditional_promoted_carry import direct_literal_gate_polynomial,verify_direct_gate_sum
from sat_qubo.modular_qubo import qubo_energy


def test_all_eight_majority_literal_gauges_have_exact_nonnegative_graph_proofs():
    for phase in range(8):
        p=tuple(phase>>i&1 for i in range(3))
        q=direct_literal_gate_polynomial('majority',(0,1,2),p,3,4)
        proof=verify_direct_gate_sum(q,3,1,[dict(kind='majority',inputs=(0,1,2),phases=p)])
        assert proof['global_nonnegativity_proved']
        for bits in product((0,1),repeat=4):
            y=int(sum(bits[i]^p[i] for i in range(3))>=2);E=qubo_energy(q,bits)
            assert E>=0 and ((E==0)==(bits[3]==y))
    with pytest.raises(ValueError):direct_literal_gate_polynomial('majority',(0,1,2),(2,0,0),3,4)
