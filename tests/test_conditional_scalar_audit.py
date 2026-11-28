import numpy as np
import pytest
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.audit_conditional_scalar_exchange import evaluate
from scripts.compile_conditional_scalar_exchange import scalar_energy


def test_exact_dual_auditor_rejects_corruption():
    M=np.asarray([[1],[-1]],dtype=np.int64);rhs=np.asarray([1,0]);good=np.asarray([],dtype=np.int64)
    proof=dict(weights=[[0,-1],[1,-1]],exact_right_hand_sum=-1)
    assert audit_trade(M,rhs,good,proof)
    with pytest.raises(ValueError):audit_trade(M,rhs,good,dict(proof,weights=[[0,-1],[1,-2]]))
    with pytest.raises(ValueError):audit_trade(M,rhs,good,dict(proof,exact_right_hand_sum=0))


def test_independent_monomial_and_scalar_evaluators_agree():
    from itertools import product
    q=(0,0,3,1,-2,-2,0);poly={4:3,3:1,5:-2,6:-2}
    for bits in product((0,1),repeat=3):
        word=sum(v<<j for j,v in enumerate(bits))
        assert evaluate(poly,word)==scalar_energy(q,bits)
