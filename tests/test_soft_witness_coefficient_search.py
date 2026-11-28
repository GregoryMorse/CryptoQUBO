import numpy as np
import pytest
from compiler.soft_witness_coefficient_search import missing_objective_rows


def test_new_objective_witness_is_inserted_before_optimizing_the_lazy_model():
    F=np.asarray([[0,1],[1,1]],dtype=np.int8);active={0};selected=[1]
    # q=(-M,0),T=M obeys the old row at0, yet T+2*E(1)=-M.
    q=np.asarray([-10,0]);assert (F[list(active)]@q>=0).all()
    assert 10+2*int(F[1]@q)<0
    fresh=missing_objective_rows(selected,active);assert fresh==[1]
    active.update(fresh)
    assert not(F[sorted(active)]@q>=0).all()
    assert set(selected)<=active


def test_objective_rows_are_deduplicated_and_never_numerical_indices():
    assert missing_objective_rows([7,2,7,1],{1,2})==[7]
    with pytest.raises(ValueError):missing_objective_rows([1.0],set())
