import numpy as np
import pytest
from compiler.square_decoder_equations import square_equations
from scripts.audit_square_decoder_boundaries import scalar_quadrics


def test_independent_literal_convolution_matches_vectorized_square_elimination():
    words=[0,6,7,13];bits=np.asarray([[w>>i&1 for i in range(4)]for w in words],dtype=np.int64)
    G=np.column_stack([np.ones(4,dtype=np.int64),bits[:,(0,1)]])
    B=np.column_stack([np.ones(4,dtype=np.int64),bits[:,2]])
    E,H=square_equations(G,bits[:,3],B,3)
    assert scalar_quadrics(words,3,3,[0,1],[2],H.tolist())==E.tolist()


def test_independent_annihilator_corruption_is_rejected():
    with pytest.raises(ValueError):scalar_quadrics([0,1],3,1,[0],[1],[[1,0]])
