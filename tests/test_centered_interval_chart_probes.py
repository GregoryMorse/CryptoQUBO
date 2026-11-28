import numpy as np
import pytest
from scripts.generate_centered_interval_chart_probes import centered_interval_decoder
from scripts.polish_streaming_fixed_leaf import side_residues


@pytest.mark.parametrize('p',[59,71,83,97])
@pytest.mark.parametrize('base,exponent',[(3,3),(5,2),(7,2)])
def test_parent_interval_gauge_preserves_every_residue_and_negation(p,base,exponent):
    decoder=centered_interval_decoder(p,base,exponent)
    original=decoder['origin_family']['original_weights']
    offset=decoder['origin_family']['affine_negation_offset']
    zero=decoder['origin_family']['zero_word']
    signed=[(-w if zero >> i & 1 else w) % p for i,w in enumerate(original)]
    values=side_residues(signed,p)
    assert np.array_equal(values,(side_residues(original,p)[np.arange(1 << len(original)) ^ zero]+offset) % p)
    basis=decoder['left_basis']; out=side_residues(basis,p)
    assert set(map(int,out))==set(range(p)) and sum(basis) % p==0
    assert np.array_equal(out[::-1],(-out) % p)
    assert len(basis)<=8 and not decoder['quadratic_feasibility_proved']
