import numpy as np
import pytest
from compiler.two_output_count_slab import verify_slab_form,spectral_directions,fit_slab


def test_spectral_band_finds_known_seven_input_two_bit_count_without_output_tables():
    B=np.asarray([[w>>i&1 for i in range(7)]for w in range(128)],dtype=np.int64)
    S=B.sum(axis=1);target=((S//2)&1)^((S//4)&1)
    directions=spectral_directions(B,target);assert directions
    result=fit_slab(B,target,directions[0],seconds=1)
    assert result['form']is not None and verify_slab_form(B,target,tuple(result['form']))


def test_bad_slab_form_and_numerical_direction_are_not_accepted():
    B=np.asarray([[0],[1]],dtype=np.int64);z=np.asarray([0,0],dtype=np.int64)
    assert not verify_slab_form(B,z,(0,1))
    with pytest.raises(ValueError):fit_slab(B,z,[float('nan')])
