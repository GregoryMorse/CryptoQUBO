import itertools

import numpy as np
import pytest

from scripts.search_ternary729_released_precision_cell import (
    inverse_correction,prefix_table,conditional_geometry,decoder_table,
    BASE_LABELS,ReleasedPrecisionMaster,verify_and_extend,lower_decoder_census,
)


def test_uniform_truncated_inverse_polynomial_at729_is_exact():
    covered=set()
    for a,t,u,v,w,z in itertools.product((0,1),(-1,0,1),(-1,0,1),(-1,0,1),(-1,0,1),(-1,0,1)):
        s=1-2*a;x=s+3*t+9*u+27*v+81*w+243*z
        y=s-30*t-9*u-27*v-81*w-243*z+90*s*t*t+27*inverse_correction(a,t,u,v,w)
        assert x*y%729==1
        covered.add((x%729,y%729))
    assert len(covered)==486


def test_released_precision_has_larger_prefix_at_unchanged_total_budget():
    inputs,target,features,groups=prefix_table()
    assert inputs.shape==(352,12) and features.shape==(352,13) and len(groups)==162
    assert not np.any((features@np.asarray(BASE_LABELS)-target)%3)
    bits,matrix,valid,semantic=decoder_table(BASE_LABELS)
    assert bits.shape==(5632,16) and matrix.shape==(5632,137)
    assert all(semantic)
    assert verify_and_extend((0,)*137,BASE_LABELS) is None


def test_ANY_low_decoder_is_uniquely_forced_not_an_unjustified_ALL_alias_restriction():
    result=lower_decoder_census()
    assert result['original_GF3_label_space']==1594323
    assert result['forced_singleton_groups']==64 and result['singleton_kernel_dimension']==2
    assert len(result['candidate_lower_classes'])==9
    assert result['feasible_lower_decoders']==[(np.asarray(BASE_LABELS)%3).tolist()]
    assert result['all_lower_labels_exhausted']


@pytest.mark.parametrize('release_middle',[False,True])
def test_native_released_precision_master_overflow_and_semantic_controls(release_middle):
    pytest.importorskip('z3')
    master=ReleasedPrecisionMaster(seed_only=True,release_middle=release_middle)
    status,labels,selected=master.check(5)
    assert status=='sat' and labels==BASE_LABELS
    assert master.maximum_addition<512
    assert len(selected)>=162
