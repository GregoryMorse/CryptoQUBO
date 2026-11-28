import itertools

import numpy as np
import pytest

from scripts.search_ternary729_joint_lift_cell import (
    prefix_table,prefix_coefficients,conditional_geometry,decoder_table,symmetry_maps,
    LiftZeroMaster,verify_and_extend,cube_moment_atlas,
)
from sat_qubo.ternary_radix_qubo import direct_ternary243_merged_affine_unit_product_qubo


def test_actual_lift_target_covers_every729_unit_and_any_parent_alias():
    inputs,target,features,groups=prefix_table()
    assert inputs.shape==(256,14) and features.shape==(256,15) and len(groups)==162
    assert all(group for group in groups) and set(map(int,target))=={0,1,2}
    parent,_enc=direct_ternary243_merged_affine_unit_product_qubo();covered=set()
    for row,correction in zip(inputs,target):
        x0=parent.left_offset+sum(w*int(b) for w,b in zip(parent.left_basis,row[:9]))
        y0=parent.right_offset+sum(w*int(b) for w,b in zip(parent.right_basis,row))
        for z in (-1,0,1):
            x=(x0+243*z)%729;y=(y0-243*z+243*int(correction))%729
            assert x*y%729==1;covered.add((x,y))
    assert len(covered)==486


@pytest.mark.parametrize('outputs',[1,2,3])
def test_conditional_geometry_exact_sizes_and_no_false_feasibility(outputs):
    bits,matrix,valid,groups=decoder_table((0,)*15,outputs)
    n=14+outputs
    assert bits.shape==(256*(1<<outputs),n)
    assert matrix.shape==(len(bits),n*(n+1)//2+1) and len(groups)==162
    assert verify_and_extend((0,)*matrix.shape[1],(0,)*15,outputs) is None
    prefix=matrix@np.asarray(prefix_coefficients(outputs))
    assert np.all(prefix==0)
    if outputs>=2:
        assert all(groups)


@pytest.mark.parametrize('outputs,count',[(1,12),(2,48)])
def test_true_boolean_prefix_symmetries_are_bijections(outputs,count):
    mappings=symmetry_maps(outputs);rows=len(conditional_geometry(outputs)[0])
    assert len(mappings)==count and len(set(mappings))==count
    assert all(sorted(mapping)==list(range(rows)) for mapping in mappings)


def test_native_bitvector_master_reproduces_the_canonical_two_trit_output_seed():
    pytest.importorskip('z3')
    master=LiftZeroMaster(2,seed_only=True)
    status,labels,selected=master.check(3)
    assert status=='sat' and labels==(0,)*15 and len(selected)>=162
    assert master.maximum_addition<=32<64


def test_cube_atlas_is_exact_nonnegative_zero_closure_not_a_sidon_requirement():
    from scripts.search_ternary_merged_weighted_cell import verify_moment_identity
    atlas=cube_moment_atlas(2);_bits,matrix,_groups=conditional_geometry(2)
    assert len(atlas)>1000
    assert all(len(p['zero_weights'])==4 and len(p['inequality_weights'])==4 for p in atlas)
    assert all(verify_moment_identity(p,matrix) for p in atlas)
    assert any(any(mask&(mask-1) for mask in p['axes']) for p in atlas)  # Non-singleton whole-parent block.
