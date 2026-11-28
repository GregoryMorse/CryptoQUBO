from itertools import product
import numpy as np
import pytest

from compiler.cyclic_dyadic_enrichment import scaled_boolean_cyclic_extension
from compiler.enriched_dyadic_dictionary import enriched_dictionary
from scripts.probe_dyadic_coordinate_windows import compile_windows


def test_nonfree_cyclic_boolean_dictionary_matches_every_small_ring_coefficient_assignment():
    bits=np.asarray(list(product((0,1),repeat=2)),dtype=np.int64);h=bits[:,0]^bits[:,1];m=4
    family,meta,E,q=scaled_boolean_cyclic_extension(bits,h,m)
    old=np.column_stack((np.ones(4,dtype=np.int64),bits,h))
    coefficients=np.asarray(list(product(range(m),repeat=4)),dtype=np.int64)
    images={tuple(row)for row in(old@coefficients.T%m).T}
    expected={}
    for truth in product((0,1),repeat=4):
        if truth[0]or not any(truth):continue
        expected[truth]=next(scale for scale in(1,2)if tuple(scale*v for v in truth)in images)
    actual={tuple(map(int,truth)):scale for c,truth,scale,support in family}
    assert actual==expected
    assert meta['actual_extension_divisor']==2 and meta['actual_extension_cyclic_order']==2
    assert all(vector[-1]%2==0 for vector,truth,scale,support in family)


def test_unscaled_parity_extension_exposes_a_scaled_majority_coordinate():
    bits=(np.arange(8)[:,None]>>np.arange(3))&1;h=np.bitwise_xor.reduce(bits,axis=1)
    family,meta,E,q=scaled_boolean_cyclic_extension(bits,h,8)
    majority=(bits.sum(axis=1)>=2).astype(np.int8)
    assert next(scale for c,t,scale,support in family if np.array_equal(t,majority))==2
    assert next(scale for c,t,scale,support in family if np.array_equal(t,h))==1
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    data=enriched_dictionary(parent,dict(kind='parity3',axes=[0,1,2]),extra_columns=16)
    inventory,stats=compile_windows(parent,data,extra_columns=16,per_window=0)
    assert inventory and stats['nonBoolean_primitive_torsion_basis_used_only_for_discovery']
    assert all(row['chart']['auxiliary_bits']==0 for row in inventory)


def test_cyclic_enrichment_rejects_a_redundant_old_literal():
    bits=np.asarray(list(product((0,1),repeat=2)),dtype=np.int64)
    with pytest.raises(ValueError,match='already belongs'):scaled_boolean_cyclic_extension(bits,bits[:,0],4)
