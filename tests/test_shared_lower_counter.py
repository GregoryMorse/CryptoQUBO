from itertools import combinations, product

import numpy as np

from scripts.probe_shared_lower_counter import (
    Mod128Basis, all_mask_fingerprints, axes_of, count_hi_lo, fingerprints, pack,
    packed_linear_projection, pairs_geometry, projected_mask_keys, projection_tables,
    shared_polarities, wide_counter_quadratic,
)


def test_support_sketch_preserves_exact_collisions_and_enumerates_each_support_once():
    cube = np.array(list(product((0,1),repeat=4)),dtype=np.int64)
    a,b,c,d = cube.T
    chart = np.c_[a,b,c,d,a^b,b^d,a&c,d^c]
    cols = tuple(map(pack,chart.T))
    full = (1<<len(chart))-1
    _,q,hashes = pairs_geometry(cols,full)
    rows = fingerprints(hashes,(5,6))
    recovered = [axes_of(int(m)) for m in rows['m']]
    expected = [*combinations(range(len(cols)),5),*combinations(range(len(cols)),6)]
    assert sorted(recovered)==sorted(expected)
    by_quotient = {}
    for axes,hvalue in zip(recovered,rows['h']):
        v = 0
        for i,j in combinations(axes,2):
            v ^= q[i][j]
        assert by_quotient.setdefault(v,hvalue)==hvalue


def test_shared_polarity_kernel_matches_brute_count_replay():
    cube = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    a,b,c = cube.T
    chart = np.c_[a,b,c,a,b^c,a&b,c,b^c,np.zeros_like(a)]
    cols = tuple(map(pack,chart.T))
    full = (1<<len(chart))-1
    q,_,_ = pairs_geometry(cols,full)
    a,b = (0,1,2,4,7),(0,1,2,4,7,8)
    la,lb = [],[]
    for axes,observed in ((a,la),(b,lb)):
        for t in range(1<<len(axes)):
            s = (chart[:,axes]^[(t>>i)&1 for i in range(len(axes))]).sum(axis=1)
            lo,hi = count_hi_lo(axes,t,cols,full)
            assert (lo,hi)==(pack(s>>1&1),pack(s>>2))
            observed.append(lo)
    expected = {(i,j,u!=v) for i,u in enumerate(la) for j,v in enumerate(lb) if u in (v,v^full)}
    assert expected
    assert set(shared_polarities(a,b,cols,q,full))==expected


def test_balanced_subset_sketch_agrees_with_direct_xor_for_every_mask():
    rng = np.random.default_rng(11)
    matrix = rng.bit_generator.random_raw((7,7))
    matrix = np.triu(matrix,1)
    matrix ^= matrix.T.copy()
    all_hashes = np.empty(128,dtype='uint64')
    all_mask_fingerprints(matrix,all_hashes)
    for mask,actual in enumerate(all_hashes):
        goal = 0
        for i,j in combinations(axes_of(mask),2):
            goal ^= int(matrix[i,j])
        assert actual==goal


def test_packed_projection_equals_bitplane_reduction_with_carries():
    basis = Mod128Basis()
    basis.insert((0b10101110110000101,0,0,0,0,0,0))
    basis.insert((0b11010100,0b101,0,0,0,0,0))
    project,decode = packed_linear_projection(basis,17)
    compact,neg = packed_linear_projection(basis,17,compact=True)
    direct = basis.quotient()
    for w in (0,0b11111,0b11111000111110001,0b10000010000001101,(1<<17)-1):
        assert decode(project(w))==direct((w,0,0,0,0,0,0))
        assert decode(neg(compact(w)))==basis._neg(direct((w,0,0,0,0,0,0)))


def test_vector_lookup_matches_scalar_projection_up_to_sign():
    basis = Mod128Basis()
    basis.insert((0b1010111011000101,0,0,0,0,0,0))
    basis.insert((0b11010100,0b101,0,0,0,0,0))
    cols = (0x8ef5,0x1f82,0x6fe3,0xee34,0x2246)
    project,neg = packed_linear_projection(basis,16,compact=True)
    *_,step,_ = projection_tables(basis,16)
    span = (63//step)*step
    masks = np.arange(1<<len(cols),dtype='uint32')
    fast = projected_mask_keys(cols,basis,16,masks)
    for mask,pair in zip(masks,fast):
        word = 0
        for j in axes_of(int(mask)):
            word ^= cols[j]
        ref = project(word)
        expected = min(ref,neg(ref))
        assert int(pair[0])+(int(pair[1])<<span)==expected


def test_eight_input_counter_qubo_all_signs_all_boolean_words():
    cube = np.array(list(product((0,1),repeat=11)),dtype=np.int64)
    observed = cube[:,8:]@np.array([2,4,8])
    for mask in range(256):
        offset,diag,edges = wide_counter_quadratic(mask)
        assert max(map(abs,(*diag,*(q for _,_,q in edges))))<=36
        value = (cube[:,:8]^[(mask>>i)&1 for i in range(8)]).sum(axis=1)
        E = offset + cube@diag
        for i,j,q in edges:
            E += q*cube[:,i]*cube[:,j]
        assert np.all(E>=0)
        assert np.array_equal(E==0,observed==value-(value&1))
