import numpy as np
import pytest
from scripts.export_current_affine_root_problem import root_problem
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.search_mixed_counter_scalar_exchange import verify_scalar_bank,verify_mixed_phase,quadratic_remainder_basis,full_quadratic_remainder


def test_full_scalar_bank_replay_rejects_a_changed_function():
    A,minor,N,C=root_problem(list(range(8)),3)
    forms=np.asarray([[0,1,0,0],[0,0,1,0],[0,0,0,1]],dtype=np.int64)
    roots=A@forms.T;truth=np.column_stack((roots[:,0]&roots[:,1],(roots.sum(axis=1)>=2).astype(np.int64)))
    reducer=PackedAffineReducer(A);packed=reducer.reduce(truth)
    indices=np.asarray([[0,1,-1],[0,1,2]]);kinds=np.asarray([0,1])
    assert verify_scalar_bank(A,reducer,packed,forms,indices,kinds)['functions']==2
    bad=packed.copy();bad[0,0]^=np.uint64(128)
    with pytest.raises(ValueError):verify_scalar_bank(A,reducer,bad,forms,indices,kinds)


def test_mixed_counter_and_scalar_have_a_verified_three_state_code():
    A,minor,N,C=root_problem(list(range(128)),7);minor=np.asarray(minor)
    counter=np.asarray([0,1,1,1,1,1,1,1]);scalar=np.asarray([0,1,1,0,0,0,0,0])
    S=A@counter;T=A@scalar;h=((S//2)&1)^((S//4)&1)^(T//2)
    old=np.column_stack((h,h,h,np.zeros(len(A),dtype=np.int64)))
    assert not np.any(verify_mixed_phase(A,N,minor,old,counter,scalar,15))
    with pytest.raises(ValueError):verify_mixed_phase(A,N,minor,old,counter,np.zeros(8,dtype=np.int64),15)


def test_complete_quadratic_filter_accepts_every_pair_and_rejects_a_cubic():
    A,minor,N,C=root_problem(list(range(8)),3);reducer=PackedAffineReducer(A);basis=quadratic_remainder_basis(A)
    values=np.column_stack((A[:,1]&A[:,2],(A[:,1]+A[:,2]+A[:,3]>=2).astype(np.int64),A[:,1]&A[:,2]&A[:,3]))
    q=[int.from_bytes(row.tobytes(),'little')for row in reducer.reduce(values)]
    assert not full_quadratic_remainder(q[0],basis)and not full_quadratic_remainder(q[1],basis)
    assert full_quadratic_remainder(q[2],basis)


def test_complete_scalar_hash_index_contains_all_small_AND_and_majority_cells():
    from itertools import combinations
    from scripts.search_full_root_counter_scalar_exchange import scalar_hash_index,hash_rows,exact_scalar_hit
    rng=np.random.default_rng(1018);pair=np.zeros((5,5,4),dtype=np.uint64)
    for i,j in combinations(range(5),2):pair[i,j]=pair[j,i]=rng.integers(0,2**40,size=4,dtype=np.uint64)
    ands,maj,meta=scalar_hash_index(pair)
    assert meta['AND_pairs']==10 and meta['majority_triples']==10
    for ids in combinations(range(5),3):
        a,b,c=ids;target=pair[a,b]^pair[a,c]^pair[b,c];value=hash_rows(target)
        left,right=np.searchsorted(maj[0],value,side='left'),np.searchsorted(maj[0],value,side='right')
        assert exact_scalar_hit(pair,target,maj[1][maj[2][left:right]],'majority')==ids
    for a,b in combinations(range(5),2):
        value=hash_rows(pair[a,b]);left,right=np.searchsorted(ands[0],value,side='left'),np.searchsorted(ands[0],value,side='right')
        assert exact_scalar_hit(pair,pair[a,b],ands[1][left:right],'and')==(a,b)


def test_scalar_classification_is_exact_and_does_not_misclassify_a_sum():
    from scripts.search_full_root_counter_scalar_exchange import scalar_hash_index,scalar_matches
    pair=np.zeros((3,3,4),dtype=np.uint64)
    pair[0,1,0]=pair[1,0,0]=1;pair[0,2,0]=pair[2,0,0]=2;pair[1,2,0]=pair[2,1,0]=4
    ands,maj,_=scalar_hash_index(pair);targets=np.zeros((4,4),dtype=np.uint64);targets[:,0]=[0,1,3,7]
    found=scalar_matches(pair,targets,ands,maj)
    assert found=={1:('and',(0,1)),3:('majority',(0,1,2))}


def test_three_cell_join_finds_a_collective_four_to_three_code():
    import time
    from scripts.search_weighted_carry_cell_code import three_cell_exchange
    q=np.zeros((7,4),dtype=np.uint64);q[:,0]=[1,2,4,8,16,32,63];costs=np.ones(7,dtype=np.uint8)
    targets=np.zeros((1,4),dtype=np.uint64);targets[0,0]=15
    program,trace=three_cell_exchange(q,costs,[0,1,2,3],targets,np.asarray([15],dtype=np.uint16),deadline=time.monotonic()+2)
    assert program==[4,5,6]and np.array_equal(np.bitwise_xor.reduce(q[program],axis=0),targets[0])


def test_nonnegative_capacity_certificate_is_exact_and_rejects_overspending():
    from scripts.probe_weighted_carry_capacity import check_capacity
    q=np.zeros((3,4),dtype=np.uint64);q[:,0]=[1,2,3]
    costs=np.asarray([1,1,2]);target=np.asarray([3,0,0,0],dtype=np.uint64)
    assert check_capacity(q,costs,target,[0,1],[1,1],1)['lower_bound_numerator']==2
    with pytest.raises(ValueError):check_capacity(q,np.asarray([1,1,1]),target,[0,1],[1,1],1)


def test_capacity_signature_pricing_matches_direct_exact_weights():
    from scripts.price_full_root_capacity_columns import capacity_signatures,capacity_tables,signature_scores
    rng=np.random.default_rng(1022);q=rng.integers(0,2**60,size=(100,4),dtype=np.uint64)
    rows=[0,3,7,15,28,49,63,64,68,90,103,140,191,219];weights=[j+1 for j in range(len(rows))]
    scores=signature_scores(capacity_signatures(q,rows),capacity_tables(weights))
    for row,score in zip(q,scores):assert int(score)==sum(w*((int(row[b//64])>>(b%64))&1)for b,w in zip(rows,weights))


def test_conservative_dual_rounding_is_still_an_exact_certificate():
    from scripts.probe_weighted_carry_capacity import conservative_capacity,check_capacity
    q=np.zeros((3,4),dtype=np.uint64);q[:,0]=[1,2,3];costs=np.asarray([1,1,2]);target=np.asarray([3,0,0,0],dtype=np.uint64)
    recovered=conservative_capacity(q,costs,target,[0,1],[1.000000003,1.000000002])
    assert recovered is not None
    bound,weights,D,audit=recovered
    assert bound<=2 and bound>1.99 and check_capacity(q,costs,target,[0,1],weights,D)==audit


def test_capacity_signatures_support_more_than64rows():
    from scripts.price_full_root_capacity_columns import capacity_signatures,capacity_tables,signature_scores
    q=np.zeros((2,4),dtype=np.uint64);q[0]=np.uint64(2**64-1);rows=list(range(111));weights=list(range(1,112))
    assert list(signature_scores(capacity_signatures(q,rows),capacity_tables(weights)))==[sum(weights),0]
