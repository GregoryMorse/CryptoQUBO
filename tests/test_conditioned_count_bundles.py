from itertools import combinations,product
from random import Random

import pytest

from compiler.two_bit_tangent_lift import bundle_penalty
from compiler.zero_chart_dyadic_lift import energy
from scripts.probe_conditioned_count_bundles import windows


def test_packed_bundle_bits_match_all_checked_raw_count_windows():
    rand=Random(2734)
    for n in range(4,9):
        data=list(product((0,1),repeat=n))
        for rows in (data,[rand.choice(data) for _ in range(31)]):
            cols=[sum(x[k]<<j for j,x in enumerate(rows)) for k in range(n)]
            for mask in range(1<<n):
                count=[sum(b^(mask>>i&1) for i,b in enumerate(x)) for x in rows]
                expect=[]
                for k in range(max(0,max(count)-7),min(count)+1):
                    expect.append((k,tuple(sum(((c-k)>>i&1)<<j for j,c in enumerate(count)) for i in (1,2))))
                assert [(b.offset,b.bits) for b in windows(cols,(1<<len(rows))-1,tuple(range(n)),mask)]==expect


def test_bundle_penalty_has_unique_zero_for_both_digits_and_rejects_overflow():
    n=8;b=dict(axes=list(range(n)),mask=82,offset=0,weights=[2,4]);q=bundle_penalty(10,n,b)
    for word in range(1<<10):
        raw=(((word&255)^b['mask']).bit_count())
        good=raw<=7 and word>>8==raw//2
        v=energy(q,10,word)
        assert v==0 if good else v>=1


def test_weighted_overlap_bundle_matches_scalar_on_all_input_words():
    rows=list(product((0,1),repeat=5));ms=(2,1,2,1,1);mask=9;off=-1
    cols=[sum(x[k]<<j for j,x in enumerate(rows)) for k in range(5)]
    assert not windows(cols,(1<<32)-1,tuple(range(5)),mask,ms,off)
    b=windows(cols,(1<<32)-1,tuple(range(5)),mask,ms,0)[0]
    q=bundle_penalty(7,5,dict(axes=list(b.axes),mask=mask,offset=0,multiplicities=ms,weights=[2,4]))
    for i,r in enumerate(rows):
        raw=sum(m*(x^(mask>>j&1)) for j,(m,x) in enumerate(zip(ms,r)));f=raw//2
        assert f==sum((v>>i&1)<<j for j,v in enumerate(b.bits))
        src=sum(v<<j for j,v in enumerate(r))
        for out in range(4):
            assert (energy(q,7,src|(out<<5))==0)==(f==out)


@pytest.mark.parametrize('weights,reused',[((1,6),False),((4,0),False),((2,4),True)])
def test_typed_bundle_leaf_matches_native_cube_and_decoder(weights,reused):
    from compiler.bounded_next_carry_profile import certified_chart
    from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,add8,digit8,neg8,planes8
    from compiler.two_bit_tangent_lift import verify
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
    from scripts.materialize_three_bit_tangent_leaf import materialize
    from scripts.probe_three_bit_tangent_module import replay_decoder
    from scripts.probe_three_bit_weighted_rewrite import free_basis,times8
    m=32;p=compile_shared_inverse_leaf(m);C=dict(certified_chart(p),modulus=m)
    B,L,R=(C[k] for k in ('B','L','R'));F,labels,K=free_basis(C);hist=Mod8Basis()
    for q in F:hist.insert(q)
    for n in (2,3):
        for v in combinations(range(B.shape[1]),n):
            hist.insert(planes8(B[:,v].sum(axis=1)//2));labels.append(dict(kind='count',axes=v,mask=0,offset=0))
    if reused:
        raw=2*(1-B[:,0])+B[:,1]
        spec=dict(axes=(0,1),mask=1,offset=0,multiplicities=[2,1],reuse=[[0,1],None])
    else:
        raw=B.sum(axis=1);spec=dict(axes=(0,1,2,3),mask=0,offset=0)
    a,b=(times8(planes8(x),w) for x,w in zip((raw>>1&1,raw>>2),weights))
    rem=add8(planes8(-L*((L*R-1)//m)%8),neg8(add8(a,b)));r,w=hist.solve(rem)
    assert r==ZERO8
    choice=[dict(label,weight=z) for j,label in enumerate(labels) if (z:=digit8(w,j))]
    choice.append(dict(kind='count_pair',weights=list(weights),**spec))
    semi=replay_decoder(C,choice,K);q=materialize(p,choice,K);v=verify(q)
    assert semi['unit_pairs']==v['unit_pairs']==128
    assert v['all_zero_words']==verify_shared_leaf(q)['all_zero_words']
    if reused:
        assert q['variables']==p['variables']+sum(x['kind']=='count' for x in choice)+4
        q['affine_port_lift']['spec']['bundles'][0]['reuse']=[[0,0],None]
        with pytest.raises(ValueError):verify(q)


def test_unconditioned_pair_uses_full_kernel_and_cancels_nonzero_cosets():
    from time import monotonic
    from compiler.three_bit_tangent_module import add8
    from scripts.probe_unpin_conditioned_support import exact_pair
    old=[((j,j+4),0,0,1<<j) for j in range(3)]
    new=[((0,1,3),0,0,11),((2,3),0,0,12)];target=(7,4,4)
    def score(kernel,queries):
        def count(q,k):
            a,b,c=add8(q,k);return (a|b|c).bit_count()
        return [min((count(q,w),i) for i,w in enumerate(kernel)) for q in queries]
    q,r=exact_pair((),target,old,new,monotonic()+40,scorer=score)
    assert set(q)==set(new) and r['best']==2 and r['query_scope_finished']


def test_bundle_can_borrow_a_paid_state_without_adding_a_second_variable():
    from compiler.bounded_next_carry_profile import certified_chart
    from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,digit8,planes8
    from compiler.two_bit_tangent_lift import verify
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
    from scripts.materialize_three_bit_tangent_leaf import materialize
    from scripts.probe_three_bit_tangent_module import replay_decoder
    from scripts.probe_three_bit_weighted_rewrite import free_basis
    p=compile_shared_inverse_leaf(32);n=p['variables'];C=dict(certified_chart(p),modulus=32)
    B,L,R=(C[k] for k in ('B','L','R'));F,labels,K=free_basis(C);M=Mod8Basis()
    for v in F:M.insert(v)
    for w in (2,3):
        for ax in combinations(range(n),w):
            M.insert(planes8(B[:,ax].sum(axis=1)//2));labels.append(dict(kind='count',axes=ax,mask=0,offset=0))
    r,w=M.solve(planes8(-L*((L*R-1)//32)%8));assert r==ZERO8
    alpha=digit8(w,len(F));beta=next(x for x in range(1,8) if x!=alpha)
    retained=dict(kind='count',axes=(0,1),mask=0,offset=0,weight=(alpha-beta)%8)
    choice=[retained,*[dict(x,weight=z) for j,x in enumerate(labels) if j!=len(F) and (z:=digit8(w,j))],
            dict(kind='count_pair',axes=(0,1),mask=0,offset=0,multiplicities=(2,2),
                 reuse=(None,(n,0)),weights=[0,beta])]
    q=materialize(p,choice,K);proof=verify(q)
    assert replay_decoder(C,choice,K)['unit_pairs']==128
    assert q['variables']==n+sum(x['kind']=='count' for x in choice)+4
    assert proof['all_zero_words']==verify_shared_leaf(q)['all_zero_words']
