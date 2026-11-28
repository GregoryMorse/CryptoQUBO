from itertools import combinations, product
import shutil
import time

import numpy as np
import pytest

from compiler.bounded_next_carry_profile import certified_chart
from compiler.dyadic_tangent_lift import (
    attach,cell_column,combine,construct,fringe_branches,kernel_mod_power_two,recognize,recognize_hub_five,recognize_hub_six,
    recover,stage,three_xor,verify,
)
from compiler.current_care_technology import pack
from compiler.care_tangent_counts import certified_literal_ranges, recognize as recognize_care_counts
from compiler.mixed_tangent_hub import recognize as recognize_mixed_hub, recognize_native
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,verify_shared_leaf


@pytest.mark.parametrize('m,a',[
    (4,[[2,0,2],[0,2,2]]),
    (4,[[2,2,0],[1,3,0],[0,0,0],[2,0,2]]),
    (8,[[4,0,4],[0,2,6],[4,4,0]]),
])
def test_nonunit_congruence_kernel_equals_brute_force(m,a):
    A=np.asarray(a,dtype=np.int64)
    K,_=kernel_mod_power_two(A,m)
    actual=set()
    expected=set()
    for word in product(range(2*m),repeat=3):
        v=np.asarray(word,dtype=np.int64)
        actual.add(tuple(K@v%(2*m)))
        if not np.any(A@v%m):expected.add(word)
    assert actual==expected


@pytest.mark.parametrize('m,D',[(16,8),(32,8),(64,16),(128,16)])
def test_parent_tangent_recipe_and_standalone_integer_verifier(m,D):
    parent=compile_shared_inverse_leaf(m)
    c=certified_chart(parent)
    g=stage(dict(c,modulus=m),D)
    cells,_=recognize(g)
    assert cells is not None
    recipe=recover(g,cells)
    leaf=attach(parent,construct(parent,recipe),recipe)
    proof=verify(leaf)
    assert proof['all_zero_words']==verify_shared_leaf(leaf)['all_zero_words']
    assert proof['unit_pairs']==m
    leaf['left_offset']^=1
    with pytest.raises(ValueError,match='affine ports changed'):verify(leaf)


def test_combined_scales_replay_and_streaming_three():
    codes=[2,5,21,30,41,51,61]
    for target in range(64):
        want=any(codes[i]^codes[j]^codes[k]==target for i,j,k in combinations(range(len(codes)),3))
        row,visits,done=three_xor(codes,target,deadline=time.monotonic()+1,max_trials=100)
        assert (row is not None)==want
        if row is None:assert done and visits==21
    parent=compile_shared_inverse_leaf(128)
    c=dict(certified_chart(parent),modulus=128)
    g=combine([stage(c,d) for d in (16,32,64)])
    cells,_=recognize(g,three_trials=200000)
    assert cells is not None
    spec=recover(g,cells)
    # Two explicit nonzero shifts, each adding a constant 1 to the
    # next carry (all inverse x,y here agree mod 8). Together they cancel.
    d=parent['variables']
    spec['translations'] += [
        dict(D=32,left_shift=[1]+[0]*d,right_shift=[3]+[0]*d),
        dict(D=64,left_shift=[1]+[0]*d,right_shift=[1]+[0]*d),
    ]
    leaf=attach(parent,construct(parent,spec),spec)
    assert verify(leaf)['all_zero_words']==verify_shared_leaf(leaf)['all_zero_words']


def test_square_root_scale_replays_self_products_and_sums():
    m,D=16,4
    parent=compile_shared_inverse_leaf(m)
    ctx=dict(certified_chart(parent),modulus=m)
    half=stage(ctx,D)
    bigger=stage(ctx,2*D)
    d=half['A'].shape[1]
    L,R=ctx['L'],ctx['R']
    # Exhaust both sets of generators and all within/between-stage pairwise
    # sums, including odd shifts where omitting the self-product is wrong.
    runs=[]
    for graph in (half,bigger):
        A,K=graph['A'],graph['K']
        for i in range(len(K)):
            runs.append((graph['D']*(A@K[:d,i]),graph['D']*(A@K[d:,i]),graph['columns'][d+i]))
    assert any(np.any(f//D&1) for f,_,_ in runs[:len(half['K'])])
    for (f,g,h),(u,v,w) in combinations([*runs,(0,0,0)],2):
        delta=(L+f+u)*(R+g+v)-L*R
        assert not np.any(delta%m)
        assert pack((delta//m)&1)==h^w


def test_mixed_hub_join_replays_and_reports_a_complete_negative():
    n=6
    columns=[(1<<(1<<n))-1,*[sum(((w>>i)&1)<<w for w in range(1<<n)) for i in range(n)]]
    span=BinarySpan(tuple(columns))
    target=cell_column((1,2),columns)^cell_column((0,2,3),columns)^cell_column((0,4,5),columns)
    graph=dict(ordinary=columns,span=span,residue=span.reduce(target)[0],carries=target)
    cells,report=recognize_mixed_hub(graph,0)
    assert cells is not None and len(cells)<=6 and report['status']=='mixed_hub_match'
    for cell in cells:target^=cell_column(cell,columns)
    assert span.reduce(target)[0]==0
    cubic=columns[1]&columns[2]&columns[3]
    cells,report=recognize_mixed_hub(dict(graph,residue=span.reduce(cubic)[0],carries=cubic),0)
    assert cells is None
    assert report['five_scope_complete'] and report['six_scope_complete']


@pytest.mark.skipif(shutil.which('g++') is None,reason='native research join requires g++')
def test_native_join_checks_full_coordinates_and_exhausts_a_negative():
    n=7
    columns=[(1<<(1<<n))-1,*[sum(((w>>i)&1)<<w for w in range(1<<n)) for i in range(n)]]
    span=BinarySpan(tuple(columns))
    cells=((1,2),(3,4),(0,1,4),(0,2,5),(0,3,6))
    target=0
    for c in cells:target^=cell_column(c,columns)
    graph=dict(ordinary=columns,span=span,residue=span.reduce(target)[0],carries=target)
    selected,report=recognize_native(graph,0)
    assert selected and len(selected)<=len(cells) and report['status']=='native_match'
    for c in selected:target^=cell_column(c,columns)
    assert span.reduce(target)[0]==0
    cubic=columns[1]&columns[2]&columns[3]
    selected,report=recognize_native(dict(graph,residue=span.reduce(cubic)[0],carries=cubic),0)
    assert selected is None and report['five_scope_complete'] and report['six_scope_complete']
    s=cell_column((0,1,5),columns)^cell_column((2,3,4),columns)^cell_column((2,5,6),columns)
    selected,report=recognize_native(dict(graph,residue=span.reduce(s)[0],carries=s),0,
                                     maximum_cells=7,alternate_hub=2)
    assert selected and len(selected)<=7 and report['status']=='native_match'


def test_odd_width_fringe_replays_nonzero_parity_and_certificate():
    m=32
    parent=compile_shared_inverse_leaf(m)
    ctx=dict(certified_chart(parent),modulus=m)
    charts,census=fringe_branches(ctx,[stage(ctx,8),stage(ctx,16)])
    assert census['complete_quadratic_parity_filter']
    assert census['fringe_parity_dimension']>=1
    chart=next(g for g in charts if np.any(g['fixed_fringe']))
    cells,_=recognize(chart)
    assert cells is not None
    recipe=recover(chart,cells)
    assert any(v['D']==4 for v in recipe['translations'])
    child=attach(parent,construct(parent,recipe),recipe)
    assert verify(child)['all_zero_words']==verify_shared_leaf(child)['all_zero_words']


def test_published_32768_replays_under_the_improved_cap():
    primary=compile_shared_inverse_leaf(32768)
    low=compile_shared_inverse_leaf(32768,coefficient_cap=7)
    assert primary['variables']<=40 and metrics(primary)['maxQ']<=7
    assert low['variables']<=40 and metrics(low)['maxQ']<=7
    assert primary['verification']['unit_pairs']==low['verification']['unit_pairs']==16384


def test_published_65536_is_a_valid_32k_row_parent():
    child=compile_shared_inverse_leaf(65536,coefficient_cap=8)
    assert child['variables']<=48 and child['auxiliary_bits']==0
    assert child['verification']['unit_pairs']==32768
    assert len(child['verification']['all_zero_words'])==32768
    # Check the scale with the longest congruence matrix exceeds the
    # old 32k-row cap yet avoids any native 48-bit cube allocation.
    chart=dict(certified_chart(child),modulus=65536)
    first=stage(chart,256)
    assert first['report']['congruence_rows']>32768


def test_count_holes_and_inherited_five_are_exact():
    from compiler.dyadic_tangent_lift import _atom
    from compiler.zero_chart_dyadic_lift import energy
    words=[w for w in range(32) if 0 < w&15 < 15]
    cols=[(1<<len(words))-1,*[sum(((w>>i)&1)<<j for j,w in enumerate(words)) for i in range(5)]]
    ranges,info=certified_literal_ranges(cols)
    assert info['complete_four_literal_range_search']
    assert (0,1,2,3) in ranges and (0,1,2,3,4) in ranges
    for c,(p,offset) in ranges.items():
        q=_atom(6,5,c,p,offset)
        for w in range(32):
            wt=sum(((w>>i)&1)^((p>>j)&1) for j,i in enumerate(c))-offset
            assert all(energy(q,6,w|(z<<5))>=0 for z in (0,1))
            if w in words:
                assert 0<=wt<=3
                assert energy(q,6,w|((wt//2)<<5))==0
                assert energy(q,6,w|((1-wt//2)<<5))>0
    span=BinarySpan(tuple(cols))
    raw=cell_column((0,1,2,3,4),cols)
    graph=dict(ordinary=cols,span=span,residue=span.reduce(raw)[0],carries=raw)
    cells,report=recognize_care_counts(graph,seconds=5)
    assert cells==((0,1,2,3,4),) and report['status']=='range_bank_one'


def test_five_input_count_leaf_replays_against_whole_native_cube():
    m=256
    parent=compile_shared_inverse_leaf(m)
    graph=combine([stage(dict(certified_chart(parent),modulus=m),d) for d in (16,32,64,128)])
    cells,_=recognize(graph)
    ranges,_=certified_literal_ranges(graph['ordinary'])
    extra=next(c for c in ranges if len(c)==5 and graph['span'].reduce(cell_column(c,graph['ordinary']))[0]==0)
    recipe=recover(dict(graph,range_cells=ranges),[*cells,extra])
    point=attach(parent,construct(parent,recipe),recipe)
    result=verify(point)
    assert result['unit_pairs']==256
    assert result['all_zero_words']==verify_shared_leaf(point)['all_zero_words']


def test_exact_four_cell_local_rewrite_to_two():
    from compiler.syndrome_exchange import exchange_to_two,syndrome
    codes=(1,2,4,8,16,31)
    original=15
    decision=exchange_to_two(codes,original,4,deadline=time.monotonic()+1)
    assert decision['move']=='four_to_two'
    assert decision['mask'].bit_count()==2
    assert syndrome(codes,decision['mask'])==syndrome(codes,original)


def test_published_8192_tangent_gain_loads_through_explicit_cap():
    point=compile_shared_inverse_leaf(8192,coefficient_cap=7)
    assert point['variables']<=28 and point['auxiliary_bits']==0
    assert metrics(point)['maxQ']<=7
    assert point['verification']['unit_pairs']==4096
    assert len(point['verification']['all_zero_words'])==4096


def test_published_16384_tangent_gain_preserves_previous_cap():
    primary=compile_shared_inverse_leaf(16384,coefficient_cap=8)
    lower=compile_shared_inverse_leaf(16384,coefficient_cap=6)
    assert primary['variables']<=33
    assert lower['variables']<=35 and metrics(lower)['maxQ']<=6
    assert primary['verification']['unit_pairs']==lower['verification']['unit_pairs']==8192


def test_five_shared_input_majority_cells_reconstruct_target():
    n=6
    cols=[(1<<(1<<n))-1,*[sum(((w>>i)&1)<<w for w in range(1<<n)) for i in range(n)]]
    span=BinarySpan(tuple(cols))
    pairs=list(combinations(range(1,n),2))
    for k,function,label in ((5,recognize_hub_five,'five'),(6,recognize_hub_six,'six')):
        want=[(0,i,j) for i,j in pairs[:k]]
        target=0
        for c in want:target^=cell_column(c,cols)
        g=dict(ordinary=cols,span=span,residue=span.reduce(target)[0])
        got,diagnostic=function(g,0)
        assert set(got)==set(want)
        assert diagnostic['status']==f'{label}_same_hub_tangent_lift'
