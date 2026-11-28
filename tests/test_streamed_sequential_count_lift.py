import copy
import time
import pytest
from compiler.streamed_sequential_count_lift import construct,attach,verify
from compiler.streamed_count_dyadic_lift import construct as parallel,attach as attach_parallel
from tests.test_streamed_count_dyadic_lift import parent
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,verify_shared_leaf_certificate


def true_cascade():
    p=attach_parallel(parent(),parallel(parent(),[[0,2]],[0,1]))
    # p has (x,copy(x),v). First state is AND(x,v). The second is
    # x XOR v = x+v-2*AND(x,v), not a count affine in the original bits.
    blocks=[dict(form=[0,1,0,1],weights=[2]),dict(form=[0,2,0,2,-4],weights=[2])]
    return attach(p,construct(p,blocks,[0,1,0,0],['orbit','carry']))


def test_real_ordered_dependency_and_orbit_twist_match_complete_native_cube():
    leaf=true_cascade();proof=verify(leaf);native=verify_shared_leaf(leaf)
    assert proof['all_zero_words']==native['all_zero_words']
    assert proof['unit_pairs']==8 and leaf['variables']==6
    assert proof['charged_count_outputs']==2
    assert proof['orbit_twisted_internal_state_axes']==[3]
    assert proof['complete_preceding_integer_ranges']==[[0,2],[0,2]]
    assert not proof['independent_full_child_native_cube_enumerated']


@pytest.mark.parametrize('kind',['polynomial','left','right','block','phase','parent','program','mode'])
def test_altered_ordered_proof_material_is_rejected(kind):
    leaf=true_cascade();payload=leaf['affine_port_lift']
    if kind=='polynomial':leaf['coefficients'][0]+=1
    elif kind in ('left','right'):leaf[kind+'_offset']+=1
    elif kind=='block':payload['blocks'][1]['form'][-1]+=1
    elif kind=='phase':payload['phase'][0]^=1
    elif kind=='parent':payload['parent']['coefficients'][0]+=1
    elif kind=='program':leaf['certified_cell_program']['atoms'][-1]['form']['constant']+=1
    else:payload['head_modes'][0]='carry'
    with pytest.raises(ValueError):verify(leaf)


def test_two_output_count_digits_are_separately_charged_and_typed():
    p=parent()
    blocks=[dict(form=[0,2],weights=[2,4]),dict(form=[0,0,1,1],weights=[2])]
    leaf=attach(p,construct(p,blocks,[0,1],['carry','orbit','carry']))
    proof=verify(leaf)
    assert proof['all_zero_words']==verify_shared_leaf(leaf)['all_zero_words']
    assert proof['charged_count_outputs']==3


def test_range_must_hold_on_the_whole_preceding_graph_not_just_mask_parity():
    p=parent()
    with pytest.raises(ValueError,match='PRECEDING'):
        verify(attach(p,construct(p,[dict(form=[0,4],weights=[2])],[0,1])))
    with pytest.raises(ValueError,match='RAW'):
        verify(attach(p,construct(p,[dict(form=[0,2],weights=[2])],[0,0])))


def test_forward_references_fractional_coefficients_and_unpaid_heads_are_rejected():
    p=parent()
    for blocks in ([dict(form=[0,2,0],weights=[2])],[dict(form=[0,2.0],weights=[2])]):
        with pytest.raises(ValueError,match='EARLIER'):construct(p,blocks,[0,1])
    with pytest.raises(ValueError,match='EACH'):
        construct(p,[dict(form=[0,2],weights=[2,4])],[0,1],['carry'])
    blocks=[dict(form=[0,2]+[0]*j,weights=[2,4]) for j in range(0,10,2)]
    with pytest.raises(ValueError,match='eight-head'):construct(p,blocks,[0,1])


def test_large_ordered_dispatch_keeps_legacy_and_native_guards():
    from compiler.affine_count_circuit import CountBuilder,expression
    from compiler.sequential_count_block_lift import construct as legacy
    builder=CountBuilder(1);wire=expression(0,[(0,1)])
    for _ in range(40):wire=builder.majority([wire,wire,wire])
    p=dict(modulus=4,target=1,variables=41,auxiliary_bits=40,coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program(),left_offset=1,right_offset=1,
        left_weights=[2]+[0]*40,right_weights=[2]+[0]*40)
    blocks=[dict(form=[0,2]+[0]*(40+j),weights=[2]) for j in range(7)]
    phase=[0,1]+[0]*40
    with pytest.raises(ValueError,match='bounded'):legacy(p,blocks,phase)
    leaf=attach(p,construct(p,blocks,phase));proof=verify_shared_leaf_certificate(leaf)
    assert leaf['variables']==49 and proof['unit_pairs']==4
    assert proof['proof_status']=='exact_streamed_sequential_count_dyadic_lift_verified'
    with pytest.raises(ValueError):verify_shared_leaf(leaf)


def test_depth_deadline_and_unreviewed_transform_guards():
    with pytest.raises(ValueError):verify(true_cascade(),proof_depth=4)
    with pytest.raises(TimeoutError):verify(true_cascade(),deadline=time.monotonic()-1)
    leaf=true_cascade();leaf['affine_port_lift']['coordinate_complement']=1
    with pytest.raises(ValueError):verify(leaf)


def test_large_typed_dispatch_checks_real_reused_orbit_state():
    from compiler.affine_count_circuit import CountBuilder,expression
    builder=CountBuilder(1);wire=expression(0,[(0,1)])
    for _ in range(40):wire=builder.majority([wire,wire,wire])
    p=dict(modulus=4,target=1,variables=41,auxiliary_bits=40,coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program(),left_offset=1,right_offset=1,
        left_weights=[2]+[0]*40,right_weights=[2]+[0]*40)
    blocks=[dict(form=[0,2]+[0]*40,weights=[2]),
        dict(form=[0]*42+[2],weights=[2]),
        *(dict(form=[0,2]+[0]*(40+j),weights=[2]) for j in range(2,7))]
    leaf=attach(p,construct(p,blocks,[0]*42,['orbit']+['carry']*6))
    proof=verify_shared_leaf_certificate(leaf)
    assert leaf['variables']==49 and proof['unit_pairs']==4
    assert proof['orbit_twisted_internal_state_axes']==[41]
    assert proof['charged_count_outputs']==7 and proof['exact_raw_decoder_carry_replayed']
