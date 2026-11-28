import copy
import pytest
from compiler.certified_cell_program import FORMAT
from compiler.streamed_count_dyadic_lift import construct, attach, verify
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, verify_shared_leaf_certificate


def parent():
    return dict(modulus=4,target=1,variables=1,auxiliary_bits=0,coefficients=[0,0],
        left_offset=1,right_offset=1,left_weights=[2],right_weights=[2],
        certified_cell_program=dict(format=FORMAT,variables=1,atoms=[]))


def fixture():
    p = parent()
    return attach(p,construct(p,[[0,2]],[0,1]))


def test_streamed_typed_composition_agrees_with_independent_native_cube():
    p = fixture()
    proof = verify(p)
    native = verify_shared_leaf(p)
    assert proof['all_zero_words'] == native['all_zero_words']
    assert proof['unit_pairs'] == 4 and proof['exact_raw_decoder_carry_replayed']
    assert not proof['independent_full_child_native_cube_enumerated']


@pytest.mark.parametrize('kind',['polynomial','left','right','count','phase','parent','program'])
def test_changed_proof_material_is_rejected(kind):
    p = copy.deepcopy(fixture())
    if kind == 'polynomial':
        p['coefficients'][0] += 1
    elif kind in ('left','right'):
        p[kind+'_offset'] += 1
    elif kind == 'count':
        p['affine_port_lift']['forms'][0][1] += 1
    elif kind == 'phase':
        p['affine_port_lift']['phase'][0] ^= 1
    elif kind == 'parent':
        p['affine_port_lift']['parent']['coefficients'][0] += 1
    else:
        p['certified_cell_program']['atoms'][0]['form']['constant'] += 1
    with pytest.raises(ValueError):
        verify(p)


def test_complete_care_range_not_only_correct_mask_parity_is_required():
    p = parent()
    with pytest.raises(ValueError,match='outside0..3'):
        verify(attach(p,construct(p,[[0,4]],[0,1])))


def test_49_variable_API_replays_typed_proof_without_relaxing_native_guard():
    from compiler.affine_count_circuit import CountBuilder,expression
    from compiler.general_count_dyadic_lift import construct as legacy_construct
    builder = CountBuilder(1)
    wire = expression(0,[(0,1)])
    for _ in range(40):
        wire = builder.majority([wire,wire,wire])
    p = dict(modulus=4,target=1,variables=41,auxiliary_bits=40,
        coefficients=builder.coefficients(),affine_count_dag=builder.proof_program(),
        left_offset=1,right_offset=1,left_weights=[2]+[0]*40,right_weights=[2]+[0]*40)
    forms = [[0,2]+[0]*40]*7
    phase = [0,1]+[0]*40
    with pytest.raises(ValueError,match='bounded'):
        legacy_construct(p,forms,phase)
    child = attach(p,construct(p,forms,phase))
    assert child['variables'] == 49
    proof = verify_shared_leaf_certificate(child)
    assert proof['unit_pairs'] == 4 and len(proof['all_zero_words']) == 4
    with pytest.raises(ValueError):
        verify_shared_leaf(child)


def test_streamed_bounds_and_recursion_remain_explicit():
    with pytest.raises(ValueError):
        construct(parent(),[[0,2.0]],[0,1])
    with pytest.raises(ValueError):
        verify(fixture(),proof_depth=4)
