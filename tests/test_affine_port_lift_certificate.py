import copy
import json
import pytest
from compiler.affine_port_dyadic_lift import recognize
from compiler.affine_port_lift_certificate import attach,verify
from compiler.affine_count_circuit import CountBuilder,expression,verify as verify_count
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,verify_shared_leaf_certificate,complement_shared_leaf


def anchor():
    # Large redundant TEST fixture with two zeros only; never catalogued.
    b=CountBuilder(1);port=expression(0,[(0,1)])
    for _ in range(24):
        port=b.majority([port,port,port])
    left=[2]*25;right=[2]*25
    point=dict(modulus=4,target=1,variables=25,auxiliary_bits=0,
        left_offset=1,right_offset=1,left_weights=left,right_weights=right,
        coefficients=b.coefficients(),affine_count_dag=b.proof_program())
    point['verification']=verify_count(point)
    return point


def test_typed_lift_replays_arithmetic_and_never_expands_native_guard(tmp_path):
    p=anchor();raw=recognize(p,seconds=2)['candidate'];assert raw
    point=attach(p,raw);proof=verify(point)
    assert proof['unit_pairs']==4 and len(proof['all_zero_words'])==4
    assert proof['parent_modulus_halves_strictly']
    with pytest.raises(ValueError,match='limited to24'):
        verify_shared_leaf(point)
    # A bare large polynomial is refused, including a fabricated audit.
    broken=copy.deepcopy(raw);broken['verification']=proof
    with pytest.raises(ValueError,match='typed certificate'):
        verify_shared_leaf_certificate(broken)
    path=tmp_path/'typed.json'
    path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point])))
    compiled=compile_shared_inverse_leaf(8,path=path)
    assert compiled['verification']['unit_pairs']==4
    assert compiled['verification']['proof_method']=='parent_plus_integer_affine_port_lift'
    assert compiled['verification']['independent_quadratic_basis_identity_points']==352
    scaled=compile_shared_inverse_leaf(8,target=3,path=path)
    for word in compiled['verification']['all_zero_words']:
        x,y=((scaled[s+'_offset']+sum(v*(word>>i&1) for i,v in enumerate(scaled[s+'_weights'])))%8
             for s in ('left','right'))
        assert x*y%8==3
    loaded=verify_shared_leaf_certificate({k:v for k,v in point.items() if k!='certified_cell_program'})
    assert loaded['proof_method']=='parent_plus_integer_affine_port_lift'
    changed=complement_shared_leaf(point,1)
    assert 'affine_port_lift' not in changed and 'source_affine_port_lift_before_complement' in changed
    with pytest.raises(ValueError,match='typed certificate'):
        verify_shared_leaf_certificate(changed)


def test_nested_typed_lifts_replay_both_anchors_without_trusting_saved_words():
    p=anchor();first=attach(p,recognize(p,seconds=2)['candidate'])
    first['verification']=verify_shared_leaf_certificate(first)
    second_raw=recognize(first,seconds=2)['candidate'];assert second_raw
    second=attach(first,second_raw);proof=verify_shared_leaf_certificate(second)
    assert second['variables']==27 and second['modulus']==16
    assert proof['unit_pairs']==8 and proof['typed_parent_kind']=='affine_port_lift'
    bad=copy.deepcopy(second)
    bad['affine_port_lift']['parent']['affine_port_lift']['parent']['coefficients'][0]+=1
    with pytest.raises(ValueError):
        verify_shared_leaf_certificate(bad)


@pytest.mark.parametrize('change',['energy','decoder','phase','parent','recursion'])
def test_typed_lift_tampering_or_cycle_is_rejected(change):
    p=anchor();point=attach(p,recognize(p,seconds=2)['candidate']);bad=copy.deepcopy(point)
    if change=='energy':bad['coefficients'][0]+=1
    if change=='decoder':bad['left_weights'][0]^=4
    if change=='phase':bad['affine_port_lift']['phase'][0]^=1
    if change=='parent':bad['affine_port_lift']['parent']['coefficients'][0]+=1
    if change=='recursion':bad['affine_port_lift']['parent']['modulus']=8
    with pytest.raises(ValueError):
        verify_shared_leaf_certificate(bad)
    with pytest.raises(ValueError,match='bounded typed'):
        verify_shared_leaf_certificate(point,_proof_depth=5)
