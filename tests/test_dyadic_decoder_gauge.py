from itertools import product
import pytest
from sat_qubo.dyadic_decoder_gauge import normalize_common_half,verify_common_half,balance_promoted_top_phase


def test_common_half_gauge_saves_one_operand_port_without_changing_any_product():
    case=dict(modulus=128,width=2,left_offset=1,right_offset=1,left_weights=(64,2),right_weights=(4,0),selected=(0,))
    changed,phase=normalize_common_half(case)
    assert phase==(1,0)and changed['left_weights']==(0,2)and changed['right_weights']==(68,0)
    for bits in product((0,1),repeat=2):
        vals=[[(c[s+'_offset']+sum(a*b for a,b in zip(c[s+'_weights'],bits)))%128 for s in('left','right')]for c in(case,changed)]
        assert vals[0][0]*vals[0][1]%128==vals[1][0]*vals[1][1]%128
    assert verify_common_half(case,changed,phase)['saved_COPY_ports']==1


def test_double_half_state_is_not_silently_erased_and_even_operands_are_rejected():
    case=dict(modulus=128,width=1,left_offset=1,right_offset=1,left_weights=(64,),right_weights=(64,),selected=(0,))
    changed,phase=normalize_common_half(case)
    assert phase==(0,)and changed==case
    with pytest.raises(ValueError):normalize_common_half(dict(case,left_offset=0))


def test_symmetric_right_phase_eliminates_activation_cost_without_omitting_outputs():
    base=dict(modulus=128,width=2,left_offset=1,right_offset=1,left_weights=(2,0),right_weights=(0,4))
    result=balance_promoted_top_phase(base,(0,0,1,0),4)
    assert result['right_lift_phase']==(0,0,1,0)
    assert result['saved_phase_activation_COPY_ports']==1
    assert result['increment']==6 and result['child_disjoint_ports']==16
    assert result['new_output_ports']==4
