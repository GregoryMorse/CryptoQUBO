from scripts.rewrite_seeded_carry_circuit import reduce_local
import pytest
from scripts.compile_conditional_promoted_carry import direct_literal_gate_polynomial,verify_direct_gate_sum,audit_direct_gate_care,audit_affine_root_care
from compiler.affine_root_qubo import affine_count_gate_penalty
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def test_small_window_rewrite_preserves_exact_xor_and_cancels_existing_replacement():
    values=(3,5,6,8,16,27)
    for selected in((0,1),(0,1,2),(0,3,4)):
        out=reduce_local(values,selected)
        def xor(indices):
            result=0
            for i in indices:result^=values[i]
            return result
        assert xor(out)==xor(selected) and len(out)<len(selected)


def test_more_than_six_real_gates_are_proved_without_enumerating_joint_output_cube():
    gates=[dict(kind='and',inputs=(0,1))for _ in range(7)];width=9
    terms=[direct_literal_gate_polynomial('and',(0,1),(0,0),2+j,width)for j in range(7)]
    q=tuple(sum(v)for v in zip(*terms))
    proof=verify_direct_gate_sum(q,2,7,gates)
    assert proof['global_nonnegativity_proved'] and len(proof['exact_integer_gate_cubes'])==7
    base=dict(modulus=128,width=2,left_offset=1,right_offset=1,left_weights=(2,0),right_weights=(0,4))
    accounting=balance_promoted_top_phase(base,(0,0,1,0),7)
    assert accounting['increment']==9 and accounting['new_output_ports']==7


def test_direct_care_proof_checks_unique_codes_parity_and_rejects_tampering():
    gates=[dict(kind='and',inputs=(0,1)),dict(kind='majority',inputs=(0,1,2))]
    a=direct_literal_gate_polynomial('and',(0,1),(0,0),2,4)
    b=direct_literal_gate_polynomial('majority',(0,1,2),(0,0,0),3,4)
    q=tuple(x+y for x,y in zip(a,b));care=((0,0),(1,0),(2,0),(3,0))
    report=audit_direct_gate_care(q,2,2,gates,care)
    assert report['zero_output_words_by_live_pattern']=={0:(0,),1:(0,),2:(0,),3:(3,)}
    assert report['unique_output_code_for_every_input_proved']
    with pytest.raises(ValueError,match='parity'):audit_direct_gate_care(q,2,2,gates,((3,1),))
    bad=list(q);bad[0]+=1
    with pytest.raises(ValueError,match='coefficientwise'):audit_direct_gate_care(bad,2,2,gates,care)
    with pytest.raises(ValueError,match='complete exact'):audit_direct_gate_care(q[:-1],2,2,gates,care)


def test_affine_root_sum_requires_actual_Boolean_domain_and_exact_polynomial():
    # U=x0+x1 is Boolean only on care00,10,01. It is NOT an added state.
    forms=((0,(1,1)),(1,(-1,0)))
    q=affine_count_gate_penalty(forms,2,3);gates=[dict(kind='and',forms=forms)]
    audit=audit_affine_root_care(q,2,1,gates,((0,0),(1,0),(2,1)))
    assert audit['zero_output_words_by_live_pattern']=={0:(0,),1:(0,),2:(1,)}
    assert audit['integer_affine_root_sum_certificate']['global_nonnegativity_proved_by_integer_adjacent_root_identity']
    with pytest.raises(ValueError,match='not Boolean'):audit_affine_root_care(q,2,1,gates,((3,0),))
    with pytest.raises(ValueError,match='coefficientwise'):audit_affine_root_care((*q[:-1],q[-1]+1),2,1,gates,((0,0),))
