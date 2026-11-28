import copy
import json
import pytest
from compiler.affine_count_circuit import CountBuilder,expression,verify as verify_count
from compiler.cascaded_port_dyadic_lift import prepare_prefix,construct,verify,attach
from compiler.zero_chart_dyadic_lift import energy
from compiler.affine_port_dyadic_lift import recognize
from compiler.affine_port_lift_certificate import attach as attach_simple
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,verify_shared_leaf_certificate,compile_shared_inverse_leaf


def anchor(copies=1):
    b=CountBuilder(1);wire=expression(0,[(0,1)])
    for _ in range(copies-1):
        wire=b.majority([wire,wire,wire])
    p=dict(modulus=4,target=1,variables=copies,auxiliary_bits=0,
        coefficients=b.coefficients(),affine_count_dag=b.proof_program(),
        left_offset=1,right_offset=1,left_weights=[2]*copies,right_weights=[2]*copies)
    p['verification']=verify_count(p);return p


def build(p):
    n=p['variables'];prefix=[dict(inputs=[expression(0,[(0,1)])]*2,phase=0)]
    active=[dict(inputs=[expression(0,[(n,1)])]*2,phase=0)]
    phase=[0]*(n+2);phase[-1]=1
    return prefix,active,phase,construct(p,prefix,active,phase)


def test_cascade_full_native_zeros_global_nonnegativity_and_no_free_hidden_prefix():
    p=anchor();prefix,active,phase,child=build(p)
    working,words,columns,carry=prepare_prefix(p,prefix)
    assert working['auxiliary_bits']==1 and working['internal_search_only_NOT_catalog_eligible']
    proof=verify(p,child);n=child['variables']
    energies=[energy(child['coefficients'],n,w) for w in range(1<<n)]
    assert min(energies)==0 and {w for w,e in enumerate(energies) if e==0}==set(proof['all_zero_words'])
    assert child['auxiliary_bits']==0 and proof['unit_pairs']==4
    with pytest.raises(ValueError,match='forward references'):
        construct(p,[dict(inputs=[expression(0,[(1,1)])]*2,phase=0)],active,phase)


def test_large_cascade_typed_API_reconstructs_and_rejects_forged_prefix(tmp_path):
    p=anchor(25);prefix,active,phase,raw=build(p);point=attach(p,raw)
    assert verify_shared_leaf_certificate(point)['unit_pairs']==4
    with pytest.raises(ValueError,match='limited to24'):
        verify_shared_leaf(point)
    path=tmp_path/'cascade.json';path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=[point])))
    result=compile_shared_inverse_leaf(8,path=path)
    assert result['variables']==28 and result['verification']['all_prefix_outputs_counted']
    bad=copy.deepcopy(point);bad['affine_port_lift']['phase'][-1]^=1
    with pytest.raises(ValueError):
        verify_shared_leaf_certificate(bad)
    bad=copy.deepcopy(point);bad['affine_port_lift']['prefix'][0]['inputs'][0]=expression(0,[(0,2)])
    with pytest.raises(ValueError):
        verify_shared_leaf_certificate(bad)


def test_coherently_rebuilt_nonboolean_ports_or_wrong_phase_are_not_arithmetic_proofs():
    p=anchor();prefix,active,phase,raw=build(p)
    bad_prefix=copy.deepcopy(prefix);bad_prefix[0]['inputs'][0]=expression(0,[(0,2)])
    wrong=construct(p,bad_prefix,active,phase)
    with pytest.raises(ValueError,match='not Boolean'):
        verify(p,wrong)
    bad_phase=phase.copy();bad_phase[-1]=0
    wrong=construct(p,prefix,active,bad_phase)
    with pytest.raises(ValueError,match='modular arithmetic'):
        verify(p,wrong)


def test_large_cascade_can_anchor_a_further_simple_lift_without_saved_witness_trust():
    p=anchor(25);_,_,_,raw=build(p);first=attach(p,raw)
    first['verification']=verify_shared_leaf_certificate(first)
    second=recognize(first,seconds=2)['candidate'];assert second
    result=attach_simple(first,second);proof=verify_shared_leaf_certificate(result)
    assert result['variables']==29 and result['modulus']==16
    assert proof['unit_pairs']==8 and proof['typed_parent_kind']=='affine_port_lift'
