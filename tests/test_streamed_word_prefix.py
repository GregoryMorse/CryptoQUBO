import copy
import numpy as np
import pytest
from compiler.streamed_word_prefix import prepare,validate,normalize,WordPrefixRangeOracle
from compiler.streamed_count_context import PROFILE,StreamedCountRangeOracle
from compiler.streamed_sequential_count_lift import construct,construct_word,attach,verify,PROOF_FORMAT,WORD_PROOF_FORMAT
from compiler.integer_count_range import _prepare_affine
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from tests.test_streamed_count_dyadic_lift import parent
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,verify_shared_leaf_certificate


def context():
    B=np.asarray([[w >> i&1 for i in range(8)] for w in range(256)],dtype=np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));p=_prepare_affine(A)
    p.update(profile=PROFILE,source_fingerprint='test-only-word-care',source_modulus=32)
    return dict(profile=PROFILE,A=A,B=B,problem=p,affine=BinarySpan(((1 << len(B))-1,*map(pack,B.T))),
        carry=0,labels=np.zeros(len(B),dtype=np.int64),source_fingerprint=p['source_fingerprint'])


def test_three_output_prefix_full_graph_and_range_oracle():
    c=context();form=[0]+[1]*8;p=prepare(c,form)
    assert p['B'].shape==(256,11) and len(p['affine'].basis)==12
    with pytest.raises(ValueError):StreamedCountRangeOracle(p['problem'])
    with WordPrefixRangeOracle(p['problem']) as oracle:r=oracle.solve((0,)*8+(1,1,1),seconds=3)
    assert r['form'] is not None
    c['carry']=pack(p['B'][:,-3])^pack(p['B'][:,-2])^pack(p['B'][:,-1])
    identity=normalize(c,p,form,dict(count_forms=[]))
    assert identity['charged_count_outputs']==3
    assert identity['head_modes']==['carry']*3 and identity['blocks'][0]['weights']==[2,4,8]


@pytest.mark.parametrize('kind',['form','graph','parent','profile'])
def test_three_output_prefix_rejects_changed_binding(kind):
    p=copy.deepcopy(prepare(context(),[0]+[1]*8)['problem'])
    if kind=='form':p['word_form']=(0,)+((1,)*7)+(0,)
    elif kind=='graph':p['A'][0,-1]^=1
    elif kind=='parent':p['prefix_parent_problem']['C'][0,0]+=1
    else:p['profile']='invented'
    with pytest.raises(ValueError):validate(p)


def test_word_compiler_native_control_and_legacy_profile_not_widened():
    p=parent();blocks=[dict(form=[0,8],weights=[2,4,8])]
    with pytest.raises(ValueError,match='one/two'):construct(p,blocks,[0,1])
    leaf=attach(p,construct_word(p,blocks,[0,1]));proof=verify(leaf)
    assert leaf['affine_port_lift']['format']==WORD_PROOF_FORMAT
    assert proof['all_zero_words']==verify_shared_leaf(leaf)['all_zero_words']
    assert proof['charged_count_outputs']==3 and proof['complete_preceding_integer_ranges']==[[0,8]]
    leaf['affine_port_lift']['format']=PROOF_FORMAT
    with pytest.raises(ValueError):verify(leaf)
    with pytest.raises(ValueError,match='PRECEDING'):
        verify(attach(p,construct_word(p,[dict(form=[0,16],weights=[2,4,8])],[0,0])))


def test_word_large_dispatch_reuses_third_orbit_bit_in_later_cell():
    from compiler.affine_count_circuit import CountBuilder,expression
    b=CountBuilder(1);wire=expression(0,[(0,1)])
    for _ in range(43):wire=b.majority([wire,wire,wire])
    p=dict(modulus=4,target=1,variables=44,auxiliary_bits=43,coefficients=b.coefficients(),
        affine_count_dag=b.proof_program(),left_offset=1,right_offset=1,
        left_weights=[2]+[0]*43,right_weights=[2]+[0]*43)
    blocks=[dict(form=[0,8]+[0]*43,weights=[2,4,8]),dict(form=[0]*47+[2],weights=[2])]
    leaf=attach(p,construct_word(p,blocks,[0,1]+[0]*43,['orbit']*3+['carry']))
    proof=verify_shared_leaf_certificate(leaf)
    assert leaf['variables']==49 and proof['unit_pairs']==4
    assert proof['orbit_twisted_internal_state_axes']==[46]
    assert proof['charged_count_outputs']==4


def test_three_output_prefix_rejects_range_or_affine_dependent_chart():
    for form in ([0]+[3]*8,[0]+[1]*7+[0],[0]+[1]*7+[.5]):
        with pytest.raises(ValueError):prepare(context(),form)
