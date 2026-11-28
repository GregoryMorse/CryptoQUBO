from itertools import product
from copy import deepcopy
import json
import numpy as np
import pytest

from scripts.rechart_collective_release_states import rewrite_decoder,transform_word,rechart_cases
from scripts.verify_collective_release_rechart import verify_record


FORMS = ((0,(1,-1,1,-1,0,0,0,1)),(0,(0,-1,0,0,1,1,-1,1)))


def test_exact_zero_parameterization_spans_the_entire_rational_kernel():
    from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
    from scripts.polish_streaming_fixed_leaf import features
    _,Z=features((0,3,5,6),3)
    N,proof,raw=exact_zero_parameterization(Z)
    assert proof['exact_zero_rank']+N.shape[1]==Z.shape[1]
    assert np.max(np.abs(Z.astype(float)@N))<1e-12
    free=list(raw['free_columns']);assert np.array_equal(N[free],np.eye(len(free)))


def test_big_exact_kernel_denominator_stays_a_numeric_float_array():
    from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
    # 2*x_i=x_(i+1), i=0..69: the exact free-coordinate basis has
    # denominator2**70 but all normalized entries are <=1.
    Z=np.zeros((70,71),dtype=np.int64)
    for i in range(70):Z[i,i]=2;Z[i,i+1]=-1
    N,proof,raw=exact_zero_parameterization(Z)
    assert proof['rref_denominator']>2**64
    assert N.dtype.kind=='f' and np.all(np.isfinite(N))
    assert np.max(np.abs(Z@N))==0 and N[-1,0]==1


def test_unimodular_decoder_change_is_exact_even_off_boolean_cell_domain():
    weights=(2,4,6,3,2,4,7,6);pivots=(3,6)
    new,offset=rewrite_decoder(weights,1,8,pivots,FORMS)
    assert new[7]==0
    for bits in product((0,1),repeat=8):
        transformed=list(bits)
        for axis,(constant,row) in zip(pivots,FORMS):
            transformed[axis]=constant+sum(a*b for a,b in zip(row,bits))
        assert (1+sum(a*b for a,b in zip(weights,bits)))%8==(offset+sum(a*b for a,b in zip(new,transformed)))%8


def test_nonbinary_root_coordinate_is_not_silently_clamped():
    # x=z=t=1, all other bits zero gives T1=3.
    with pytest.raises(ValueError,match='outside the binary'):
        transform_word(1+4+128,(3,6),FORMS,tuple(range(7)))


def test_single_root_coordinate_decoder_can_retire_equal_weight_state():
    form=((0,(1,1,-1)),)
    new,offset=rewrite_decoder((4,4,2),1,8,(0,),form)
    assert new==(4,0,6) and offset==1
    for bits in product((0,1),repeat=3):
        changed=(bits[0]+bits[1]-bits[2],bits[1],bits[2])
        assert (1+4*bits[0]+4*bits[1]+2*bits[2])%8==(offset+sum(a*b for a,b in zip(new,changed)))%8


def test_finite_pivot_grammar_retires_state_and_counts_all_remaining_ports():
    words=[]
    for w in range(256):
        bits=[w>>i&1 for i in range(8)]
        values=[c+sum(a*b for a,b in zip(row,bits)) for c,row in FORMS]
        if all(v in (0,1) for v in values):words.append(w)
    base=dict(width=8,modulus=8,left_weights=(2,4,6,3,2,4,7,6),right_weights=(0,)*8,
              left_offset=1,right_offset=1,selected=words)
    cases,stats=rechart_cases(base,FORMS)
    assert stats['retiring_derivations'] and cases
    record=next(c for c in cases if any(d['pivots']==(3,6) and 7 in d['retired_axes'] for d in c['derivations']))
    assert record['case']['width']==7
    assert record['target_counted_variables']==8+sum(bool(v) for v in record['case']['left_weights'])
    assert all(l or r for l,r in zip(record['case']['left_weights'],record['case']['right_weights']))


def test_independent_scalar_verifier_rejects_decoder_and_port_count_corruption():
    weights=(2,4,6,3,2,4,7,6)
    words=[]
    for w in range(256):
        bits=[w>>i&1 for i in range(8)]
        if (sum(a*b for a,b in zip(weights,bits))%8==0 and
                all(c+sum(a*b for a,b in zip(row,bits)) in (0,1) for c,row in FORMS)):
            words.append(w)
    base=dict(width=8,modulus=8,left_weights=weights,right_weights=(0,)*8,left_offset=1,right_offset=1,selected=words)
    cases,_=rechart_cases(base,FORMS)
    record=next(c for c in cases if any(d['pivots']==(3,6) for d in c['derivations']))
    assert verify_record(base,FORMS,record)['affine_identity_on_all_integer_assignments']
    bad=deepcopy(record);bad['case']['left_offset']=(bad['case']['left_offset']+1)%8
    with pytest.raises(ValueError,match='affine decoding identity'):verify_record(base,FORMS,bad)
    bad=deepcopy(record);bad['target_counted_variables']-=1
    with pytest.raises(ValueError,match='missing counted'):verify_record(base,FORMS,bad)


@pytest.mark.parametrize('lp_method,reduce',[(1,False),(2,False),(1,True),(2,True)])
def test_sampled_LP_success_is_never_reported_as_a_full_QUBO(tmp_path,lp_method,reduce):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    from scripts.probe_collective_rechart_teacher import run
    # Four odd-prefix words whose decoders are inverse modulo64. Their
    # initial master is feasible; this control deliberately requests ONLY
    # that stage, not a full leaf audit or catalog admission.
    case=dict(width=2,modulus=64,left_offset=1,right_offset=1,
              left_weights=(42,12),right_weights=(2,4),selected=(0,1,2,3))
    source=tmp_path/'case.json';output=tmp_path/'report.json'
    source.write_text(json.dumps(dict(status='bounded_paired_root_census_complete',source_face_sha256='control',
        cases=[dict(id='control',case=case,target_counted_variables=12,exact_proof=None)])))
    result=run(source,output,seconds=10,sampled_first_only=True,lp_method=lp_method,eliminate_zero_equalities=reduce)
    assert result['status']=='sampled_real_master_feasible_NOT_QUBO'
    assert result['whole_cube_and_integer_and_counted_proof_STILL_REQUIRED']
    assert not result['pending_integer_points'] and not result['public_catalog_mutated']


def test_barrier_numeric_negative_is_not_called_an_exact_certificate(tmp_path):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    from scripts.probe_collective_rechart_teacher import run
    # The extra three bits must have even parity. Four required zeros on
    # that cube cannot be separated quadratically from all four odd words.
    case=dict(width=5,modulus=64,left_offset=1,right_offset=1,left_weights=(42,12,32,32,32),
              right_weights=(2,4,0,0,0),selected=tuple(r+4*z for r in range(4) for z in (0,3,5,6)))
    source=tmp_path/'negative.json';output=tmp_path/'negative_report.json'
    source.write_text(json.dumps(dict(status='bounded_paired_root_census_complete',source_face_sha256='control',
        cases=[dict(id='control',case=case,target_counted_variables=15,exact_proof=None)])))
    result=run(source,output,seconds=10,sampled_first_only=True,lp_method=2,skip_negative_proof=True)
    assert result['status'] in ('numeric_negative_NOT_exact_proof','numeric_unbounded_bounded_objective_NOT_proof')
    assert 'exact_proof' not in result
