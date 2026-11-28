import numpy as np
from scripts.decode_cross_window_carry_bank import compact_check_matrix
from scripts.wrap_decoded_cross_window_carry import run as wrap
import json,hashlib,pytest


def test_direct_sparse_check_matrix_preserves_every_small_codeword_and_target():
    columns=[3,5,6,9,10,12];target=15
    matrix,rhs,rank=compact_check_matrix(columns,target)
    assert rank==3
    for mask in range(1<<len(columns)):
        actual=0
        for j,col in enumerate(columns):
            if mask>>j&1:actual^=col
        choice=np.asarray([mask>>j&1 for j in range(len(columns))],dtype=np.int8)
        assert bool(np.all((matrix@choice-rhs)%2==0))==(actual==target)


def test_carry_wrapper_binds_parent_algebra_not_run_timing(tmp_path):
    base=dict(modulus=2,width=1,left_offset=1,right_offset=1,left_weights=[1],right_weights=[1],seed=[0,0],selected=[0],timing=1)
    old=dict(reference_sha256='ref',parent_carry_sha256='pc',parent_proof_sha256='pp',parent_base=base)
    template=tmp_path/'template.json';template.write_text(json.dumps(old));native=dict(source_next_carry_sha256=hashlib.sha256(template.read_bytes()).hexdigest(),
        parent_base=dict(base,timing=2),source_parent_carry_sha256='pc',inputs=1,input_words=[0])
    nfile=tmp_path/'native.json';nfile.write_text(json.dumps(native));dfile=tmp_path/'decoded.json'
    dfile.write_text(json.dumps(dict(status='verified_finite_root_code_REQUIRES_full_leaf',code_bank_sha256='bank',candidate=dict(
        integer_carry_audit={},cell_record=dict(input_axes=[0],outputs=1,parity_by_live_pattern=[[0,0]],nonnegative_affine_root_sum=[])))))
    assert wrap(dfile,template,nfile,tmp_path/'wrapped.json')['outputs']==1
    native['parent_base']['left_weights']=[0];nfile.write_text(json.dumps(native))
    with pytest.raises(ValueError):wrap(dfile,template,nfile,tmp_path/'bad.json')
