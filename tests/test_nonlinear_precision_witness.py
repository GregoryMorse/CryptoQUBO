import hashlib
import numpy as np
import pytest

from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from scripts.verify_nonlinear_precision_enrichment import precision_statistics,verify_upgrade


def test_independent_literal_parities_verify_majority_precision_gain_and_all_counts():
    bits=(np.arange(8)[:,None]>>np.arange(3))&1;h=(bits.sum(axis=1)>=2).astype(np.int64)
    result=precision_statistics(bits,h,8)
    assert result['old_functions_with_strictly_improved_precision']>=1
    assert sum(result['new_truth_minimum_scale_counts'].values())==8
    assert sum(result['all_minimum_scale_counts'].values())==15
    B=np.column_stack((np.ones(8,dtype=np.int64),bits));E=np.column_stack((B,h))
    old=compile_full_rank_power_two_quotient(B.tolist(),8);new=compile_full_rank_power_two_quotient(E.tolist(),8)
    truth=np.bitwise_xor.reduce(bits,axis=1).astype(np.int8)
    proof=dict(old_scale=4,new_scale=1,coefficients=[0,1,1,1,6],truth_sha256=hashlib.sha256(truth.tobytes()).hexdigest())
    assert verify_upgrade(B,E,old,new,proof,8)
    proof['new_scale']=2
    with pytest.raises(ValueError,match='not Boolean'):verify_upgrade(B,E,old,new,proof,8)
