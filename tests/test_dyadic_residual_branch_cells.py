import numpy as np
import pytest
from scripts.probe_dyadic_residual_branch_cells import branch_case, repair_and_audit
from sat_qubo.modular_cache import _zero_auxiliary_vector


@pytest.mark.parametrize('kind,rows,variables', [('easy',8,5),('hard_c1',8,5),('hard_c0',32,8)])
def test_branch_identities_and_exact_domains(kind,rows,variables):
    case = branch_case(kind)
    assert case['rows'] == rows and case['n'] == variables
    from scripts.polish_streaming_fixed_leaf import features
    words = np.arange(1<<variables,dtype=np.uint64)
    _,matrix = features(words,variables)
    energy = matrix @ np.asarray(case['domain'])
    assert np.all(energy >= 0)
    assert np.array_equal(energy == 0,
        np.isin(words & ((1<<case['d'])-1),case['base_words']))


def test_generic_branch_repair_accepts_counter_and_rejects_tamper():
    case = branch_case('easy'); n=5
    # (a+b+c-S-2C)^2, exact nonnegative full-adder energy.
    weights=(1,1,1,-1,-2)
    q=tuple(_zero_auxiliary_vector(0,[w*w for w in weights],
        {(i,j):2*weights[i]*weights[j] for i in range(n) for j in range(i+1,n)}))
    case['selection'] = case['parents'].sum(axis=1)//2
    audit=repair_and_audit(case,q)
    assert audit['covered_parent_rows']==8 and audit['invalid_gap']==1
    with pytest.raises(ValueError):
        repair_and_audit(case,tuple([0]*len(q)))


def test_all_structured_global_carry_fields_are_distinct_and_semantically_valid():
    from scripts.join_dyadic_branch_carriers import carrier_fields
    from scripts.search_functional_two_state_parity import finite_case
    case=finite_case('first_bit');fields=list(carrier_fields())
    assert len(fields)==512 and len({c.tobytes() for _,c in fields})==512
    nodes=(*range(8),*range(11,22))
    for _,carrier in fields:
        assert carrier[0]==0 and np.all((carrier==0)|(carrier==1))
        local=np.column_stack((case['parents'],case['labels'],carrier))
        bits=np.zeros((len(local),22),dtype=np.int64);bits[:,nodes]=local
        left=(1+bits@np.asarray(case['left']))%4096
        right=(1+bits@np.asarray(case['right']))%4096
        assert np.all(left*right%4096==1)
