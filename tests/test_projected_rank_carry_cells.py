from itertools import combinations
import pytest
from scripts.synthesize_projected_rank_carry_cells import (
    factor_alternating,parity_preserving_projection,transform_parity,parity_value,replay_negative)
from scripts.probe_carry_quadratic_rank import wedge,matrix_rows,rank


def test_alternating_factorization_and_transferred_products_replay_all_small_words():
    for n in range(2,8):
        code=0
        for i,j in combinations(range(n),2):
            if (i+j)%3:code^=wedge(1<<i,1<<j,n)
        for seed in range(3):
            factors=factor_alternating(matrix_rows(code,n),seed);check=0
            for a,b in factors:check^=wedge(a,b,n)
            assert check==code and len(factors)*2==rank(matrix_rows(code,n))


def test_all15_four_bit_quotients_preserve_carry_parity_and_have_expected_kernel():
    kernels=[h for h in range(1,32)if h.bit_count()%2==0]
    assert len(kernels)==15
    for h in kernels:
        values=[parity_preserving_projection(v,h)for v in range(32)]
        assert len(set(values))==16
        assert all(values[v]==values[v^h]and (values[v].bit_count()^v.bit_count())%2==0 for v in range(32))
    with pytest.raises(ValueError):parity_preserving_projection(0,1)


def test_integer_affine_transfer_keeps_constants_and_promoted_input():
    expressions=((1,(-1,0)),(-1,(2,1)))
    for oldmask in range(8):
        form=transform_parity(oldmask,expressions)
        for word in range(8):
            bits=tuple(word>>i&1 for i in range(3))
            old=[c+sum(a*b for a,b in zip(row,bits))for c,row in expressions]+[bits[2]]
            assert parity_value(form,word)==sum(v for i,v in enumerate(old)if oldmask>>i&1)%2


def test_collective_teacher_exclusion_replays_a_real_quadratic_cube_not_numeric_status():
    c=1<<26
    data=dict(format='cryptoqubo.projected-rank-carry-proposals.v1',inputs=26,outputs=4,
        input_words=[0,3,1,2],variants=[dict(output_codes=[0,0,1,1])])
    report=dict(source_sha256='actual-digest',case_index=0,exact_infeasibility=dict(positive_rhs=4,
        inequality_word_weights=[(w,1)for w in (1,2,c,3+c)],
        zero_word_weights=[(w,-1)for w in (0,3,1+c,2+c)]))
    assert replay_negative(report,data,'actual-digest')['all_quadratic_moments_zero']
    with pytest.raises(ValueError,match='digest'):replay_negative(report,data,'changed')
    report['exact_infeasibility']['positive_rhs']=3
    with pytest.raises(ValueError,match='strict gap'):replay_negative(report,data,'actual-digest')
