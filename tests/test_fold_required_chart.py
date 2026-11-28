from itertools import product
from scripts.fold_required_chart import fold_required_chart
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def energy(q,bits):
    n=len(bits);out=q[-1]+sum(v*b for v,b in zip(q[:n],bits));at=n
    for i in range(n):
        for j in range(i+1,n):out+=q[at]*bits[i]*bits[j];at+=1
    return out


def test_literal_fold_preserves_polynomial_and_decoders_on_the_entire_restricted_cube():
    case=dict(width=4,modulus=8,left_offset=0,right_offset=1,left_weights=(2,1,3,2),
              right_weights=(0,0,0,1),selected=(4,2,12,10))
    child=fold_required_chart(case);aliases=child['state_chart_folding']['aliases']
    assert child['width']==2 and child['left_offset']==3
    assert child['left_weights']==(6,2) and child['right_weights']==(0,1)
    q=tuple(range(-5,6));new=restrict_coefficients(q,aliases,2)
    for bits in product((0,1),repeat=2):
        old=tuple(base+(sign*bits[j] if j is not None else 0) for j,base,sign in aliases)
        assert energy(q,old)==energy(new,bits)
        for side in ('left','right'):
            before=(case[side+'_offset']+sum(v*b for v,b in zip(case[side+'_weights'],old))) % 8
            after=(child[side+'_offset']+sum(v*b for v,b in zip(child[side+'_weights'],bits))) % 8
            assert before==after


def test_cancelling_equal_columns_are_not_merged_into_a_hidden_auxiliary():
    case=dict(width=2,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4),
              right_weights=(0,0),selected=(0,3))
    child=fold_required_chart(case)
    assert child['width']==2 and child['left_weights']==(4,4)
    assert child['state_chart_folding']['decoder_absent_merges_skipped']==((0,1),)


def test_constant_one_moves_into_offset_without_an_emitted_constant_variable():
    case=dict(width=2,modulus=8,left_offset=1,right_offset=1,left_weights=(2,2),
              right_weights=(0,2),selected=(1,3))
    child=fold_required_chart(case)
    assert child['width']==1 and child['left_offset']==3 and child['right_offset']==1
    assert child['selected']==(0,1)
