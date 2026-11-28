import numpy as np
from scripts.diagnose_quadratic_zero_face import analyze,cut_rows
from scripts.search_positive_zero_face_release import exact_positive_vector,quadratic_direction
from scripts.polish_streaming_fixed_leaf import features
from scripts.verify_positive_zero_face_release import verify


def test_positive_chart_vectors_must_be_exact_and_not_just_numerically_small():
    N=np.asarray([[1,-1,1,-1]])
    assert exact_positive_vector([.5,.5,0,0],N)==(1,1,0,0)
    assert exact_positive_vector([1,0,0,0],N) is None
    assert exact_positive_vector([-1,-1,0,0],N) is None
    assert exact_positive_vector([0,0,0,0],N) is None


def test_recovered_native_direction_changes_only_the_claimed_old_zero_pairs():
    import copy
    import pytest
    selected=list(range(16));face=analyze(selected,4);pairs,_bits,C=cut_rows(selected,4)
    N=np.asarray(face['integer_row_relations']);feature=2;values=tuple(map(int,C[:,feature]))
    assert not np.any(N@np.asarray(values))
    direction=quadratic_direction(selected,4,values);_,F=features(selected,4)
    q=np.asarray(direction['coefficients']);energy=F@q
    assert np.all(energy>=0) and sum(energy!=0)==2*sum(bool(v) for v in values)
    assert direction['globally_nonnegative_or_new_QUBO_NOT_claimed']
    face['selected_zero_words']=selected
    data=dict(best_positive_chart_vector=values,best_support=sum(bool(v) for v in values),
        native_quadratic_direction=direction,released_antipodal_pair_words=[pairs[i] for i,v in enumerate(values) if v])
    assert verify(data,dict(zero_face=face))['full_cube_soundness_NOT_established']
    wrong=copy.deepcopy(data);wrong['native_quadratic_direction']['coefficients']=list(q)
    wrong['native_quadratic_direction']['coefficients'][0]=int(q[0])+1
    with pytest.raises(ValueError):verify(wrong,dict(zero_face=face))
