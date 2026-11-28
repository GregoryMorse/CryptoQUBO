from itertools import product
import numpy as np
import pytest
from scripts.prepare_multi_context_signature import descriptor,project
from compiler.count_face_quotient import feature_row
from scripts.probe_universal_count_faces import universal_features
from scripts.probe_joint_faces_incremental import inequality_residuals


@pytest.mark.parametrize('retained',[(33,34),(33,36),(34,36),(33,34,36)])
def test_joint_signature_preserves_parity_and_context_for_every_tail_word(retained):
    s=descriptor(retained);t=len(retained);labels=set()
    base=[i for i in range(41)if i not in range(30,38)]
    for word in range(256):
        original=word<<30;mapped=project(original,base,s);label=mapped>>33;labels.add(label)
        assert label&((1<<t)-1)==sum((original>>i&1)<<j for j,i in enumerate(retained))
        assert label>>t==sum(original>>i&1 for i in s['counted_native_axes'])
        assert ((label&((1<<t)-1)).bit_count()+(label>>t))%2==word.bit_count()%2
    assert labels==set(range(s['maximum_label']+1))


@pytest.mark.parametrize('retained',[(33,34),(33,34,36)])
def test_multi_context_scalar_and_vector_features_agree(retained):
    s=descriptor(retained);maximum=s['maximum_label']
    words=[(label<<33)|prefix for label in range(maximum+1)for prefix in(0,1,(1<<32)|17)]
    assert np.array_equal(universal_features(words,33,maximum),
                          np.asarray([feature_row(w,33,maximum)for w in words]))


@pytest.mark.parametrize('retained',[(34,33),(33,33),(29,34),(33,),tuple(range(30,34))])
def test_bad_context_selections_rejected(retained):
    with pytest.raises(ValueError):descriptor(retained)


def test_chunked_full_constraint_separation_matches_dense_matrix():
    rng=np.random.default_rng(23);F=rng.integers(-1,2,size=(25,9),dtype=np.int8)
    h=rng.integers(0,2,size=25);point=rng.normal(size=9)
    assert np.allclose(inequality_residuals(F,h,point,chunk=3),h-F@point)
