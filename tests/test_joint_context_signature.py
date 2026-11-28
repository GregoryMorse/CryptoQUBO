import numpy as np
from scripts.prepare_joint_context_signature import signature_word
from scripts.probe_universal_count_faces import universal_features
from compiler.count_face_quotient import feature_row


def test_joint_signature_distinguishes_contexts_with_the_same_total_count():
    # base0, context1, counted2..8. Both have total popcount1, but different b.
    assert signature_word(1<<1,[0],1,list(range(2,9)))!=signature_word(1<<2,[0],1,list(range(2,9)))
    for word in range(1<<9):
        mapped=signature_word(word,[0],1,list(range(2,9)))
        label=mapped>>1
        assert ((label&1)+((label>>1)&1))%2==sum(word>>i&1 for i in range(1,9))%2


def test_joint_categorical_features_match_scalar_moments():
    words=list(range(1<<7))
    assert np.array_equal(universal_features(words,3,15),np.asarray([feature_row(w,3,15)for w in words]))
