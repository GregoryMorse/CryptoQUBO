import numpy as np
import pytest
from compiler.count_face_quotient import feature_row,verify_certificate,certify_free_orbit_validity
from compiler.decoder_parity_quotient import decode
from scripts.probe_universal_count_faces import universal_features,exact_dual


@pytest.mark.parametrize('maximum',[7,8])
def test_vectorized_count_faces_match_independent_scalar_features(maximum):
    words=list(range((maximum+1)<<3))
    actual=universal_features(words,3,maximum)
    assert np.array_equal(actual,np.asarray([feature_row(w,3,maximum)for w in words]))


def test_any_count_only_coordinate_quadratic_has_universal_face_representation():
    # A deliberately nonlinear, four-coordinate code of all eight counts.
    code=[0,3,9,14,6,11,13,4]
    def energy(word):
        x=[word>>i&1 for i in range(3)];z=[code[word>>3]>>i&1 for i in range(4)]
        return 7+2*x[0]-x[1]+3*x[0]*x[2]+z[0]-2*z[1]*z[3]+4*x[1]*z[2]-x[2]*z[3]
    faces=[]
    for c in range(8):
        constant=energy(c<<3)
        linear=[energy((c<<3)|(1<<i))-constant for i in range(3)]
        faces.append((constant,linear))
    base=[*faces[0][1],0,3,0,faces[0][0]]
    coefficients=base[:]
    for constant,linear in faces[1:]:
        coefficients.extend([a-b for a,b in zip(linear,faces[0][1])]+[constant-faces[0][0]])
    for word in range(64):assert sum(a*b for a,b in zip(feature_row(word,3),coefficients))==energy(word)


def test_exact_face_obstruction_replays_all_moments_and_arithmetic_labels():
    decoder=dict(modulus=4,left_offset=1,right_offset=1,
        left_weights=[2,2,2,0,0],right_weights=[0]*5)
    proof=dict(inequality_word_weights=[(w,1)for w in(1,2,4,7)],
               zero_word_weights=[(w,-1)for w in(0,3,5,6)])
    verdict=verify_certificate(proof,decoder,2,[0,3,5,6])
    assert verdict['positive_rhs']==4 and verdict['universal_moments_cancel_exactly']
    bad=dict(proof,zero_word_weights=[(0,-2),*proof['zero_word_weights'][1:]])
    with pytest.raises(ValueError):verify_certificate(bad,decoder,2,[0,3,5,6])
    with pytest.raises(ValueError):verify_certificate(proof,dict(decoder,left_offset=3),2,[0,3,5,6])


def test_direct_exact_dual_does_not_require_a_full_zero_kernel():
    result=exact_dual(np.asarray([[1,0]]),np.asarray([[1,0]]),np.asarray([1]),
                      np.asarray([1.]),np.asarray([-1.]))
    assert result is not None and result[2]==[-1,1]


def test_free_mode_restriction_preserves_both_valid_and_invalid_labels_exactly():
    decoder=dict(modulus=128,target=1,left_offset=1,right_offset=1,
        left_weights=[2,16,32,64],right_weights=[2,112,96,64])
    assert certify_free_orbit_validity(decoder,1)['all_free_modes_have_identical_validity']
    for core in range(2):
        labels=[int((lambda pair:pair[0]*pair[1]%128==1)(decode(core|(h<<1),decoder)))for h in range(8)]
        assert len(set(labels))==1 and labels[0]==int(core==0)
    with pytest.raises(ValueError):
        certify_free_orbit_validity(dict(decoder,right_weights=[2,16,32,64]),1)
