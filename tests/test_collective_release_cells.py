from scripts.mine_collective_release_cells import mine,CENTRAL5
from scripts.verify_scalar_zero_face_exclusion import integer_energy


def test_majority_release_cell_is_detected_on_existing_coordinates():
    selected=[];released=[]
    for word in range(128):
        local=word&15;expected=int(sum((local>>i)&1 for i in range(3))>=2)
        if ((local>>3)&1)==expected or local in (7,8):selected.append(word)
        if local in (7,8):released.append(word)
    result=mine(selected,7,released)
    found=[c for c in result['matching_release_cells'] if c['kind']=='signed_MAJ3_output'
        and c['axes']==(0,1,2,3) and c['flips']==(0,0,0,0)]
    assert len(found)==1 and found[0]['common_release_energy']==3
    q=found[0]['coefficients']
    assert all(integer_energy(q,w,7)==3 for w in released)
    assert all(integer_energy(q,w,7)==0 for w in selected if w not in released)


def test_central_five_root_squeeze_cell_is_globally_nonnegative():
    for word in range(32):
        count=word.bit_count();energy=integer_energy(CENTRAL5,word,5)
        assert energy==(count-2)*(count-3)//2 and energy>=0


def test_two_release_cells_cannot_drop_their_shared_state_without_care_constraints():
    """Exact obstruction ONLY to preserving the complete projected relation.

    T1=A+t and T2=B+t must each be 0 or 1. Eliminating t leaves
    86 permitted seven-bit words. One forbidden word has its complete
    quadratic feature row in the span of seven permitted rows, so no
    quadratic can vanish on all permitted words and penalize every other
    word. This does not exclude context-specific elimination in a leaf.
    """
    from itertools import combinations

    def permitted(word):
        x, y, z, u, a, b, v = [(word >> i) & 1 for i in range(7)]
        A = x - y + z - u
        B = a + b - y - v
        return any(A + t in (0, 1) and B + t in (0, 1) for t in (0, 1))

    def feature_row(word):
        bits = [(word >> i) & 1 for i in range(7)]
        return (*bits, *(bits[i] * bits[j] for i, j in combinations(range(7), 2)), 1)

    assert sum(permitted(word) for word in range(128)) == 86
    forbidden_word = 5
    certificate = ((0, -1), (1, 1), (4, 1), (8, 1), (9, -1), (12, -1), (13, 1))
    assert not permitted(forbidden_word)
    assert all(permitted(word) for word, _ in certificate)
    assert feature_row(forbidden_word) == tuple(
        sum(multiplier * feature_row(word)[i] for word, multiplier in certificate)
        for i in range(29)
    )
