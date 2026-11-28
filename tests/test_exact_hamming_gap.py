from itertools import combinations
from scripts.probe_exact_hamming_global_gap import flip_energies
from scripts.profile_conditional_parent_ratio import evaluate


def test_quadratic_three_flip_identity_is_exact():
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0);zeros=[0,3]
    for q in(P,Q):
        for radius in(1,2,3):
            for axes in combinations(range(3),radius):
                energy=flip_energies(q,3,zeros,axes)
                for i,zero in enumerate(zeros):
                    word=zero
                    for axis in axes:word^=1<<axis
                    assert energy[i]==evaluate(q,word,3)
