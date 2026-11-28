import numpy as np
from scripts.synthesize_native_zero_basis import nearby_words,near_energies,select_distinct_rows,hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate


def test_near_energy_gradient_and_word_enumerator_match_scalar_values():
    q=(1,-1,0,0,0,0,0);zeros=[0,3]
    words,invalid=nearby_words(zeros,3);energies=near_energies(q,3,zeros)
    assert words.shape==energies.shape==(6,2)
    for i in range(6):
        for j in range(2):
            assert energies[i,j]==evaluate(q,int(words[i,j]),3)
            assert invalid[i,j]==(int(words[i,j])not in zeros)


def test_real_near_energy_gradient_retains_fractional_coefficients():
    q=np.asarray([.5,-.5,0.,0.,0.,0.,0.]);zeros=[0,3]
    words,_=nearby_words(zeros,3);energies=near_energies(q,3,zeros)
    for i in range(6):
        for j in range(2):assert abs(energies[i,j]-evaluate(q,int(words[i,j]),3))<1e-12


def test_distinct_row_selection_does_not_hide_unconsumed_witnesses():
    known=set();seen=set();words=[10,11,12];rows=np.asarray([[1],[2],[3]])
    selected=select_distinct_rows(words,rows,known,seen,maximum=1)
    assert selected[0][0]==10 and known=={10} and seen=={(1,)}
    selected=select_distinct_rows(words,rows,known,seen,maximum=1)
    assert selected[0][0]==11 and known=={10,11} and 12 not in known


def test_radius_three_separation_finds_exact_far_zero_and_checks_positive_case():
    bad=(3,3,3,-3,-3,-3,0)
    word,complete,checks=hamming_counterexample(bad,3,[0],radius=3,seconds=1)
    assert word==7 and not complete and checks==1 and evaluate(bad,word,3)==0
    word,complete,checks=hamming_counterexample((1,1,1,0,0,0,0),3,[0],radius=3,seconds=1)
    assert word is None and complete and checks==1
