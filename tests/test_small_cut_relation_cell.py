from itertools import combinations
import numpy as np
from sat_qubo.modular_qubo import qubo_energy
from scripts.search_local_cut_relation_cell import low_weight_words,cut_features,cut_to_qubo


def test_low_weight_words_contain_a_minimizer_for_every_small_supported_zero_field_cut():
    n=9;edges=tuple(combinations(range(n),2));rng=np.random.default_rng(732)
    for ports in ((0,2,4,6,8),(0,1,2,3,4,6,8)):
        weights=tuple(int(rng.integers(-3,4)) if i in ports and j in ports else 0 for i,j in edges)
        complete=cut_features(range(1<<n),n)@np.asarray(weights)
        small=cut_features(low_weight_words(n,len(ports)//2),n)@np.asarray(weights)
        assert complete.min()==small.min()


def test_cut_energy_conversion_is_exact_on_every_local_assignment():
    weights=(2,-1,3,0,-2,1);q=cut_to_qubo(weights,4)
    values=cut_features(range(16),4)@np.asarray(weights)
    for word,value in enumerate(values):assert qubo_energy(q,tuple(word>>i&1 for i in range(4)))==value
