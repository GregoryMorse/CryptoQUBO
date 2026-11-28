from pathlib import Path
import pytest
import numpy as np
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import side_residues,thresholds
from scripts.regularize_modular_catalog_coefficients import chosen_semantic_zeros
from scripts.search_modular_transversal_pivots import replacement_chart
from scripts.diagnose_complement_zero_redundancy import forced_removed_zeros,replay_forcing,exact_determinant,census,replay_census


@pytest.mark.parametrize('modulus',[53,71,79])
def test_every_old_single_release_is_exactly_redundant_but_pair_removal_is_not(modulus):
    root=Path(__file__).resolve().parents[1]
    e=load_modular_cache(root/'research_results/compact_campaign_20261001/round578/published_main_catalog.json')[modulus,1,False]
    n=e[0]+e[1];mask=(1<<n)-1;L,R=side_residues(e[2],modulus),side_residues(e[3],modulus)
    selected=chosen_semantic_zeros(e,L,R)
    for word in selected:
        proof=forced_removed_zeros(selected,n,(word,))
        assert proof['forced_removed_zeros']==(word,)
        assert replay_forcing(selected,proof)['forced_zero_words']==(word,)
    word=selected[0];pair=forced_removed_zeros(selected,n,(word,mask^word))
    assert pair['forced_removed_zeros']==()
    assert replay_forcing(selected,pair)['forced_zero_words']==()
    corrupt=dict(proof,integer_determinant=proof['integer_determinant']+1)
    with pytest.raises(ValueError):replay_forcing(selected,corrupt)


def test_pair_replacement_covers_both_negated_residues_with_no_extra_variable():
    e=load_modular_cache()[5,1,False];n=e[0]+e[1];L,R=side_residues(e[2],5),side_residues(e[3],5)
    old=chosen_semantic_zeros(e,L,R);labels=tuple(int(L[w&((1<<e[0])-1)]) for w in old)
    word=old[0];label=labels[0]
    chart,changed=replacement_chart(old,labels,5,label,word,n,paired=True)
    assert len(changed)==2 and len(chart)==4 and not np.any(thresholds(chart,L,R,e[0],5,1))
    assert chart[changed[1]]==((1<<n)-1)^word


def test_fraction_free_determinant_handles_row_swaps_and_singular_controls():
    assert exact_determinant([[0,1],[1,0]])==-1
    assert exact_determinant([[1,1],[1,1]])==0


def test_frozen_census_cannot_skip_or_corrupt_a_claimed_single_release(tmp_path):
    import copy
    root=Path(__file__).resolve().parents[1]
    cache=root/'research_results/compact_campaign_20261001/round578/published_main_catalog.json'
    data=census(cache,[53],tmp_path/'census.json')
    assert replay_census(data,cache)['exact_single_release_obstructions_replayed']==52
    bad=copy.deepcopy(data);bad['records'][0]['proofs'].pop()
    with pytest.raises(ValueError):replay_census(bad,cache)
    bad=copy.deepcopy(data);bad['records'][0]['proofs'][0]['integer_determinant']+=1
    with pytest.raises(ValueError):replay_census(bad,cache)
