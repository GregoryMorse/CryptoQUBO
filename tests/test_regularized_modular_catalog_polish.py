import pytest
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from scripts.polish_streaming_fixed_leaf import side_residues,separate
from scripts.regularize_modular_catalog_coefficients import chosen_semantic_zeros,run


def test_one_zero_per_semantic_fiber_is_selected_without_requiring_all_redundant_words():
    entry=load_modular_cache()[3,1,False];left=side_residues(entry[2],3);right=side_residues(entry[3],3)
    selected=chosen_semantic_zeros(entry,left,right)
    assert len(selected)==2 and len(entry[5])>=len(selected)
    assert {(int(left[w&((1<<entry[0])-1)]),int(right[w>>entry[0]])) for w in selected}=={(1,1),(2,2)}


def test_native_small_fixed_leaf_regularization_never_loses_integer_fullcube_or_semantic_coverage(tmp_path):
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.start();env.dispose()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    d=run(DEFAULT_MODULAR_CACHE,5,tmp_path/'small.json',seconds=10)
    bad,audit=separate(d['coefficients'],side_residues(d['left_basis'],5),side_residues(d['right_basis'],5),5,1,exact=True)
    assert not bad and audit['status']=='verified' and audit['covered_semantics']==4
    assert d['best_score']<=d['baseline_score']
