import numpy as np
from scripts.compile_shared_ternary243_leaf import preferred_shared,best_gauge
from scripts.polish_shared_semantic_core import projected_geometry,embed_core


def test_universal_projection_covers_every_full_assignment():
    source=best_gauge(preferred_shared());g=projected_geometry(source)
    assert len(g['active'])==12
    assert np.all(g['threshold'][g['projection']]>=g['full_invalid'])
    energy=g['matrix']@np.asarray(g['coefficients'])
    assert not energy[g['zeros']].any()
    assert np.all(energy>=g['threshold'])


def test_embedding_known_core_restores_identical_full_polynomial():
    source=best_gauge(preferred_shared());g=projected_geometry(source)
    result=embed_core(source,g['active'],g['coefficients'])
    assert tuple(result['coefficients'])==tuple(source['coefficients'])
    assert result['verification']['unit_pairs']==162
    assert result['verification']['all_zero_words']==source['verification']['all_zero_words']
