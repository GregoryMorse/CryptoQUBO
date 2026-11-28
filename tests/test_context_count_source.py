import pytest
import numpy as np
from scripts.prepare_context_count_source import retired_group
from compiler.count_face_quotient import feature_row
from scripts.probe_universal_count_faces import universal_features


def test_context_keeps_the_named_state_not_a_coordinate_index_in_the_new_chart():
    assert retired_group(range(30,38),[34])==(30,31,32,33,35,36,37)
    assert retired_group(range(30,38),[33,34,36])==(30,31,32,35,37)


@pytest.mark.parametrize('retained',[[34,34],[29],[],[30,31,32,33]])
def test_context_selection_cannot_drop_or_duplicate_unknown_states(retained):
    with pytest.raises(ValueError):retired_group(range(30,38),retained)


@pytest.mark.parametrize('prefix,maximum',[(34,7),(35,6),(36,5)])
def test_scalar_context_features_match_vector_features_without_enumerating_the_cube(prefix,maximum):
    words=[((c<<prefix)|((1<<j)if j<prefix else 0))for c in range(maximum+1)for j in(0,1,prefix-1,prefix)]
    assert np.array_equal(universal_features(words,prefix,maximum),
                          np.asarray([feature_row(w,prefix,maximum)for w in words]))
