from itertools import product
import copy
import json
from pathlib import Path
import numpy as np
import pytest
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
import scripts.census_dyadic_gate_extensions as gate_census
import scripts.profile_dyadic_enrichment_modules as profiles


def test_precision_profile_agrees_with_complete_small_dictionary():
    bits = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64)
    spec = dict(kind='majority3', axes=[0, 1, 2]); result = profiles.profile(bits, 8, spec)
    h = (bits.sum(axis=1) >= 2).astype(np.int64)
    _, metadata = scaled_Boolean_dyadic_family(np.column_stack((bits, h)), 8)
    assert result['precision_statistics']['all_minimum_scale_counts'] == metadata['minimum_scale_counts']
    assert result['old_functions_with_strictly_improved_precision'] >= 1


def test_profile_shard_has_exact_binding_and_rejects_changed_measurement(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path); monkeypatch.setattr(gate_census, 'ROOT', tmp_path)
    monkeypatch.setattr(profiles, 'ROOT', tmp_path)
    parent = dict(modulus=8, target=1, variables=3, auxiliary_bits=0, left_offset=1, right_offset=1,
        left_weights=[2, 4, 4], right_weights=[2, 4, 4], coefficients=[0]*7)
    # A JSON source fixture is test data, not a publication or catalog entry.
    (tmp_path / 'source.json').write_text(json.dumps(dict(source_parent=parent)))
    gate_census.run(Path('source.json'), Path('census.json'))
    report = profiles.run(Path('census.json'), Path('profiles.json'), shard=0, shards=1, seconds=10)
    assert report['independent_replay']['complete_within_declared_shard']
    bad = copy.deepcopy(report); bad['records'][0]['profile']['new_full_precision_functions'] += 1
    with pytest.raises(ValueError, match='profile changed'): profiles.replay(bad)
