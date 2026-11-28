import json
from pathlib import Path

import numpy as np

from scripts.probe_square_chart_exchanges import (exchange_table, neighborhood_changes,
    audit_modular_candidate)


def test_exchange_chart_and_domains_are_derived_from_integer_verified_source():
    source = json.loads((Path(__file__).resolve().parents[1] /
        'research_results/compact_campaign_20261001/round14/square29_fixed_chart_polished.json').read_text())
    matrix,margins,groups,selected,exchanges = exchange_table(source)
    assert len(groups) == len(selected) == 29
    assert len(matrix) == 8192
    energies = matrix.astype(np.int64) @ np.asarray(source['coefficients'],dtype=np.int64)
    assert np.all(energies[list(selected)] == 0)
    assert np.all(energies >= margins)
    assert exchanges
    assert len(exchanges) == sum(len(group)-1 for group in groups)
    for distance,energy,group,word in exchanges:
        assert word in groups[group]
        assert word != selected[group]
        assert distance == (word^selected[group]).bit_count()
        assert energy == energies[word]


def test_product_chart_exchange_and_complement_pairs_preserve_semantic_groups():
    source = json.loads((Path(__file__).resolve().parents[1] /
        'research_results/compact_campaign_20261001/round1/prime43_global.json').read_text())
    matrix,margins,groups,selected,exchanges = exchange_table(source)
    assert len(groups) == 42
    assert len(matrix) == 16384
    paired = neighborhood_changes(source,groups,selected,exchanges,True)
    assert paired
    mask = len(matrix)-1
    for _distance,_energy,changes in paired:
        changed = list(selected)
        for group,word in changes:
            assert word in groups[group]
            changed[group] = word
        for group,word in changes:
            assert mask^word in changed
    assert np.all(matrix.astype(np.int64) @ np.asarray(source['coefficients'],dtype=np.int64) >= margins)


def test_nonzero_affine_offset_is_rejected_not_silently_dropped():
    import pytest
    source = json.loads((Path(__file__).resolve().parents[1] /
        'research_results/compact_campaign_20261001/round1/prime43_global.json').read_text())
    source['left_offset'] = 1
    with pytest.raises(ValueError,match='must not be discarded'):
        exchange_table(source)


def test_eighteen_coordinate_lane_is_opt_in_and_integer_verified():
    import pytest
    source = json.loads((Path(__file__).resolve().parents[1] /
        'research_results/compact_campaign_20261001/round1/prime59_global.json').read_text())
    with pytest.raises(ValueError,match='compact SAT'):
        audit_modular_candidate(source)
    audit = audit_modular_candidate(source,18)
    assert audit['status'] == 'verified' and audit['covered_semantics'] == 58
    corrupt = dict(source,coefficients=[0]*len(source['coefficients']))
    with pytest.raises(ValueError,match='integer modular audit failed'):
        audit_modular_candidate(corrupt,18)
