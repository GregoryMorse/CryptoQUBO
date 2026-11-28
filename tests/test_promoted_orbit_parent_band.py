from copy import deepcopy
import json
from pathlib import Path
import pytest

from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry

SOURCES=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round464_parent_sources.json'


@pytest.mark.parametrize('modulus',(1024,2048))
def test_frozen_parents_are_checked_from_complete_core_and_all_orbit_zeros(modulus):
    source=next(s for s in json.loads(SOURCES.read_text())['sources'] if s['modulus']==modulus)
    core=audited_active_core(source);audit=core['independent_active_cube_audit']
    assert audit['assignments']==1 << core['width'] and audit['integer_arithmetic']
    assert audit['complete_source_unit_pairs_by_exact_orbit']==modulus//2
    assert audit['source_free_terms_coefficientwise_verified']
    g=promoted_geometry(core)
    assert len(g['words'])==2*len(core['selected'])
    assert g['derivative_identity_verified_on_all_parent_prefixes']


def test_source_false_decode_or_missing_high_subgroup_is_not_trusted():
    original=json.loads(SOURCES.read_text())['sources'][0]
    source=deepcopy(original);source['right_offset']+=1
    with pytest.raises(ValueError):audited_active_core(source)
    source=deepcopy(original);source['right_weights'][-1]=0
    with pytest.raises(ValueError):audited_active_core(source)
