import json
from pathlib import Path
import numpy as np
import pytest
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_current_quarter_any import code_fibers,seeded_cuts
from scripts.search_counted_half_state_merges import quarter_code_fibers
from scripts.search_dyadic_sat_lp_any import selection_cnf
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.fixture(scope='module')
def base():
    root=Path(__file__).resolve().parents[1]
    source=json.loads((root/'research_results/compact_campaign_20261001/round557/current8192.json').read_text())['source']
    return audited_active_core(source)


@pytest.mark.parametrize('digits',[(1,1,1),(1,1,2),(1,2,2),(1,1,2,2)])
def test_generic_ANY_reproduces_every_old4096_local_fiber(base,digits):
    for phase in range(4):
        case,groups=code_fibers(base,digits,phase)
        old,expected=quarter_code_fibers(base,digits,affine_phase=phase)
        assert groups==expected and len(groups)==256
        assert not np.any(rows(case,tuple(w for g in groups for w in g))[2])
        assert case['width']==old['width'] and 'quarter_code' not in case


def test_existing_exact_cube_seeds_replay_for_actual_new8192_geometry():
    root=Path(__file__).resolve().parents[1]
    path=root/'research_results/compact_campaign_20261001/round589/three_digits.json'
    if not path.exists():pytest.skip('finite native scan artifact not available')
    data=json.loads(path.read_text());base=audited_active_core(data['source'])
    case,groups=code_fibers(base,(1,1,2),0);variables,_=selection_cnf(groups)
    cuts=seeded_cuts(case,groups,variables,[path],(1,1,2),0)
    assert cuts and all(c['proof']['independent_replay']['all_quadratic_moments_zero'] for c in cuts)
