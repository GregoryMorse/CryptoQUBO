"""Bind the new119-count epoch and measure constructive count-only routes."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.variant_count_source import load, EXPECTED
from scripts.probe_characteristic_odd_triple import odd_mask
from compiler.characteristic_odd_triple import prepare
from compiler.one_new_count_geometry import geometry
from compiler.count_bank_coefficient_selection import prepare as prepare_selection
from compiler.count_mask_orbit import rank, orthogonal_mask_orbit, signed_count_compositions
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 7
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and all7exact orbit/composition/transfer controls required')
    started = time.monotonic()
    state = load()
    forms = [list(f['form']) for f in state['fields']]
    g = prepare(state['B'], state['carry'], forms, retained=4)
    prior_path = ROOT/'research_results/compact_campaign_20261001/round2332/frontier.json'
    prior = json.loads(prior_path.read_bytes())
    old_forms = prior['cases'][0]['result']['known_count_forms']
    old = geometry(state['B'], state['carry'], old_forms, 4, native_equations=True,
                   at_most=True, mask_mode='odd')
    if (g['q'] != old['q'] or g['wanted'] != old['wanted'] or set(g['old']) != set(old['old'])):
        raise ValueError('coefficient variants unexpectedly changed the previous geometric feasibility problem')
    pool = prepare_selection(state['B'], state['carry'], forms, state['parent']['coefficients'])
    counts = np.asarray(state['old_values'], dtype=np.int64).T
    codes = counts@np.asarray([1 << (2*i) for i in range(counts.shape[1])], dtype=np.int64)
    patterns = len(np.unique(codes))
    masks = [odd_mask(f) for f in state['payload']['forms']]
    mask_rank = rank(masks)
    orbit = orthogonal_mask_orbit(masks) if mask_rank == len(masks) else dict(
        status='dependent_mask_frame_NOT_assumed_independent', masks=[], frames=[])
    known_masks = {odd_mask(f['form']) for f in state['fields']}
    orbit['masks_not_in_known_bank'] = [m for m in orbit['masks'] if m not in known_masks]
    signed = signed_count_compositions(state['A'], state['payload']['forms'])
    atomic_json(output, dict(status='variant119_source_and_finite_constructive_routes_audited',
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        physical_parent_variables=state['n'], complete_parent_rows=len(state['B']), count_forms=len(forms),
        count_classes=len(g['forms']), Boolean_readouts=len(state['wires']), count_syndrome_rank=pool['rank'],
        minimum_count_states_IN_this_bank=pool['minimum_count_states'],
        old_and_new_geometric_class_sets_identical=True,
        prior_native_UNSAT_observations_NOT_upgraded_to_independent_proofs=True,
        joint_count_patterns=patterns, maximum_joint_count_patterns=4**len(masks),
        count_only_linear_range_obstruction_proved=patterns == 4**len(masks),
        count_only_obstruction_scope='IFfullquaternaryproduct:range3requiresL1(integerweights)<=1. Not nonlinear/cascaded counts or original-parent readout corrections.',
        current_count_masks=masks, current_mask_rank=mask_rank, orthogonal_orbit=orbit,
        signed_count_compositions=signed, catalog_mutated=False,
        uniform_linear_compiler_proved=False, seconds=time.monotonic()-started))
    print('VARIANT_SOURCE_AUDIT', len(forms), len(g['forms']), mask_rank,
          'orbit', len(orbit['frames']), 'new_masks', len(orbit['masks_not_in_known_bank']),
          'signed_cells', len(signed['records']), 'patterns', patterns, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
