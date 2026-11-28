"""Source-pinned sequential-cell search against the ACTUAL current leaf states."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.parity_majority_macros import best_exchange
from scripts.current_cell_source import load, add_wires, EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def load_source(modulus):
    state = load(modulus); n = state['n']
    physical = [[0]+[int(i == j) for j in range(n)] for i in range(n)]
    add_wires(state, physical, 'independently_replayed_physical_basis')
    bank = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    saved = json.loads(bank.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or saved['source_catalog_sha256'] != EXPECTED):
        raise ValueError('supplementary readout bank uses a different actual parent')
    add_wires(state, saved['result']['new_forms'], 'verified_round2152_count_readouts')
    state['source_hashes'][str(bank.relative_to(ROOT))] = sha(bank)
    anchors = ROOT/'research_results/compact_campaign_20261001/round2174/parent_carries.json'
    for case in json.loads(anchors.read_bytes())['cases']:
        if case['fingerprint'] == inverse_leaf_fingerprint(state['parent']):
            for factor in case['analysis'].get('factors', []):
                forms = factor.get('targeted_anchor', {}).get('input_forms')
                if forms is not None:
                    add_wires(state, forms, 'source_matched_targeted_anchor')
    state['source_hashes'][str(anchors.relative_to(ROOT))] = sha(anchors)
    return state


def run(modulus, output):
    if output.exists():
        raise ValueError('fresh sequential macro checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allsix native positive/negative/energy/helper/constant controls required')
    started = time.monotonic(); state = load_source(modulus); n = state['n']
    report = dict(status='current_sequential_parity_majority_running', source_catalog_sha256=EXPECTED,
        modulus=modulus, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), parent_variables=n,
        complete_parent_rows=len(state['B']), current_states=len(state['old']),
        verified_free_readouts=len(state['wires']), source_files_sha256=state['source_hashes'],
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    result = best_exchange(state['B'], state['old'],
                           [*[w['form'] for w in state['wires']], [0]*(n+1)], seconds=110)
    report['result'] = result
    if result['best'] is not None:
        best = result['best']; axis = n+best['physical_output_cost']
        blocks = best['macro']['blocks'][:]
        for index, form in enumerate(state['payload']['forms']):
            if index not in best['selected']:
                blocks.append(dict(form=[*form, *([0]*(axis-n))], weights=[2], decoder_mask=[1],
                                   role='retained_old_count'))
                axis += 1
        phase = [v ^ (best['affine_phase_word'] >> i & 1) for i, v in enumerate(state['payload']['phase'])]
        report.update(status='FULL_CARE_sequential_macro_gain_NEEDS_masked_portable_certificate',
            predicted_variables=axis+1, predicted_auxiliary_bits=best['genuine_auxiliary_outputs'],
            sequential_blocks=blocks, affine_high_lift_phase=phase,
            helper_bits_MUST_NOT_be_relabelled_as_radix_variables=True)
    else:
        report['status'] = result['status']
    report['seconds'] = time.monotonic()-started
    atomic_json(output, report)
    print('SEQUENTIAL_MACRO', modulus, report['status'], 'groups', result['groups_processed'],
          '/', result['difference_groups'], 'gain', result['best_variable_gain'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output.resolve())
