"""Both virtual factors:explicit parity-helper reuse plus anchored MAJ cells."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.parity_factor_network import best_exchange
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output):
    if output.exists():
        raise ValueError('fresh actual-source parity-factor checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 9
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allnine native sequential/helper/reuse/constant controls required')
    started = time.monotonic(); state = load_source(modulus); n = state['n']
    report = dict(status='current_parity_factor_network_running', source_catalog_sha256=EXPECTED,
        modulus=modulus, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), parent_variables=n,
        complete_parent_rows=len(state['B']), current_states=len(state['old']),
        verified_free_readouts=len(state['wires']), source_files_sha256=state['source_hashes'],
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    result = best_exchange(state['B'], state['old'], [w['form'] for w in state['wires']],
                           teacher_forms=state['payload']['forms'], seconds=95)
    report['result'] = result
    if result['best'] is not None:
        best = result['best']; axis = n+best['physical_output_cost']; blocks = best['network']['blocks'][:]
        for index, form in enumerate(state['payload']['forms']):
            if index not in best['selected']:
                blocks.append(dict(form=[*form, *([0]*(axis-n))], weights=[2], decoder_mask=[1],
                                   role='retained_old_count'))
                axis += 1
        phase = [v ^ (best['affine_phase_word'] >> i & 1) for i, v in enumerate(state['payload']['phase'])]
        report.update(status='FULL_CARE_parity_factor_gain_NEEDS_masked_portable_certificate',
            predicted_variables=axis+1, predicted_auxiliary_bits=best['genuine_auxiliary_outputs'],
            sequential_blocks=blocks, affine_high_lift_phase=phase,
            helper_bits_MUST_NOT_be_relabelled_as_radix_variables=True)
    else:
        report['status'] = result['status']
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('PARITY_FACTOR', modulus, report['status'], 'subsets', result['old_subsets_processed'],
          'gain', result['best_variable_gain'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output.resolve())
