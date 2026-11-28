"""Cost3 targeted circuit synthesis,following the exact free-pair exclusions."""
from pathlib import Path
import argparse
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_retirement_geometry import prepare
from compiler.short_parity_product_synthesis import encode, solve
from compiler.parity_factor_network import ParityPool, construct
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output):
    if output.exists():
        raise ValueError('fresh source-bound short circuit checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 10
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allten circuit/helper/geometry native controls required')
    started = time.monotonic(); state = load_source(modulus); n = state['n']
    forms = [w['form'] for w in state['wires']]
    masks = [sum((v & 1) << i for i, v in enumerate(f[1:])) for f in forms]
    geometry = prepare(state['B'], state['payload']['forms'])
    report = dict(status='current_short_parity_product_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_variables=n,
        complete_parent_rows=len(state['B']), source_files_sha256=state['source_hashes'],
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    encoded = encode(geometry['quadratic'], geometry['old'], n, masks)
    result = solve(encoded, seconds=25); report['result'] = result
    if result['witness'] is not None:
        witness = result['witness']; parities = []
        for indices in witness['root_indices']:
            value = 0
            for i in indices:
                value ^= masks[i]
            parities.append(value)
        pool = ParityPool(state['B'], forms)
        network = construct(pool, [(parities[0], parities[1], pool.zero_index)])
        remainder, phase = state['span'].reduce(network.pop('output_truth'))
        selected = sum(1 << i for i in witness['selected'])
        if remainder or phase >> (n+1) != selected or network['physical_output_cost'] > 3:
            raise ValueError('short circuit failed independent full-care identity/helper-cost replay')
        axis = n+network['physical_output_cost']; blocks = network['blocks'][:]
        for i, f in enumerate(state['payload']['forms']):
            if not selected >> i & 1:
                blocks.append(dict(form=[*f, *([0]*(axis-n))], weights=[2], decoder_mask=[1], role='retained_old_count'))
                axis += 1
        affine_phase = [v ^ (phase >> i & 1) for i, v in enumerate(state['payload']['phase'])]
        report.update(status='FULL_CARE_short_parity_product_gain_NEEDS_masked_portable_certificate',
            predicted_variables=axis+1, predicted_auxiliary_bits=network['genuine_auxiliary_outputs'],
            sequential_blocks=blocks, affine_high_lift_phase=affine_phase, network=network,
            all_helper_bits_honestly_charged=True)
    else:
        report['status'] = result['status']
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('SHORT_PARITY_PRODUCT', modulus, report['status'], 'vars', report.get('predicted_variables'), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output.resolve())
