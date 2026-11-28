"""Try costed one/two AND cells on the enlarged verified free-readout bank."""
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
from scripts.current_cell_source import load, add_wires, EXPECTED
from compiler.free_readout_and_cells import cells, form
from compiler.costed_cell_cosets import best_exchange
from compiler.bulk_free_readout_cells import best_exchange as bulk_exchange
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics


def run(modulus, output, *, bulk=False):
    if output.exists():
        raise ValueError('fresh source-bound AND exchange receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < (8 if bulk else 5)
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all exact costed-join/AND/bulk controls required')
    started = time.monotonic(); state = load(modulus); n = state['n']
    source = ROOT/f'research_results/compact_campaign_20261001/round2152/bank{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(state['leaf'])
            or saved['source_catalog_sha256'] != EXPECTED):
        raise ValueError('free-readout enrichment uses another actual source')
    add_wires(state, saved['result']['new_forms'], '2152_exact_new_readout')
    wires = state['wires']
    # Do not accept minterm labels detached from literal INTEGER readouts.
    for wire in wires:
        values = state['A'] @ np.asarray(wire['form'], dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('source free readout failed complete literal Boolean range')
    report = dict(status='free_readout_AND_exchange_running', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        readout_enrichment_sha256=sha(source), known_readouts=len(wires), all_parent_rows=len(state['B']),
        catalog_mutated=False, uniform_linear_compiler_proved=False, bulk_AND_MAJ=bulk,
        scope='All ANDs of two verified free affineBoolean readouts,WITH repetition; all single/pair output choices. Literal complements need not be separately searched for feasibility: their differences are free affine phases. Center2 counts admitted,not restricted to self-dual center3. Hardware ties not exhaustively optimized.')
    atomic_json(output, report)
    if bulk:
        report['scope'] = ('ALL one/two AND/MAJ cells over THIS verified free affineBoolean bank, '
            'all individual physical output costs1. Exact compressed quotient records,not hash keys. '
            'Repeated MAJs are dominated free readouts. Literal polarities quotiented only for feasibility. '
            'Not arbitrary circuits or all possible free readouts.')
        result = bulk_exchange((state['full'], *state['physical']), state['old'],
                               [w['truth'] for w in wires], seconds=120)
    else:
        result = best_exchange((state['full'], *state['physical']), state['old'],
                               cells(wires, n, state['full']))
    report['exchange'] = result
    if result['best'] is None:
        report['status'] = ('exact_no_variable_gain_in_THIS_free_readout_cell_single_pair_bank'
            if result['iterator_completed'] else 'bounded_AND_bank_unresolved_NOT_infeasibility')
    else:
        best = result['best']; forms = [f for j, f in enumerate(state['payload']['forms']) if j not in best['selected']]
        for cell in best['cells']:
            inputs = [wires[i]['form'] for i in cell['wire_indices']]
            forms.append([sum(p[j] for p in inputs) for j in range(n+1)])
        delta = [best['affine_phase_word'] >> j & 1 for j in range(n+1)]
        phase = [a ^ b for a, b in zip(state['payload']['phase'], delta)]
        raw = attach(state['parent'], construct(state['parent'], forms, phase))
        local = verify(state['parent'], raw)
        if raw['variables'] != state['leaf']['variables']-best['variable_gain']:
            raise ValueError('AND exchange physical-variable accounting changed')
        gauge, _score = zero_word_gauge_choice(raw, local['all_zero_words'])
        point = gauged_lift(raw, gauge); public = verify_shared_leaf_certificate(point)
        if public['all_zero_words'] != sorted(w ^ gauge for w in local['all_zero_words']):
            raise ValueError('public typed proof differs from independent raw count proof')
        point['metrics'] = metrics(point)
        report.update(status='PUBLIC_API_VERIFIED_free_readout_AND_variable_gain',
            point=point, public_verification=public, raw_general_count_forms=forms,
            raw_phase=phase, gauge=gauge,
            note='NO automatic publication. Compare against all protected catalog entries and preserve prior hardware-quality variants first.')
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('FREE_CELLS', modulus, report['status'], 'cells', result.get('cells_processed', result.get('cells_joined')),
          'gain', result['best_variable_gain'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True); p.add_argument('--bulk', action='store_true')
    a = p.parse_args(); run(a.modulus, a.output.resolve(), bulk=a.bulk)
