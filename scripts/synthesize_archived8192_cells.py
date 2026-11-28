"""LP-first finite synthesis of two five-input functions in the8192 chart.

The old28-variable LP energy is NOT promoted. Expand its25-bit core chart
correctly, recognize small constructive primitives, and target only the two
remaining five-input functions with an uncapped one-carry feasibility LP.
Any recovered technology cell is exhaustively integer-checked on128 rows.
"""
from pathlib import Path
import argparse
import itertools
import json
import hashlib
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import numpy as np
from compiler.mixed_majority_mux_recognition import recognize
from compiler.binary_fiber_cell_lp import search, context
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.derive_dyadic_quadratic_gate_lift import _column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_functional_two_state_parity import check_rows


def source_chart(path):
    data = json.loads(path.read_bytes()); parent = data['shared_leaf']
    if parent['variables'] != 28 or parent['modulus'] != 8192:
        raise ValueError('reviewed archived8192 core/whole interface required')
    core = restrict_coefficients(parent['coefficients'],
        tuple((i, 0, 1) if i < 25 else (None, 0, 0) for i in range(28)), 25)
    if list(core) != data['core_coefficients']:
        raise ValueError('archived core polynomial is not the whole-leaf restriction')
    # Verify that the last three axes really are absent from the energy.
    from sat_qubo.modular_cache import _zero_auxiliary_terms
    _, linear, pairs = _zero_auxiliary_terms(parent['coefficients'], 28)
    if any(linear[i] or any(v for (a, b), v in pairs.items() if i in (a, b)) for i in (25, 26, 27)):
        raise ValueError('claimed free high orbit affects the source energy')
    parent['verification'] = dict(all_zero_words=sorted(w | (high << 25)
        for w in data['native_audit']['all_zero_words'] for high in range(8)))
    return parent


def five_input_targets(source, recognized):
    zeros = source['verification']['all_zero_words']; mask = (1 << len(zeros)) - 1
    columns = {i: _column(w >> i & 1 for w in zeros) for i in range(source['variables'])}
    for op in recognized['operations']:
        if op['output'] in columns:
            continue
        if op['kind'] != 'majority':
            raise ValueError('unrecognized synthetic coordinate type')
        a, b, c = [columns[i] ^ (mask if op['phase'] >> j & 1 else 0) for j, i in enumerate(op['inputs'])]
        columns[op['output']] = (a & b) | (a & c) | (b & c)
    available = [i for i in recognized['input_axes'] if i not in recognized['free_high_axes']]
    available += [op['output'] for op in recognized['operations']]
    targets = []
    for output in recognized['unresolved_outputs']:
        found = None
        for width in (3, 4, 5):
            for inputs in itertools.combinations(available, width):
                table = []; care_rows = []
                for code in range(1 << width):
                    care = mask
                    for j, axis in enumerate(inputs):
                        care &= columns[axis] if code >> j & 1 else mask ^ columns[axis]
                    on = care & columns[output]
                    if not care or on not in (0, care):
                        break
                    table.append(int(bool(on))); care_rows.append(True)
                if len(table) == 1 << width:
                    found = dict(output=output, inputs=list(inputs), labels=table,
                        all_input_patterns_reached=True); break
            if found is not None:
                break
        if found is None:
            raise ValueError('remaining function has no recognized five-coordinate support')
        targets.append(found)
    return targets


def run(archive, output, seconds=90):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh immutable archived-cell synthesis report required')
    source = source_chart(archive); recognized = recognize(source)
    targets = five_input_targets(source, recognized)
    report = dict(status='finite_archived8192_cell_synthesis_in_progress',
        source_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        source_parent=source, recognition=recognized, targets=targets, results=[],
        public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        for target in targets:
            width = len(target['inputs'])
            parents = ((np.arange(1 << width)[:, None] >> np.arange(width)) & 1).astype(np.int64)
            labels = np.asarray(target['labels'], dtype=np.int64)
            hints = [parents[:, j] for j in range(width)]
            for triple in itertools.combinations(range(width), 3):
                hints.append((parents[:, triple].sum(axis=1) >= 2).astype(np.int64))
            result = search(parents, labels, env, seconds=seconds, maximum_lps=10000, hints=hints)
            found = result.get('functional_result')
            if found is not None and found.get('status') == 'integer_functional_sat':
                case, _, _, _ = context(parents, labels)
                if not check_rows(case, found['coefficients'], found['selection']):
                    raise AssertionError('recovered local technology cell failed exact exhaustive rows')
            report['results'].append(dict(target=target, search=result))
            atomic_json(output, report)
            print('CELL', target['output'], target['inputs'], result['status'],
                'queries', len(result['iterations']),
                'maxQ', max(map(abs, found['coefficients'])) if found and 'coefficients' in found else None, flush=True)
    report['status'] = 'finite_archived8192_cell_synthesis_complete'
    atomic_json(output, report)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, default=ROOT / 'research_results/compact_campaign_20261001/round743/proof40Q34.json')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=90)
    p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing affine-count and LP-cell controls required')
    run(a.archive, a.output, a.seconds)
