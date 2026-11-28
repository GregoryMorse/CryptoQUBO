"""Costed nonlinear count-prefix reuse on the actual PRIMARY35 chart."""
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
from compiler.count_prefix_cell_cover import prepare, prepare_old_cells, search_prefix
from compiler.butterfly_rewriter import program_for
from compiler.zero_chart_dyadic_lift import chart
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, SHARED_CATALOG)


def run(output, *, only_prefix=None, remaining_forms=False):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound nonlinear-prefix checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 9
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all nonlinear prefix,negative,low-port,and compressed-cell controls required')
    started = time.monotonic(); parent = compile_shared_inverse_leaf(16384)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, _physical, carry = chart(parent); n = parent['variables']
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    base = ROOT/'research_results/compact_campaign_20261001'
    transport_path = base/'round2204/transport.json'; transported = json.loads(transport_path.read_bytes())
    derivative_path = base/'round2216/derivative.json'; derivative = json.loads(derivative_path.read_bytes())
    if (transported['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or derivative['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or transported['source_catalog_sha256'] != EXPECTED
            or derivative['source_catalog_sha256'] != EXPECTED):
        raise ValueError('source-bound transferred/semantic palette changed')
    counts = [row['form'] for row in transported['counts']['accepted']]
    wires = [row['form'] for row in transported['Boolean']['accepted']]
    wires += [v['integer_affine_form'] for v in derivative['canonical_digits'] if v['integer_affine_form'] is not None]
    wires += [[0]+[int(i == j) for j in range(n)] for i in range(n)]
    for atom in program_for(parent)['atoms']:
        if atom['kind'] == 'integer_root':
            form = [atom['form']['constant']]+[0]*n
            for i, value in atom['form']['terms']:
                form[i+1] += value
            wires.append(form)
    report = dict(status='costed_nonlinear_prefix_scout_running', parent_fingerprint=inverse_leaf_fingerprint(parent),
        source_catalog_sha256=EXPECTED, source_receipt_sha256=sha(transport_path),
        canonical_digit_receipt_sha256=sha(derivative_path), complete_parent_rows=len(B),
        records=[], best=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Selected representative count classes are tried as physical prefixes;explicit indices are recorded. '
              'ONE/TWO downstream AND/MAJ cells,at leastONE using its high/low output. '
              'Old-only plus new-cell pairs ARE included. Deeper chains and other count forms are NOT exhausted.')
    atomic_json(output, report)
    bank = prepare(B, carry, counts, wires)
    report.update(count_labels=len(bank['count_forms']), count_syndrome_rank=bank['count_rank'],
        verified_wire_forms=len(bank['wire_forms']), outside_parent_product_rank=bank['labels']['rank'],
        source_products_replayed=bank['labels']['products_replayed'], prefix_forms=[list(f) for f in bank['count_forms']])
    prefixes = list(bank['count_forms'])
    if remaining_forms:
        high_path = base/'round2208/high_bits.json'; high = json.loads(high_path.read_bytes())
        if high['parent_fingerprint'] != inverse_leaf_fingerprint(parent) or high['source_catalog_sha256'] != EXPECTED:
            raise ValueError('recovered literal count variants belong to another parent')
        canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
        already = {canonical(f) for f in prefixes}; candidates = [*counts,
            *[v['result']['form'] for v in high['records'] if v['result']['form'] is not None]]
        prefixes = list(dict.fromkeys(canonical(f) for f in candidates if canonical(f) not in already))
        report.update(high_bit_variants_sha256=sha(high_path), representative_forms_excluded=len(already),
                      literal_variants_NOT_assumed_equivalent_to_representatives=True)
    if only_prefix is not None and (type(only_prefix) is not int or not 0 <= only_prefix < len(prefixes)):
        raise ValueError('existing source-bound representative prefix index required')
    chosen = list(range(len(prefixes))) if only_prefix is None else [only_prefix]
    report['prefix_forms'] = [list(f) for f in prefixes]
    report['requested_prefix_indices'] = chosen
    prepare_old_cells(bank)
    atomic_json(output, report)
    for index in chosen:
        form = prefixes[index]
        left = 280-(time.monotonic()-started)
        if left < .2:
            break
        result = search_prefix(bank, form, maximum_outputs=6, seconds=min(6, left), include_old_new=True)
        report['records'].append(dict(prefix_index=index, result=result))
        if result['best'] is not None:
            report.update(best=dict(prefix_index=index, result=result['best']),
                status='FULL_CARE_PREFIX_GAIN_NEEDS_public_typed_composition_certificate',
                predicted_child_variables=n+result['best']['physical_output_cost']+1,
                wire_forms=[list(f) for f in bank['wire_forms']], count_forms=[list(f) for f in bank['count_forms']],
                circuit_intermediate_outputs=1)
            atomic_json(output, report)
            break
        atomic_json(output, report)
    else:
        report['status'] = ('exact_finite_count_prefix_new_cell_family_complete_NO_gain'
                            if all(v['result']['complete_iterator'] for v in report['records'])
                            else 'prefix_scout_budgets_NOT_infeasibility')
    if report['status'] == 'costed_nonlinear_prefix_scout_running':
        report['status'] = 'prefix_scout_global_budget_NOT_infeasibility'
    report.update(prefixes_tested=len(report['records']), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_PREFIX', report['status'], 'prefixes', len(report['records']),
          '/', len(prefixes), 'gain', report['best'] is not None, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--only-prefix', type=int)
    parser.add_argument('--remaining-forms', action='store_true')
    args = parser.parse_args(); run(args.output.resolve(), only_prefix=args.only_prefix, remaining_forms=args.remaining_forms)
