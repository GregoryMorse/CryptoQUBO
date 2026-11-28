"""Decide signed-count collapse modulo ANY free existing-coordinate parity."""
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
from compiler.grouped_affine_carry import solve
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound grouped-carry checkpoint required')
    suites = list(ET.parse(output.parent / 'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 3
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all three native grouped-labelability controls required')
    started = time.monotonic()
    current, parent, B, carry, forms = source(32768)
    prior_path = ROOT / 'research_results/compact_campaign_20261001/round2246/star.json'
    prior = json.loads(prior_path.read_bytes())
    if (prior['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or prior['source_catalog_sha256'] != EXPECTED or prior['point'] is not None
            or len(prior['result']['aggregates']) != 1):
        raise ValueError('terminal source-identical signed-count predecessor required')
    aggregate = prior['result']['aggregates'][0]
    anchors = aggregate['common_pair']
    weights = aggregate['weights']
    U = B @ np.asarray(weights, dtype=np.int64)
    groups = [tuple([*[int(B[i, j]) for j in anchors], int(U[i])]) for i in range(len(B))]
    base = solve(B, carry, groups)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    refinements = []
    # These are grouping refinements, NOT free nonlinear physical outputs.
    # Their cost remains explicit if a refined grouping is later implemented.
    seen = set()
    for form in forms:
        S = A @ np.asarray(form, dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('lineage count no longer has the promised range')
        column = pack(S // 2)
        if column in seen:
            continue
        seen.add(column)
        refined = [(*g, int(s)) for g, s in zip(groups, S)]
        result = solve(B, carry, refined)
        refinements.append(dict(count_form=form, result=result,
                                additional_count_high_bit_is_NOT_a_free_physical_output=True))
    report = dict(status='exact_grouped_signed_count_feasibility_complete',
                  source_catalog_sha256=EXPECTED, predecessor_sha256=sha(prior_path),
                  parent_fingerprint=inverse_leaf_fingerprint(parent),
                  current_fingerprint=inverse_leaf_fingerprint(current),
                  base=base, lineage_count_refinements=refinements,
                  refinement_labelability_successes=sum(v['result']['point'] is not None for v in refinements),
                  catalog_mutated=False, new_leaf=None, uniform_linear_compiler_proved=False,
                  seconds=time.monotonic() - started)
    atomic_json(output, report)
    print('GROUPED_CARRY', base['status'], 'dual_rows', len((base['witness'] or {}).get('rows', [])),
          'refinement_SAT', report['refinement_labelability_successes'], '/', len(refinements), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    run(parser.parse_args().output.resolve())
