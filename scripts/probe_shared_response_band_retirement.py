"""Target a common quadratic potential after a one-carry affine-response master."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.one_carry_response_band import search
from compiler.binary_fiber_cell_lp import context, repair_promised_domain
from scripts.retire_shared_half_state_triple import make_case
from scripts.probe_shared_counted_state_cell import instantiate
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics


def run(output, modulus, seconds=70, seeds=(), output_rule='first_bit'):
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh immutable response-band report required')
    source = compile_shared_inverse_leaf(modulus); case, projected, _ = make_case(source)
    if output_rule == 'xor':
        import numpy as np
        from scripts.search_functional_two_state_parity import geometry
        old_case = case; case = geometry(case['parents'], case['labels'], 'xor')
        case.update(domain=old_case['domain'], raw_width=old_case['raw_width'])
        # XOR parity uses TWO left-only half-weight ports. Unlike the
        # first-bit chart, no common half-shift carry is needed.
        p = projected['prefix_variables']; half = modulus // 2
        projected = dict(projected)
        projected['left'] = (*projected['left'][:-2], half, half)
        projected['right'] = (*projected['right'][:-2], 0, 0)
        bits = projected['prefix_bits'].copy(); bits[:, -2] ^= bits[:, -1]
        projected.update(prefix_bits=bits, prefix_words=bits @ (1 << np.arange(p)), absorbed_digit_columns=())
    fingerprint = inverse_leaf_fingerprint(source)
    digest = context(case['parents'], case['labels'], output_rule)[3]; proofs = []
    for path in seeds:
        saved = json.loads(path.read_bytes())
        if saved['parent_fingerprint'] != fingerprint:
            raise ValueError('response-band seed belongs to a different native leaf')
        if 'functional_search' in saved:
            if saved['functional_search']['context_sha256'] != digest:
                raise ValueError('response-band seed geometry changed')
            proofs += saved['functional_search']['exact_Farkas_conflicts']
        else:
            if saved['context_sha256'] != digest:
                raise ValueError('response-band join seed geometry changed')
            proofs += [entry['proof'] for entry in saved['exact_conflicts']]
    unique = {json.dumps(proof, sort_keys=True): proof for proof in proofs}
    report = dict(status='response_band_retirement_in_progress', parent_fingerprint=fingerprint,
        verified_candidate_parent_portfolio=[source], records=[dict(candidate=None)],
        old_variables=source['variables'], proposed_variables=source['variables'] - 1,
        retired_group=projected['group'], imported_universal_QUBO_conflicts=len(unique),
        classifier_cuts_imported=0, public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    def checkpoint(result):
        report['response_search'] = result; atomic_json(output, report)
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': 1}) as env:
        result = search(case['parents'], case['labels'], env, seconds=seconds,
            seeds=unique.values(), checkpoint=checkpoint, output_rule=output_rule)
    report['response_search'] = result
    found = result.get('functional_result')
    if found is not None and found.get('status') == 'integer_functional_sat':
        q, audit = repair_promised_domain(case, found['coefficients'], case['domain'], case['raw_width'])
        leaf = instantiate(projected, q)
        leaf.update(source_variables=source['variables'], source_coordinate_proposal=dict(source_fingerprint=fingerprint),
            conditional_cell_audit=audit, uniform_linear_recurrence_proved=False)
        scalar, vector = independent_check(leaf, maximum_variables=22)
        leaf.update(verification=vector, metrics=metrics(leaf))
        report['records'][0].update(candidate=leaf, independent_scalar_audit=scalar)
        report['status'] = 'response_band_retirement_independently_verified'
    else:
        report['status'] = 'response_band_retirement_no_positive'
    atomic_json(output, report)
    print('BAND', modulus, result['status'], 'candidates', len(result['iterations']),
          'full_QUBO_LPs', sum('QUBO_LP_status' in row for row in result['iterations']), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--modulus', type=int, choices=(2048, 4096), required=True)
    p.add_argument('--seconds', type=float, default=70)
    p.add_argument('--seed', type=Path, action='append', default=[])
    p.add_argument('--output-rule', choices=('first_bit', 'xor'), default='first_bit')
    p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing response-band controls required before research')
    run(a.output, a.modulus, a.seconds, a.seed, a.output_rule)
