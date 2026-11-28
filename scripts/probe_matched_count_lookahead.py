"""Read-only next-width eligibility and one-unknown matched count closures."""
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
from scripts.compose_count_discovery import materialize
from compiler.bounded_next_carry_profile import profile_leaf
from compiler.characteristic_odd_triple import prepare
from compiler.one_new_count_geometry import solve
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare as prepare_range, verify as verify_range
from compiler.two_count_clique_linearization import clique
from compiler.count_mask_orbit import rank
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, shared_leaf_rank, metrics)


def run(output):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) != 6
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source and all6exact next-carry/native count controls required')
    started = time.monotonic()
    state = load()
    report = dict(status='fresh_large_next_carry_profiles_running', source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(state['leaf']), parent_fingerprint=inverse_leaf_fingerprint(state['parent']),
        baseline_profiles=[], matched_cases=[], eligible_private_parent=None, useful_candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Read-only16384rowprofileonfreshlytyped42/43parents;oldconstructor/nativecubeguardsUNCHANGED. '
              'Outsidequadraticspan excludesparallelcountbit1lift onTHISchart,notallQUBOs/cascadedcells. '
              'Matched seeds physically charged; no free helper labels or coefficients.')
    atomic_json(output, report)
    old_path = ROOT/'research_results/compact_campaign_20261001/round2328/verified42_candidate.json'
    old = json.loads(old_path.read_bytes())
    low = compile_shared_inverse_leaf(32768, coefficient_cap=7)
    for tag, leaf in (('current42', state['leaf']), ('previous42', old), ('preserved43_Q7', low)):
        result = profile_leaf(leaf)
        report['baseline_profiles'].append(dict(tag=tag, metrics=metrics(leaf), profile=result))
        atomic_json(output, report)
        print('NEXT_CARRY_PROFILE', tag, result['status'], result['degree_at_most2_feature_rank'], flush=True)
    if any(c['profile']['status'] == 'next_carry_in_THIS_quadratic_care_span' for c in report['baseline_profiles']):
        report.update(status='EXISTING_parent_next_carry_eligible_NEEDS_bounded_next_width_compiler', seconds=time.monotonic()-started)
        atomic_json(output, report)
        return
    source = ROOT/'research_results/compact_campaign_20261001/round2342/finite.json'
    saved = json.loads(source.read_bytes())
    if saved['source_fingerprint'] != report['source_fingerprint'] or saved['source_catalog_sha256'] != EXPECTED:
        raise ValueError('matched new counts belong to another source epoch')
    new = [q for q in saved['range_queries'] if q['result']['form'] is not None]
    if len(new) != 2:
        raise ValueError('exactly the two verified new directions required')
    problem = prepare_range(state['B'])
    g = prepare(state['B'], state['carry'], [list(f['form']) for f in state['fields']], retained=4)
    old_space = BinarySpan(tuple(g['old']))
    quotient = [old_space.reduce(clique(g['pair_rows'], r['mask']))[0] for r in new]
    report['new_direction_quotient_rank'] = rank(quotient)
    if rank(quotient) != 2:
        raise ValueError('new-direction independence diagnostic changed')
    seed_forms = []
    for row in new:
        f = row['result']['form']
        if not verify_range(problem, tuple(row['mask'] >> i & 1 for i in range(state['n'])), f):
            raise ValueError('matched seed failed complete original integer replay')
        seed_forms.append(f)
    package = ROOT/'tool_envs/cryptominisat_20261026'
    with SymbolicCountRangeOracle(problem) as oracle:
        for fixed in ((0,), (1,), (0, 1)):
            target = state['carry']
            for i in fixed:
                target ^= pack((state['A']@np.asarray(seed_forms[i], dtype=np.int64))//2)
            retained = 5-len(fixed)
            result = solve(problem, state['B'], target, [list(f) for f in g['forms']],
                retained=retained, at_most=True, new_outputs=1, mask_mode='odd', seconds=16,
                range_seconds=3, backend='native_xor', native_package=package,
                flatten_native_equations=True, range_oracle=oracle)
            record = dict(fixed_seed_indices=list(fixed), retained_limit=retained,
                all_count_outputs_INCLUDING_fixed_seeds_at_most=6, synthesis=result)
            report['matched_cases'].append(record)
            atomic_json(output, report)
            if result['point'] is None:
                continue
            forms = [*result['point']['count_forms'], *[seed_forms[i] for i in fixed]]
            truth = 0
            for f in forms:
                truth ^= pack((state['A']@np.asarray(f, dtype=np.int64))//2)
            rem, phase = g['affine'].reduce(state['carry'] ^ truth)
            if rem:
                raise ValueError('matched closure lost complete original carry')
            point, census = materialize(state['parent'], forms, [phase >> i & 1 for i in range(state['n']+1)])
            path = output.parent/('matched_'+''.join(map(str, fixed))+'.json')
            atomic_json(path, point)
            record['parent_candidate'] = dict(path=path.relative_to(ROOT).as_posix(), metrics=metrics(point),
                variables=point['variables'], fingerprint=inverse_leaf_fingerprint(point), gauge_census=census,
                fresh_portable_positive_root_proof_verified=True)
            if shared_leaf_rank(point) < shared_leaf_rank(state['leaf']):
                report['useful_candidate'] = dict(record['parent_candidate'], independent_admission_STILL_required=True)
                atomic_json(output, report)
                break
            record['next_carry_profile'] = profile_leaf(point)
            atomic_json(output, report)
            if record['next_carry_profile']['status'] == 'next_carry_in_THIS_quadratic_care_span':
                report['eligible_private_parent'] = record['parent_candidate']
                break
    report.update(status=('VERIFIED_matched_core_gain_NEEDS_independent_admission' if report['useful_candidate'] else
                          'NEW_eligible_private_parent_NEEDS_next_width_compiler' if report['eligible_private_parent'] else
                          'matched_closure_lookahead_NO_gain_NOT_global_exclusion'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('MATCHED_LOOKAHEAD', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
