"""Target the missing transported bit CLASSES,not an over-fixed low/high gauge."""
from pathlib import Path
from itertools import combinations
from threading import Timer
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.current_care_technology import pack
from compiler.inverse_chart_cell_transport import align
from compiler.integer_count_range import prepare, fit
from compiler.quadratic_carry_chart import analyze
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from compiler.zero_chart_dyadic_lift import chart
from compiler.count_bank_cover import minimum_up_to_six
from scripts.probe_current_parity_majority_macros import load_source
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank


def run(output):
    from pysat.solvers import Solver
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh source-bound semantic-obstruction audit required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 8
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('alleight count/complete-quadratic-chart controls required')
    started = time.monotonic(); source = load_source(32768)
    parent = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent); n = parent['variables']; raw = np.asarray(words, dtype=np.uint64)
    B = ((raw[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); problem = prepare(B)
    permutation = align(source['parent'], source['B'], parent, B)
    basepath = ROOT/'research_results/compact_campaign_20261001'
    transferred = json.loads((basepath/'round2204/transport.json').read_bytes())
    high_results = json.loads((basepath/'round2208/high_bits.json').read_bytes())
    if (transferred['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or high_results['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or high_results['source_catalog_sha256'] != EXPECTED):
        raise ValueError('actual semantic transport frame changed')
    full = (1 << len(B))-1; affine = BinarySpan((full, *physical))
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    space = BinarySpan(tuple(quadratic)); pivots = sorted(space.basis)
    compact = lambda value: sum((value >> p & 1) << i for i, p in enumerate(pivots))
    compact_q = list(map(compact, quadratic)); labels = {}
    for row in transferred['counts']['accepted']:
        f = row['form']; high = pack((A @ np.asarray(f, dtype=np.int64))//2)
        label = affine.reduce(high)[0]
        if label:
            labels.setdefault(label, f)
    baseline_features = [full, *physical, *labels]
    baseline_space = BinarySpan(tuple(baseline_features)); residual, _ = baseline_space.reduce(carry)
    residual_certificate = None
    if residual:
        dual = 1 << (residual.bit_length()-1)
        for p in sorted(baseline_space.basis):
            value, _ = baseline_space.basis[p]
            if (dual & value).bit_count() & 1:
                dual ^= 1 << p
        if any((dual & col).bit_count() & 1 for col in baseline_features) or not (dual & carry).bit_count() & 1:
            raise ValueError('residual library-span dual failed independent complete-column replay')
        Boolean_columns = [pack((source['A'] @ np.asarray(w['form'], dtype=np.int64))[permutation])
                           for w in source['wires']]
        count_columns = [pack(((source['A'] @ np.asarray(f['form'], dtype=np.int64))//2)[permutation])
                         for f in source['fields']]
        indices = [i for i in range(len(B)) if dual >> i & 1]
        residues = []
        for i in indices:
            residues.append([int((parent[s+'_offset']+B[i] @ np.asarray(parent[s+'_weights'], dtype=np.int64)) % parent['modulus'])
                             for s in ('left', 'right')])
        residual_certificate = dict(row_indices=indices, inverse_unit_pairs=residues,
            parent_physical_affine_and_known_count_features_annihilated=True,
            all_transported_Boolean_outputs_annihilated=all(not (dual & col).bit_count() & 1 for col in Boolean_columns),
            all_transported_count_high_outputs_annihilated=all(not (dual & col).bit_count() & 1 for col in count_columns),
            source_Boolean_outputs_checked=len(Boolean_columns), source_count_outputs_checked=len(count_columns),
            next_carry_row_parity=1,
            scope='No XOR of these transported outputs and physical-affine phases supplies the next carry. '
                  'This is a finite-library obstruction,NOT a general QUBO lower bound.')
    targets = []
    for row in high_results['records']:
        if row['result']['form'] is not None or row['name'].startswith('next_carry_XOR'):
            continue
        name = row['name']
        if name == 'whole_next_carry':
            targets.append((name, carry)); continue
        kind, index = name.split(':'); index = int(index)
        f = source['fields'][index]['form'] if kind == 'count_high' else source['wires'][index]['form']
        value = source['A'] @ np.asarray(f, dtype=np.int64)
        high = (value//2 if kind == 'count_high' else value)[permutation]
        targets.append((name, pack(high)))
    report = dict(status='transferred_semantic_obstruction_audit_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(B),
        records=[], recovered_forms=[], point=None, catalog_mutated=False,
        exact_residual_library_signature=residual_certificate,
        native_geometry_or_range_negatives_ARE_NOT_exact_exclusions=True)
    atomic_json(output, report); seen = set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for name, high in targets:
            label = affine.reduce(high)[0]
            if label in seen:
                continue
            seen.add(label); row = dict(name=name, in_known_count_span=not bool(BinarySpan(tuple(labels)).reduce(label)[0]),
                                        in_quadratic_care_span=not bool(space.reduce(label)[0]), range_candidates=[])
            if not row['in_quadratic_care_span']:
                exact = analyze(B, high)
                row.update(decision='exact_outside_quadratic_care_span', dual_rows=exact['dual_rows'],
                           dual_annihilates_all_affine_and_quadratic_features=True)
            elif row['in_known_count_span']:
                row['decision'] = 'already_in_known_count_span_not_a_new_bridge'
            else:
                clauses, variables = geometry_master(compact_q, [compact(label)], n, fix_all=True)
                row.update(CNF_variables=variables, CNF_clauses=len(clauses))
                with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
                    for attempt in range(3):
                        timer = Timer(1.5, solver.interrupt); timer.start()
                        try:
                            answer = solver.solve_limited(expect_interrupt=True)
                        finally:
                            timer.cancel(); solver.clear_interrupt()
                        if answer is None:
                            row['decision'] = 'geometry_timeout_NOT_infeasibility'; break
                        if answer is False:
                            row['decision'] = ('native_geometry_UNSAT_NOT_independently_certified' if not attempt
                                               else 'blocked_range_seed_scout_exhausted_NOT_infeasibility')
                            if not attempt:
                                lines = explicit_empty_step(solver.get_proof())
                                if len(lines) <= 100000 and sum(map(len, lines)) <= 16000000:
                                    try:
                                        proof = replay_rup(clauses, lines, variables)
                                        digest = __import__('hashlib').sha256(name.encode()).hexdigest()[:16]
                                        path = output.with_name(output.stem+'.class'+digest+'.drup')
                                        path.write_text('\n'.join(lines)+'\n')
                                        row.update(decision='exact_THIS_one_count_class_geometry_excluded',
                                                   independent_RUP=proof, proof_file=path.name, proof_sha256=sha(path),
                                                   scope='THIS parent chart and semantic class:no parent-only integer count bit1, '
                                                         'even with arbitrary physical-affine output phase. Not all QUBOs or circuits.')
                                    except ValueError as error:
                                        row['RUP_replay_failed_NOT_certified'] = str(error)
                                else:
                                    row['RUP_budget_NOT_independently_certified'] = True
                            break
                        positive = {v for v in solver.get_model() if v > 0}
                        parity = tuple(int(i+1 in positive) for i in range(n))
                        actual = 0
                        for (i, j), col in zip(combinations(range(n), 2), quadratic):
                            if parity[i] and parity[j]:
                                actual ^= col
                        if actual != label:
                            raise ValueError('fixed-class geometry mask failed complete source replay')
                        recovered = fit(problem, parity, env, seconds=.8, binary_fast_path=False)
                        row['range_candidates'].append(dict(parity=list(parity), result=recovered))
                        if recovered['form'] is not None:
                            f = recovered['form']; h = pack((A @ np.asarray(f, dtype=np.int64))//2)
                            if affine.reduce(h ^ high)[0]:
                                raise ValueError('recovered count does not match the target semantic CLASS')
                            labels.setdefault(label, f); report['recovered_forms'].append(f)
                            row['decision'] = 'exact_new_count_semantic_class_recovered'; break
                        solver.add_clause([-i-1 if v else i+1 for i, v in enumerate(parity)])
                        row['decision'] = 'range_seed_unresolved_NOT_infeasibility'
            report['records'].append(row); atomic_json(output, report)
    if 1 <= len(labels) <= 64:
        cover = minimum_up_to_six(tuple(labels), affine.reduce(carry)[0]); report['coverage'] = cover
        if cover['selected'] is not None:
            forms = [list(labels.values())[i] for i in cover['selected']]; output_truth = 0
            for f in forms:
                output_truth ^= pack((A @ np.asarray(f, dtype=np.int64))//2)
            rem, phase = affine.reduce(carry ^ output_truth)
            if rem:
                raise ValueError('semantic-class count cover failed full carry replay')
            raw_child = attach(parent, construct(parent, forms, [phase >> i & 1 for i in range(n+1)]))
            proof = verify(parent, raw_child); gauge, _ = zero_word_gauge_choice(raw_child, proof['all_zero_words'])
            point = gauged_lift(raw_child, gauge); point['metrics'] = metrics(point)
            report.update(point=point, public_verification=verify_shared_leaf_certificate(point),
                          genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    report.update(status=('PUBLIC_API_VERIFIED_semantic_class_cover' if report['point'] is not None
                          else 'finite_transferred_semantic_obstruction_audit_finished_NO_leaf_gain'),
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('SEMANTIC_OBSTRUCTIONS', report['status'], 'classes', len(report['records']),
          'new', len(report['recovered_forms']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())
