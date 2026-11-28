"""One unrestricted count plus an EXACT variable-cost known-count bank."""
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
from compiler.count_cell_mixed_cover import count_distances
from compiler.current_care_technology import pack
from compiler.zero_chart_dyadic_lift import chart
from compiler.integer_count_range import prepare, fit
from compiler.general_count_dyadic_lift import construct, attach, verify
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate, metrics, shared_leaf_rank


def run(output):
    from pysat.solvers import Solver
    import gurobipy as gp
    if output.exists():
        raise ValueError('fresh source-bound bank-bridge receipt required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 5
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('allfive count-cost/geometry native controls required')
    started = time.monotonic(); parent = compile_shared_inverse_leaf(16384); current = compile_shared_inverse_leaf(32768)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent); n = parent['variables']; raw = np.asarray(words, dtype=np.uint64)
    B = ((raw[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); problem = prepare(B)
    source = ROOT/'research_results/compact_campaign_20261001/round2204/transport.json'; saved = json.loads(source.read_bytes())
    if saved['source_catalog_sha256'] != EXPECTED or saved['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('transported bank source frame changed')
    affine = BinarySpan(((1 << len(B))-1, *physical)); labels = {}
    for row in saved['counts']['accepted']:
        f = row['form']; v = A @ np.asarray(f, dtype=np.int64)
        if np.any((v < 0) | (v > 3)):
            raise ValueError('known bank count failed complete-care range replay')
        label = affine.reduce(pack(v//2))[0]
        score = lambda g: (max(map(abs, g)), sum(map(abs, g)), tuple(g))
        if label and (label not in labels or score(f) < score(labels[label])):
            labels[label] = f
    count_space = BinarySpan(tuple(labels)); basis = tuple(count_space.basis[p][0] for p in sorted(count_space.basis))
    r = len(basis); coordinates = BinarySpan(basis); generators = [coordinates.reduce(v)[1] for v in labels]
    distance, words_for_count = count_distances(generators, r)
    target = affine.reduce(carry)[0]
    if not count_space.reduce(target)[0]:
        raise ValueError('known count bank already spans the supposedly fresh bridge target')
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    space = BinarySpan(tuple(quadratic)); pivots = sorted(space.basis)
    compact = lambda v: sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if any(space.reduce(v)[0] for v in (target, *basis)):
        raise ValueError('bank bridge left the actual quadratic-care space')
    clauses, variables = geometry_master(list(map(compact, quadratic)), [compact(target), *map(compact, basis)],
                                        n, minimum_selected=1)
    clauses.append([n+1]); selectors = list(range(n+2, n+2+r))
    forbidden = np.flatnonzero(distance > 5)
    for state in forbidden:
        clauses.append([-v if int(state) >> i & 1 else v for i, v in enumerate(selectors)])
    report = dict(status='fresh_count_bank_bridge_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_receipt_sha256=sha(source),
        complete_parent_rows=len(B), count_bank_labels=len(labels), count_basis_dimension=r,
        exact_count_cost_states=len(distance), count_cost_forbidden_states=len(forbidden),
        exact_count_costs_verified_by_subset_witnesses_and_unit_edge_Lipschitz=True,
        CNF_variables=variables, CNF_clauses=len(clauses), attempts=[], point=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='ANY one new parent-only bit1 integer count plusTHIS finite known-count bank,atmost6totaloutputs. '
              'Unknown range seeds are local scout blocks,NOT certified exclusions.')
    atomic_json(output, report); solve_started = time.monotonic(); winner = None; range_blocks = 0
    with gp.Env(empty=True) as env, Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for attempt in range(16):
            if time.monotonic()-solve_started >= 55:
                break
            timer = Timer(2, solver.interrupt); timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel(); solver.clear_interrupt()
            if answer is None:
                report['attempts'].append(dict(geometry='timeout_NOT_infeasibility')); continue
            if answer is False:
                report['status'] = ('native_bank_bridge_geometry_UNSAT_NOT_independently_certified' if not range_blocks
                                    else 'blocked_bank_bridge_scout_exhausted_NOT_infeasibility')
                if not range_blocks:
                    lines = explicit_empty_step(solver.get_proof())
                    if len(lines) <= 100000 and sum(map(len, lines)) <= 16000000:
                        try:
                            checked = replay_rup(clauses, lines, variables)
                            path = output.with_suffix('.drup'); path.write_text('\n'.join(lines)+'\n')
                            report.update(status='exact_THIS_one_fresh_count_plus_bank_family_excluded',
                                          independent_RUP=checked, proof_file=path.name, proof_sha256=sha(path))
                        except ValueError as error:
                            report['RUP_failed_NOT_certified'] = str(error)
                break
            positives = {v for v in solver.get_model() if v > 0}
            parity = tuple(int(i+1 in positives) for i in range(n))
            state = sum(int(v in positives) << i for i, v in enumerate(selectors))
            bank_word = int(words_for_count[state]); count_indices = [i for i in range(len(labels)) if bank_word >> i & 1]
            geometry = 0
            for (i, j), col in zip(combinations(range(n), 2), quadratic):
                if parity[i] and parity[j]:
                    geometry ^= col
            for i in count_indices:
                geometry ^= list(labels)[i]
            if geometry != target or len(count_indices) > 5:
                raise ValueError('bridge master failed full-care geometry/exact bank-cost replay')
            recovered = fit(problem, parity, env, seconds=.8, binary_fast_path=False)
            report['attempts'].append(dict(parity=list(parity), bank_count_indices=count_indices, range=recovered))
            if recovered['form'] is not None:
                winner = [recovered['form'], *[list(labels.values())[i] for i in count_indices]]; break
            solver.add_clause([-i-1 if v else i+1 for i, v in enumerate(parity)])
            range_blocks += 1
            atomic_json(output, report)
    if winner is not None:
        output_truth = 0
        for f in winner:
            v = A @ np.asarray(f, dtype=np.int64)
            if np.any((v < 0) | (v > 3)):
                raise ValueError('bridge count lost full-care range')
            output_truth ^= pack(v//2)
        rem, phase = affine.reduce(carry ^ output_truth)
        if rem:
            raise ValueError('bridge count cover failed actual carry identity')
        raw_child = attach(parent, construct(parent, winner, [phase >> i & 1 for i in range(n+1)]))
        proof = verify(parent, raw_child); gauge, _ = zero_word_gauge_choice(raw_child, proof['all_zero_words'])
        point = gauged_lift(raw_child, gauge); point['metrics'] = metrics(point)
        report.update(status='PUBLIC_API_VERIFIED_fresh_count_bank_bridge', point=point,
            public_verification=verify_shared_leaf_certificate(point),
            genuine_improvement=shared_leaf_rank(point) < shared_leaf_rank(current))
    elif report['status'] == 'fresh_count_bank_bridge_running':
        report['status'] = 'fresh_count_bank_bridge_budget_NOT_infeasibility'
    report['unresolved_range_seed_blocks'] = range_blocks
    report['seconds'] = time.monotonic()-started; atomic_json(output, report)
    print('FRESH_COUNT_BANK', report['status'], 'attempts', len(report['attempts']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())
