"""Choose count coefficient parities jointly, then fit residues without sides.

SAT works only in the quadratic quotient of the complete arithmetic care.
Every SAT geometry and integer count is independently replayed on all rows.
Negative/timeout results are not general QUBO infeasibility certificates.
"""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.probe_lazy_count_band import count_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, inverse_leaf_fingerprint
from compiler.redundant_count_mod4 import fit_residues
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup


def run(output, seconds):
    if output.exists() or not 10 <= seconds <= 150:
        raise ValueError('fresh bounded mod4 geometry scout required')
    start = time.monotonic()
    source = ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    oldpath = ROOT/'research_results/compact_campaign_20261001/round1962/flat32768.json'
    if sha(source) != 'ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed carry source changed')
    child = json.loads(source.read_bytes())['records'][1]['candidate']
    parent = child['affine_port_lift']['parent']
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    columns = count_columns(child['affine_port_lift']['cells'], B)
    physical = [bit_column(B[:, i]) for i in range(n)]
    affine = BinarySpan(((1 << len(B))-1, *physical))
    # Unique affine phase avoids accidentally treating one representative
    # of a nontrivial linear kernel as the whole modular residue problem.
    if len(affine.basis) != n+1:
        raise ValueError('this residue scout requires a full-rank affine care chart')
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    oldcolumns = [affine.reduce(bit_column(c))[0] for c in columns]
    space = BinarySpan(quadratic)
    pivots = sorted(space.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if any(space.reduce(v)[0] for v in oldcolumns):
        raise ValueError('old carry outside the complete-care quadratic quotient')
    clauses, variables = geometry_master([compact(v) for v in quadratic], [compact(v) for v in oldcolumns], n)
    selectors = [n+1+i for i in range(7)]
    for mask in range(128):
        if mask.bit_count() < 3:
            clauses.append([-v if mask >> i & 1 else v for i, v in enumerate(selectors)])
    old = json.loads(oldpath.read_bytes())['candidate']
    if inverse_leaf_fingerprint(old['affine_port_lift']['parent']) != inverse_leaf_fingerprint(parent):
        raise ValueError('trade uses a different exact arithmetic parent')
    delta = [a ^ b for a, b in zip(old['affine_port_lift']['phase'], child['affine_port_lift']['phase'])]
    trade = (delta[0]+B@np.asarray(delta[1:], dtype=np.int64)) % 2
    if not np.array_equal(trade, (sum(count_columns(old['affine_port_lift']['cells'], B)) % 2) ^ (sum(columns) % 2)):
        raise ValueError('trade gauge not replayed on all rows')
    report = dict(status='mod4_geometry_running', source_sha256=sha(source), care_rows=len(B),
                  quotient_dimension=len(pivots), CNF_variables=variables, CNF_clauses=len(clauses),
                  masks=[], winner=None, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    from pysat.solvers import Solver
    import gurobipy as gp
    search_start = time.monotonic()
    with gp.Env(empty=True) as env, Solver(name='g4', bootstrap_with=clauses) as solver:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for iteration in range(24):
            left = seconds-(time.monotonic()-search_start)
            if left < .2:
                break
            # First ask for the most valuable seven-to-two replacement;
            # subsequent calls choose any 3..7 old states jointly.
            assumptions = selectors if iteration == 0 else []
            timer = Timer(min(2, left), solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(assumptions=assumptions, expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            if answer is not True:
                report.setdefault('geometry_decisions', []).append(dict(all_seven=iteration == 0,
                    solver_answer=answer, independently_replayed_UNSAT_proof=False))
                if answer is False and not assumptions:
                    # Re-solve a FRESH base CNF: never trust a proof stream
                    # containing the preceding all-seven assumptions.
                    with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as exact:
                        proof_timer = Timer(min(5, max(.01, seconds-(time.monotonic()-search_start))), exact.interrupt)
                        proof_timer.start()
                        try:
                            confirmed = exact.solve_limited(expect_interrupt=True)
                        finally:
                            proof_timer.cancel()
                        if confirmed is False:
                            lines = explicit_empty_step(exact.get_proof())
                            checked = replay_rup(clauses, lines, variables)
                            proof_path = output.with_suffix('.drup')
                            proof_path.write_text('\n'.join(lines)+'\n')
                            cnf_hash = hashlib.sha256()
                            for clause in clauses:
                                cnf_hash.update((' '.join(map(str, clause))+' 0\n').encode())
                            report['restricted_exact_geometry_exclusion'] = dict(
                                independent_RUP_replay=checked, CNF_sha256=cnf_hash.hexdigest(),
                                proof_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest(),
                                scope='On THIS complete36-port parent, no single integer-affine bit1 clique represents the XOR of ANY3..7 of these7 old carry states modulo ANY affine GF2 gauge. Coefficients unrestricted at this geometry stage. This excludes this one-root equal-carry block, NOT general two-output QUBOs, other parents, or linear inverse leaves.')
                    break
                continue
            model = {abs(v): int(v > 0) for v in solver.get_model()}
            mask = [model[i+1] for i in range(n)]
            group = [i for i, v in enumerate(selectors) if model[v]]
            selected_mask = sum(1 << i for i in group)
            sums = B@np.asarray(mask, dtype=np.int64)
            clique = (sums*(sums-1)//2) % 2
            parity = sum(columns[i] for i in group) % 2
            remainder, _ = affine.reduce(bit_column(clique ^ parity))
            if remainder or len(group) < 3:
                raise ValueError('SAT clique failed exact complete-care quotient replay')
            row = dict(group=group, parity_mask=mask, complete_geometry_replayed=True, fits=[])
            gauges = [(dict(kind='trade', coefficients=delta), trade), (dict(kind='physical', axis=0), B[:, 0])]
            if len(group) % 2 == 0:
                gauges = [(dict(kind='constant_zero'), np.zeros(len(B), dtype=np.int64)),
                          (dict(kind='physical_xor', axes=[0, 1]), B[:, 0] ^ B[:, 1])]
            for descriptor, values in gauges:
                for polarity in (0, 1):
                    left = seconds-(time.monotonic()-search_start)
                    if left < .2:
                        break
                    target = parity ^ values ^ polarity
                    remainder, phase_word = affine.reduce(bit_column(target ^ clique))
                    if remainder:
                        raise ValueError('affine gauge changed clique geometry')
                    phase = tuple(phase_word >> i & 1 for i in range(n+1))
                    fit = fit_residues(B, target, tuple(mask), phase, env, seconds=min(3, left))
                    attempt = dict(gauge=descriptor, polarity=polarity, affine_phase=list(phase), fit=fit)
                    row['fits'].append(attempt)
                    if fit['form'] is not None:
                        report['winner'] = dict(group=group, attempt=attempt, predicted_variables=n+7-len(group)+2+1,
                                                requires_alias_aware_typed_compilation=True)
                        break
                if report['winner'] is not None:
                    break
            report['masks'].append(row)
            atomic_json(output, report)
            if report['winner'] is not None:
                break
            # Block this coefficient-parity/group pair, not the whole group:
            # another clique with the same retired states may lift to range.
            block = [-i-1 if a else i+1 for i, a in enumerate(mask)]
            block += [-v if selected_mask >> i & 1 else v for i, v in enumerate(selectors)]
            solver.add_clause(block)
    report.update(status='finite_mod4_geometry_scout_finished', seconds=time.monotonic()-start,
                  search_seconds=time.monotonic()-search_start,
                  all_negative_results_restricted_NOT_global_infeasibility=True)
    atomic_json(output, report)
    print('MOD4_GEOMETRY', report['winner'], 'masks', len(report['masks']), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60)
    args = p.parse_args()
    run(args.output, args.seconds)
