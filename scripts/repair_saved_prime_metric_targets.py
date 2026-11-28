"""Repair low-coefficient targets from a saved exact-kernel metric run.

The earlier recovery ranked violation count before coefficient norm. This
experiment instead retains the low-norm candidates, screens them on ALL
retained rows, then tries bounded exact-kernel moves. A bounded negative
result is not global infeasibility. Positive results require a fresh cube
audit and the separate independent publication verifier.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.inequality_lattice_metric import embedded_target, nearest_coordinates
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel, verify_cached_basis
from scripts.polish_streaming_fixed_leaf import (
    atomic_json, features, physical_score, score, separate, side_residues, thresholds)
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair
from sat_qubo.modular_cache import load_modular_cache


def replay_targets(native, metric, rows, weight, point, old, records, seed):
    """Reproduce the saved unskipped trial stream, checking each recorded norm.

    Omitted duplicate trials would change the RNG stream. Reject such a
    report rather than silently attributing a different candidate to it.
    """
    rng = np.random.default_rng(seed)
    qr = np.linalg.qr(metric.T.astype(float), mode='reduced')
    result = []
    for record in records:
        center = ((1-record['blend'])*point + record['blend']*old)
        target = embedded_target(record['scale']*center, rows, weight)
        z = nearest_coordinates(metric, target, qr,
                                None if record['sample'] == 0 else rng)
        q = tuple(map(int, z @ native))
        if max(map(abs, q)) != record['maxQ']:
            raise ValueError('saved trial stream is not exactly reproducible')
        result.append(q)
    return result


def rank_targets(candidates, matrix, required, cap):
    """Physical norm first; break equal-norm ties with all retained deficits."""
    result = []
    for q in dict.fromkeys(candidates):
        norm = physical_score(q)[0]
        if norm > cap:
            continue
        deficit = np.maximum(required-matrix @ np.asarray(q, dtype=np.int64), 0)
        quality = (norm, int(np.count_nonzero(deficit)), int(deficit.sum()))
        result.append((quality, q))
    return sorted(result, key=lambda item: item[0])


def choose_target(ranked, cap, selection='norm-first'):
    eligible = [(k, q) for k, q in ranked if k[0] <= cap]
    if not eligible:
        return None
    if selection == 'norm-first':
        return min(eligible, key=lambda item: item[0])
    if selection == 'budget-deficit':
        return min(eligible, key=lambda item: (item[0][1], item[0][2], item[0][0]))
    raise ValueError('unknown target selection policy')


def reference_chart_mode(saved, baseline_on_chart):
    reference_only = saved.get('source_integer_is_reference_only', False)
    if not baseline_on_chart and not reference_only:
        raise ValueError('off-chart benchmark needs explicit reference-only provenance')
    if reference_only and any(r['blend'] != 0 for r in saved['records']):
        raise ValueError('off-chart benchmark was mixed into a rounding target')
    return reference_only


def run(metric_path, relaxation, source_catalog, catalog, output, seed,
        caps=(1367, 1408, 1536), seconds=65, attempt_seconds=12,
        selection='norm-first'):
    if output.exists() or not 15 <= seconds <= 120 or not 2 <= attempt_seconds <= 20:
        raise ValueError('fresh bounded experiment required')
    start = time.monotonic(); deadline = start+seconds
    read = lambda p: json.loads(p.read_text())
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    saved = read(metric_path); prior = read(relaxation)
    if (saved['format'] != 'cryptoqubo.inequality-metric-prime-recovery.v1'
            or saved['catalog_sha256'] != sha(source_catalog)
            or saved['LP_sha256'] != sha(relaxation)
            or saved['unique_candidates'] != saved.get('attempted_trials',360)
            or len(saved['records']) != saved['unique_candidates']):
        raise ValueError('reviewed complete saved metric trial stream required')
    p = saved['modulus']; L = saved['left_basis']; R = saved['right_basis']; n = len(L)+len(R)
    if p not in (71, 73, 79) or n > 20 or saved['auxiliary_bits']:
        raise ValueError('reviewed small zero-auxiliary prime interfaces required')
    source_entry = load_modular_cache(source_catalog)[p, 1, False]
    current_entry = load_modular_cache(catalog)[p, 1, False]
    for e in (source_entry, current_entry):
        if list(e[2]) != L or list(e[3]) != R or e[4] or e[7]:
            raise ValueError('unchanged disjoint zero-offset ports required')
    point = np.asarray(next(a['continuous_coefficients'] for a in prior['attempts']
                            if a.get('status') == 'lp_feasible'))
    selected = prior['selected_words']; _, Z = features(selected, n); Z = Z.astype(np.int64)
    _, proof = full_smooth_kernel(Z)
    native, volume = verify_cached_basis(saved['native_basis'], Z,
        proof['native_free_columns'], proof['congruence']['triangular_lattice_index'])
    left = side_residues(L, p); right = side_residues(R, p)
    if set(map(int, left)) != set(range(p)) or set(map(int, right)) != set(range(p)):
        raise ValueError('incomplete residue interface')
    baseline = tuple(current_entry[6]); cap = physical_score(baseline)[0]-1
    bad, source_audit = separate(baseline, left, right, p, 1, exact=True, deadline=deadline)
    if bad is None or bad or source_audit['status'] != 'verified':
        raise ValueError('current source failed fresh exact cube audit')
    baseline_on_chart = not bool(np.any(Z @ np.asarray(baseline)))
    reference_only = reference_chart_mode(saved, baseline_on_chart)
    _, A = features(saved['metric_words'], n)
    candidates = replay_targets(native, np.asarray(saved['metric_basis'], dtype=np.int64),
        A, saved['metric_weight'], point, np.asarray(source_entry[6]), saved['records'], seed)
    known = set(saved.get('known_constraint_words', ())) | set(prior['known_constraint_words']) | set(selected)
    if len(known) > 60000:
        raise ValueError('retained row envelope exceeded')
    words = sorted(known); _, F = features(words, n); F = F.astype(np.int64)
    h = thresholds(words, left, right, len(L), p, 1).astype(np.int64)
    ranked = rank_targets(candidates, F, h, cap)
    report = dict(format='cryptoqubo.inequality-metric-prime-recovery.v1',
        candidate_origin='replayed-low-coefficient-metric-target-with-bounded-kernel-repair',
        status='replaying_low_norm_metric_targets', modulus=p, left_basis=L, right_basis=R,
        left_offset=0, right_offset=0, variables=n, auxiliary_bits=0,
        catalog_sha256=sha(catalog), target_source_catalog_sha256=sha(source_catalog),
        metric_source_sha256=sha(metric_path), relaxation_sha256=sha(relaxation),
        baseline_score=score(baseline), physical_baseline_score=physical_score(baseline),
        full_integer_kernel_proof=proof, cached_basis_exact_index=volume,
        source_integer_audit=source_audit, all_retained_rows_ranked=len(known),
        integer_benchmark_reference_only=reference_only,
        integer_benchmark_on_required_chart=baseline_on_chart,
        candidates_replayed=len(candidates), unique_low_norm_targets=len(ranked),
        target_selection=selection,
        best_target_summaries=[dict(quality=k, coefficients=q) for k, q in ranked[:8]],
        attempts=[], public_catalog_mutated=False, uniform_linear_compiler_proved=False,
        bounded_repair_radius=2, constant_also_capped_in_this_finite_repair=True)
    def save():
        report['seconds'] = time.monotonic()-start
        atomic_json(output, report)
    save(); winner = None
    source = dict(modulus=p, left_basis=L, right_basis=R, mode='product', target=1)
    # Restrict the budget first. Then either prefer the smallest norm, or
    # prefer repairability WITHIN that budget, never near the old large cap.
    for requested_cap in caps:
        choice = choose_target(ranked, requested_cap, selection)
        if choice is None or requested_cap > cap or time.monotonic() >= deadline-8:
            continue
        quality, target = choice
        record = dict(cap=requested_cap, initial_quality=quality,
                      initial_coefficients=target)
        report['attempts'].append(record); save()
        def checkpoint(q, audit=None):
            record['raw_returned_integer_point'] = list(q)
            if audit is not None:
                record['integer_audit'] = audit
            save()
        q, status = integer_lattice_repair(source, left, right, native, target, known,
            cap=requested_cap, radius=2,
            timeout=min(attempt_seconds, deadline-time.monotonic()-5),
            threads=1, checkpoint=checkpoint)
        record['bounded_solver_status'] = status; save()
        if q is None:
            continue
        bad, audit = separate(q, left, right, p, 1, exact=True, deadline=deadline)
        if bad is None or bad or audit['status'] != 'verified':
            continue
        if np.any(Z @ np.asarray(q)) or audit['covered_semantics'] != p-1:
            raise ValueError('positive exact kernel/completeness guard failed')
        winner = q
        report.update(status='integer_prime_metric_HIT_REQUIRES_independent_replay',
            coefficients=q, integer_audit=audit, actual_score=score(q),
            physical_actual_score=physical_score(q))
        save(); break
    if winner is None:
        report['status'] = 'bounded_low_norm_repairs_no_verified_point_NOT_infeasibility'
    report['known_constraint_words'] = sorted(known); save()
    print(p, report['status'], report.get('actual_score'), report['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('metric', 'relaxation', 'source-catalog', 'catalog', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--seed', type=int, required=True)
    parser.add_argument('--caps', type=int, nargs='+', default=[1367, 1408, 1536])
    parser.add_argument('--seconds', type=float, default=65)
    parser.add_argument('--attempt-seconds', type=float, default=12)
    parser.add_argument('--selection', choices=('norm-first', 'budget-deficit'), default='norm-first')
    a = parser.parse_args()
    run(a.metric, a.relaxation, a.source_catalog, a.catalog, a.output, a.seed,
        tuple(a.caps), a.seconds, a.attempt_seconds, a.selection)
