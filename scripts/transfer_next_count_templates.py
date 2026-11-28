"""Transplant previous next-width count PARITIES onto the compact parent.

Do not copy unavailable even-weight coordinates. Old count odd-coefficient
templates stay in the common29-port base; solve fresh integer ranges on
the actual35-port parent. Add known old-base counts to the template pool,
then enumerate exact small syndrome covers. Final full typed proof gates
every candidate. A mask/cover alone is not an encoding.
"""
from pathlib import Path
from itertools import combinations, chain
from threading import Timer
import argparse
import copy
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import literal
from compiler.zero_chart_dyadic_lift import chart
from compiler.integer_count_range import prepare as prepare_range, fit, verify
from compiler.binary_minor_count_range import solve as solve_range
from compiler.general_count_dyadic_lift import construct, attach
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from compiler.target_count_template_geometry import problem as augmented_problem
from scripts.probe_physical_majority_recharts import scored_rank
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, shared_leaf_rank, verify_shared_leaf_certificate, metrics)


def cell_form(cell, width):
    result = [0]*(width+1)
    for j, port in enumerate(cell['inputs']):
        p = literal(port, cell['phase'] >> j & 1)
        result[0] += p['constant']
        for i, value in p['terms']:
            result[i+1] += value
    return result


def scored_candidate(parent, words, A, affine, carry, forms):
    n = parent['variables']
    values = [A@np.asarray(form, dtype=np.int64) for form in forms]
    output_parity = sum(v//2 for v in values) % 2
    remainder, phase = affine.reduce(carry ^ bit_column(output_parity))
    if remainder:
        raise ValueError('count templates lost the complete new-parent lift syndrome')
    point = attach(parent, construct(parent, forms, [phase >> i & 1 for i in range(n+1)]))
    extensions = words.copy()
    for j, value in enumerate(values):
        if np.any((value < 0) | (value > 3)):
            raise ValueError('candidate count range changed')
        extensions |= (value//2).astype(np.uint64) << (n+j)
    extensions = np.concatenate((extensions, extensions | np.uint64(1 << (point['variables']-1))))
    complement, polish = zero_word_gauge_choice(point, extensions)
    return point, complement, scored_rank(point, complement, polish)


def augment_one_count(parent, words, B, A, affine, carry, target, useful, range_problem, deadline, output):
    from pysat.solvers import Solver
    n = parent['variables']
    physical = [bit_column(B[:, i]) for i in range(n)]
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    span = BinarySpan(quadratic)
    if span.reduce(target)[0]:
        return None, dict(status='target_NOT_in_complete_quadratic_span_on_THIS_parent')
    pivots = sorted(span.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    clauses, variables, selectors = augmented_problem([compact(v) for v in quadratic], compact(target),
        [compact(item['syndrome']) for _, item in useful], n, maximum_known=6)
    report = dict(status='one_new_clique_augmentation_running', maximum_known_counts=6,
        CNF_variables=variables, CNF_clauses=len(clauses), seeds=[], heuristic_blocks=0,
        exact_range_cuts=[], range_records=[])
    def recover(mask, item):
        if item.get('form') is not None:
            return dict(status='existing_verified_count', form=item['form'])
        if 'range' in item:
            return item['range']
        left = deadline-time.monotonic()
        if left < .2:
            return dict(status='augmentation_range_budget_NOT_infeasibility', form=None)
        result = solve_range(range_problem, tuple(mask >> j & 1 for j in range(n)), seconds=min(4, left))
        lines = result.pop('proof_lines', None)
        if lines is not None:
            path = output.with_name(output.stem+'.range_mask'+str(mask)+'.drup')
            path.write_text('\n'.join(lines)+'\n')
            result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        item.update(range=result, form=result['form'])
        report['range_records'].append(dict(mask=mask, result=result))
        return result
    free_memo = {}
    with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
        active = list(clauses)
        for attempt in range(20):
            left = deadline-time.monotonic()
            if left < .1:
                break
            timer = Timer(min(3, left), solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            if answer is None:
                report['status'] = 'one_clique_augmentation_time_budget_NOT_infeasibility'
                continue
            if answer is False:
                lines = explicit_empty_step(solver.get_proof())
                try:
                    proof = replay_rup(active, lines, variables)
                except ValueError as error:
                    report.update(status='geometry_reported_UNSAT_NOT_independently_certified', proof_replay_error=str(error))
                    break
                path = output.with_suffix('.augmentation.drup')
                path.write_text('\n'.join(lines)+'\n')
                report.update(status=('exact_THIS_one_clique_augmentation_excluded' if not report['heuristic_blocks']
                                      else 'heuristically_blocked_augmentation_exhausted_NOT_infeasibility'),
                    independent_RUP=proof, proof_file=path.name,
                    proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                    scope='One arbitrary integer-affine bit1 count plus at most6 templates from THIS finite bank and THIS parent; not general next-width QUBOs.')
                break
            model = {abs(v): int(v > 0) for v in solver.get_model()}
            mask = sum(model[j+1] << j for j in range(n))
            selected = [i for i, variable in enumerate(selectors) if model[variable]]
            S = B@np.asarray([mask >> j & 1 for j in range(n)], dtype=np.int64)
            value = affine.reduce(bit_column((S*(S-1)//2) % 2))[0]
            for i in selected:
                value ^= useful[i][1]['syndrome']
            if value != target or len(selected) > 6:
                raise ValueError('augmentation master failed exact complete-care syndrome replay')
            free = free_memo.setdefault(mask, dict(form=None))
            result = recover(mask, free)
            seed = dict(new_mask=mask, selected_known_masks=[useful[i][0] for i in selected], new_range=result)
            report['seeds'].append(seed)
            block = None
            if result['form'] is None:
                if result['status'] == 'exact_THIS_parity_count_range_excluded' and 'proof_file' in result:
                    block = [-j-1 if mask >> j & 1 else j+1 for j in range(n)]
                    report['exact_range_cuts'].append(dict(kind='new_mask', mask=mask))
            else:
                forms = []
                for i in selected:
                    known_mask, item = useful[i]
                    known = recover(known_mask, item)
                    if known['form'] is None:
                        if known['status'] == 'exact_THIS_parity_count_range_excluded' and 'proof_file' in known:
                            block = [-selectors[i]]
                            report['exact_range_cuts'].append(dict(kind='known_mask', mask=known_mask))
                        break
                    forms.append(known['form'])
                if len(forms) == len(selected):
                    forms.append(result['form'])
                    point, complement, rank = scored_candidate(parent, words, A, affine, carry, forms)
                    report.update(status='exact_count_augmentation_found_REQUIRES_whole_leaf_replay', rank=list(rank))
                    return gauged_lift(point, complement), report
            if block is None:
                report['heuristic_blocks'] += 1
                block = [-j-1 if mask >> j & 1 else j+1 for j in range(n)]
                block += [-variable if i in selected else variable for i, variable in enumerate(selectors)]
            solver.add_clause(block)
            active.append(block)
    return None, report


def two_count_differences(n, base, phase, known):
    """Finite hypotheses; never claimed exhaustive over all physical masks."""
    phase_mask = sum((v & 1) << i for i, v in enumerate(phase[1:]))
    count_axes = tuple(1 << i for i in range(base, n-1))
    aggregate = phase_mask ^ sum(count_axes)
    bank = tuple(sorted(set(known)))
    pairs = tuple(sorted({a ^ b for a, b in combinations(bank, 2)}))
    for mask in (aggregate, phase_mask, *bank, *pairs):
        yield mask, 'aggregate_or_known'
    for word in range(1 << len(count_axes)):
        tail = sum(v for i, v in enumerate(count_axes) if word >> i & 1)
        for anchor in (0, phase_mask, *bank, *pairs):
            yield tail ^ anchor, 'count_axis_subsets_and_known'
    for anchor in (aggregate, phase_mask, *bank, *pairs):
        for i in range(n):
            yield anchor ^ (1 << i), 'known_radius1'
    for weight in range(1, 4):
        for support in combinations(range(n), weight):
            yield sum(1 << i for i in support), 'physical_support'+str(weight)
    for anchor in (aggregate, *bank, *pairs):
        for i, j in combinations(range(n), 2):
            yield anchor ^ (1 << i) ^ (1 << j), 'known_radius2'


def augment_two_counts(parent, words, B, A, affine, carry, target, useful,
                       range_problem, deadline, output, wire_differences=False):
    from compiler.two_count_clique_linearization import pair_rows, clique
    from compiler.conditional_count_augmentation import family
    n = parent['variables']
    physical = [bit_column(B[:, i]) for i in range(n)]
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in combinations(range(n), 2)]
    span = BinarySpan(quadratic)
    if span.reduce(target)[0]:
        return None, dict(status='target_NOT_in_complete_quadratic_span_on_THIS_parent')
    pivots = sorted(span.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    rows = pair_rows([compact(v) for v in quadratic], n)
    template_syndromes = [compact(item['syndrome']) for _, item in useful]
    target_small = compact(target)
    payload = parent['affine_port_lift']
    base = payload['parent']['variables']
    report = dict(status='conditional_two_count_augmentation_running', maximum_known_counts=5,
        geometry_uses_no_SAT_or_MILP=True, complete_selector_projection_per_difference=True,
        differences_tested=0, differences_surviving=0, difference_families={},
        seeds=[], range_records=[], zero_selector_kernel_variants_NOT_exhausted=True,
        scope='Only the recorded finite difference hypotheses and representative range labels; NOT a general QUBO lower bound.')
    memo = {mask: dict(status='existing_verified_count', form=item['form'])
            for mask, item in useful if item['form'] is not None}
    range_calls = 0
    def recover(mask):
        nonlocal range_calls
        if mask in memo:
            return memo[mask]
        left = deadline-time.monotonic()
        if left < .2 or range_calls >= 20:
            return dict(status='range_scout_budget_NOT_infeasibility', form=None)
        range_calls += 1
        result = solve_range(range_problem, tuple(mask >> j & 1 for j in range(n)), seconds=min(3, left))
        lines = result.pop('proof_lines', None)
        if lines is not None:
            path = output.with_name(output.stem+'.two_range_mask'+str(mask)+'.drup')
            path.write_text('\n'.join(lines)+'\n')
            result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        if result['form'] is not None and not verify(range_problem, tuple(mask >> j & 1 for j in range(n)), result['form']):
            raise ValueError('conditional count failed independent full-care range replay')
        memo[mask] = result
        report['range_records'].append(dict(mask=mask, result=result))
        return result
    wire_masks = ()
    if wire_differences:
        from compiler.majority_polarity_ports import orbit_wires
        available, added, audit = orbit_wires(parent, list(map(int, words)))
        masks = set()
        for port in (*available, *added):
            mask = sum((int(v) & 1) << i for i, v in port['form']['terms'])
            if clique(rows, mask):
                raise ValueError('declared free Boolean wire is not in the complete quadratic zero set')
            masks.add(mask)
        wire_masks = tuple(sorted(masks))
        report.update(free_Boolean_wire_masks=len(wire_masks), free_wire_audit=audit)
    def wire_candidates():
        for order in range(1, 5):
            for group in combinations(wire_masks, order):
                difference = 0
                for mask in group:
                    difference ^= mask
                yield difference, 'free_Boolean_wire_order'+str(order)
    seen, tried = set(), set()
    hypotheses = chain(two_count_differences(n, base, payload['phase'], [mask for mask, _ in useful]), wire_candidates())
    for difference, label in hypotheses:
        if time.monotonic() >= deadline or len(seen) >= (2000000 if wire_differences else 300000):
            break
        if not difference or difference in seen:
            continue
        seen.add(difference)
        report['differences_tested'] += 1
        report['difference_families'][label] = report['difference_families'].get(label, 0)+1
        solution = family(rows, template_syndromes, target_small, difference, maximum_known=5)
        if solution is None or not solution['representatives']:
            continue
        report['differences_surviving'] += 1
        candidates = sorted(solution['representatives'], key=lambda w: ((w >> n).bit_count(),
            (w & ((1 << n)-1)).bit_count()+((w & ((1 << n)-1)) ^ difference).bit_count()))
        for word in candidates[:8]:
            a = word & ((1 << n)-1)
            b = a ^ difference
            selected = [i for i in range(len(useful)) if word >> (n+i) & 1]
            signature = (min(a, b), max(a, b), tuple(selected))
            if signature in tried:
                continue
            tried.add(signature)
            value = clique(rows, a) ^ clique(rows, b)
            for i in selected:
                value ^= template_syndromes[i]
            if value != target_small or len(selected) > 5:
                raise ValueError('conditional full-target GF2 identity failed')
            seed = dict(difference=difference, difference_family=label, new_masks=[a, b],
                        selected_known_masks=[useful[i][0] for i in selected], fits=[])
            forms = []
            for mask in (a, b, *(useful[i][0] for i in selected)):
                result = recover(mask)
                seed['fits'].append(dict(mask=mask, result=result))
                if result['form'] is None:
                    break
                forms.append(result['form'])
            if len(report['seeds']) < 40:
                report['seeds'].append(seed)
            if len(forms) == 2+len(selected):
                point, complement, rank = scored_candidate(parent, words, A, affine, carry, forms)
                report.update(status='exact_conditional_count_augmentation_found_REQUIRES_whole_leaf_replay',
                              rank=list(rank), range_calls=range_calls)
                return gauged_lift(point, complement), report
            if time.monotonic() >= deadline:
                break
    report.update(status='finite_conditional_two_count_scout_finished_NOT_general_infeasibility',
                  range_calls=range_calls)
    return None, report


def run(output, seconds=80, alternate_parent=False, phase_templates=False, augment_one=False, augment_two=False,
        wire_differences=False):
    if output.exists() or not 20 <= seconds <= 120 or sha(SHARED_CATALOG) != 'e5f6e5c91350db9b8ab075b49a93d95d3ce62bfaa2c5a1ce44482c2278865f3d':
        raise ValueError('fresh reviewed current-parent template transfer required')
    start = time.monotonic()
    payload = json.loads(SHARED_CATALOG.read_bytes())
    if alternate_parent:
        parent_source = ROOT/'research_results/compact_campaign_20261001/round2032/retirements.json'
        row = next(r for r in json.loads(parent_source.read_bytes())['records'] if r['label'] == 'original6')
        parent = copy.deepcopy(row['candidate'])
        parent['verification'] = verify_shared_leaf_certificate(parent)
        parent_source_description = dict(path=parent_source.relative_to(ROOT).as_posix(), sha256=sha(parent_source))
    else:
        parent = compile_shared_inverse_leaf(16384)
        parent_source_description = dict(path=SHARED_CATALOG.relative_to(ROOT).as_posix(), sha256=sha(SHARED_CATALOG))
    baseline = next(p for p in payload['entries'] if p['modulus'] == 32768)
    teacher = baseline['affine_port_lift']
    old_parent = teacher['parent']
    old_payload = old_parent['affine_port_lift']
    current_payload = parent['affine_port_lift']
    if (old_payload.get('post_transforms') or current_payload.get('post_transforms')
            or inverse_leaf_fingerprint(old_payload['parent']) != inverse_leaf_fingerprint(current_payload['parent'])):
        raise ValueError('teacher and compact parent do not have the required common raw base')
    base = old_payload['parent']['variables']
    n = parent['variables']
    zeros, columns, carry = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    target = affine.reduce(carry)[0]
    problem = prepare_range(B)
    bank = {}
    for j, cell in enumerate(teacher['cells']):
        form = cell_form(cell, old_parent['variables'])
        if any(v % 2 for v in form[base+1:]):
            raise ValueError('an old next-count odd coefficient needs an unavailable non-base coordinate')
        mask = sum((v & 1) << i for i, v in enumerate(form[1:base+1]))
        bank.setdefault(mask, dict(origins=[], form=None))['origins'].append('old_next_count'+str(j))
    gauge = current_payload.get('coordinate_complement', 0)
    for j, cell in enumerate(old_payload['cells']):
        raw = cell_form(cell, base)
        form = [raw[0]+sum(v*(gauge >> i & 1) for i, v in enumerate(raw[1:]))]
        form += [v*(1-2*(gauge >> i & 1)) for i, v in enumerate(raw[1:])]
        form += [0]*(n-base)
        mask = sum((v & 1) << i for i, v in enumerate(form[1:]))
        if not verify(problem, tuple(mask >> i & 1 for i in range(n)), tuple(form)):
            raise ValueError('known old-base count failed actual compact-parent range replay')
        item = bank.setdefault(mask, dict(origins=[], form=None))
        item['origins'].append('known_base_count'+str(j))
        item['form'] = form
    if phase_templates:
        old_phase, new_phase = old_payload['phase'], current_payload['phase']
        if len(old_phase) != base+1 or len(new_phase) != base+1:
            raise ValueError('phase templates must live in the common raw base')
        for label, values in (('old_high_phase', old_phase), ('new_high_phase', new_phase),
                              ('phase_difference', [a ^ b for a, b in zip(old_phase, new_phase)])):
            mask = sum((v & 1) << i for i, v in enumerate(values[1:]))
            bank.setdefault(mask, dict(origins=[], form=None))['origins'].append(label)
    for mask, item in bank.items():
        S = B@np.asarray([mask >> i & 1 for i in range(n)], dtype=np.int64)
        item['syndrome'] = affine.reduce(bit_column((S*(S-1)//2) % 2))[0]
    useful = [(mask, item) for mask, item in bank.items() if item['syndrome']]
    if len(useful) > 16:
        raise ValueError('bounded16-template exact syndrome-cover enumeration required')
    covers = []
    all_cover_sizes = []
    for word in range(1 << len(useful)):
        value = 0
        for i, (_, item) in enumerate(useful):
            if word >> i & 1:
                value ^= item['syndrome']
        if value == target:
            indices = [i for i in range(len(useful)) if word >> i & 1]
            all_cover_sizes.append(len(indices))
            if len(indices) <= 8:
                covers.append(indices)
    covers.sort(key=lambda ids: (len(ids), sum(useful[i][1]['form'] is None for i in ids), ids))
    report = dict(status='next_count_parity_template_transfer_running', source_catalog_sha256=sha(SHARED_CATALOG),
        parent_fingerprint=inverse_leaf_fingerprint(parent), teacher_parent_fingerprint=inverse_leaf_fingerprint(old_parent),
        parent_source=parent_source_description, alternate_parent=alternate_parent, phase_templates=phase_templates,
        common_raw_base_variables=base, parent_variables=n, complete_parent_rows=len(B),
        exact_minor_denominator=problem['denominator'], bank_templates=len(bank), nonaffine_templates=len(useful),
        exact_syndrome_covers_with_at_most8=len(covers),
        target_in_template_span=not bool(BinarySpan(tuple(item['syndrome'] for _, item in useful)).reduce(target)[0]),
        algebraic_minimum_count_in_THIS_bank=min(all_cover_sizes, default=None),
        range_records=[], evaluated_covers=[], candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    import gurobipy as gp
    solve_start = time.monotonic()
    best_rank = None
    best = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for cover in covers:
            if time.monotonic()-solve_start >= seconds:
                break
            good = True
            for i in cover:
                mask, item = useful[i]
                if item['form'] is None and 'range' not in item:
                    left = seconds-(time.monotonic()-solve_start)
                    if left < .2:
                        good = False
                        break
                    parity = tuple(mask >> j & 1 for j in range(n))
                    result = (solve_range(problem, parity, seconds=min(5, left)) if problem['denominator'] == 1
                              else fit(problem, parity, env, seconds=min(4, left)))
                    result.pop('proof_lines', None)
                    item['range'] = result
                    item['form'] = result['form']
                    report['range_records'].append(dict(mask=mask, origins=item['origins'], result=result))
                    atomic_json(output, report)
                if item['form'] is None:
                    good = False
                    break
            if not good:
                continue
            forms = [useful[i][1]['form'] for i in cover]
            point, complement, rank = scored_candidate(parent, words, A, affine, carry, forms)
            report['evaluated_covers'].append(dict(masks=[useful[i][0] for i in cover], rank=list(rank), gauge=complement))
            if best_rank is None or rank < best_rank:
                best_rank = rank
                best = gauged_lift(point, complement)
        if augment_one and (best is None or best['variables'] > 43) and problem['denominator'] == 1:
            point, augmented = augment_one_count(parent, words, B, A, affine, carry, target, useful,
                problem, solve_start+seconds, output)
            report['augmentation'] = augmented
            if point is not None and (best_rank is None or shared_leaf_rank(point) < best_rank):
                best, best_rank = point, shared_leaf_rank(point)
        if augment_two and (best is None or best['variables'] > 43) and problem['denominator'] == 1:
            point, augmented = augment_two_counts(parent, words, B, A, affine, carry, target, useful,
                problem, solve_start+seconds, output, wire_differences)
            report['two_count_augmentation'] = augmented
            if point is not None and (best_rank is None or shared_leaf_rank(point) < best_rank):
                best, best_rank = point, shared_leaf_rank(point)
    if best is not None:
        best['verification'] = verify_shared_leaf_certificate(best)
        best['metrics'] = metrics(best)
        if shared_leaf_rank(best) != best_rank or best['verification']['unit_pairs'] != 16384:
            raise ValueError('transferred next-width count leaf failed complete typed arithmetic replay')
        report['candidate'] = best
        report['strict_catalog_improvement'] = shared_leaf_rank(best) < shared_leaf_rank(baseline)
    report.update(status='finite_next_count_template_transfer_finished', seconds=time.monotonic()-start,
                  search_seconds=time.monotonic()-solve_start)
    atomic_json(output, report)
    print('NEXT_COUNT_TEMPLATE_TRANSFER', None if best is None else (best['variables'], best['metrics']),
          'min_count', report['algebraic_minimum_count_in_THIS_bank'], 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=80)
    p.add_argument('--alternate-parent', action='store_true')
    p.add_argument('--phase-templates', action='store_true')
    p.add_argument('--augment-one', action='store_true')
    p.add_argument('--augment-two', action='store_true')
    p.add_argument('--wire-differences', action='store_true')
    a = p.parse_args()
    run(a.output, a.seconds, a.alternate_parent, a.phase_templates, a.augment_one, a.augment_two,
        a.wire_differences)
