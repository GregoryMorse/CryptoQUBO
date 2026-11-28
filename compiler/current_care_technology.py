"""Adapt the existing symplectic/care-kernel engine to current typed charts.

Actual physical outputs are charged. Five/seven-input counters reuse a high
bit ONLY after full integer-affine interpolation;otherwise it is a real
second helper port. Fixed-bank failures and heuristic budgets are not UNSAT.
"""
from itertools import combinations
from random import Random
import time
import numpy as np
from compiler.quadratic_carry_chart import prepare_full_care, find_anchor, factor_quadratic
from scripts.probe_carry_quadratic_rank import relation_coset, matrix_rows, rank, gate_bank_for_rowspace
from scripts.probe_residual_rank_root_carry import descend_coset, gate_plane
from scripts.synthesize_symplectic_counter_carry import counter_subtractions
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def pack(values):
    values = np.asarray(values, dtype=np.uint8)
    return int.from_bytes(np.packbits(values, bitorder='little').tobytes(), 'little')


def counter_planes(columns):
    if len(columns) not in (5, 7):
        raise ValueError('five/seven Boolean truth columns required')
    low = middle = high = 0
    for value in columns:
        c0 = low & value; low ^= value
        c1 = middle & c0; middle ^= c0; high ^= c1
    return middle, high


def seven_planes(columns):
    if len(columns) != 7:
        raise ValueError('exactly seven Boolean truth columns required')
    return counter_planes(columns)


def search(B, carry, input_forms, *, seconds=40, maximum_outputs=6, seed=2176,
           counter_limit=20, branch_limit=10, allow_rank_neutral=True, maximum_nodes=4000,
           beam_width=24, seed_codes=(), allow_counter_flattening=True, count_form_seeds=()):
    started = time.monotonic(); deadline = started+seconds; B = np.asarray(B, dtype=np.int64)
    if (not 1 <= seconds <= 120 or not 1 <= maximum_outputs <= 8 or not 1 <= counter_limit <= 40
            or not 1 <= branch_limit <= 20 or not 1 <= maximum_nodes <= 10000 or not 1 <= beam_width <= 64
            or B.ndim != 2 or not 1 <= B.shape[1] <= 40
            or not 1 <= len(B) <= 8192 or np.any((B != 0) & (B != 1))
            or type(carry) is not int or carry < 0 or carry.bit_length() > len(B)):
        raise ValueError('bounded exact current-care technology search required')
    n = B.shape[1]; full = (1 << len(B))-1; A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    physical = list(map(pack, B.T)); affine = BinarySpan(tuple([full, *physical]))
    if len(affine.basis) != n+1:
        raise ValueError('independent physical-affine source chart required')
    source_words = {sum(int(v) << i for i, v in enumerate(row)) for row in B}
    antipodal = all((word ^ ((1 << n)-1)) in source_words for word in source_words)
    roots = []; columns = []; seen_forms = set()
    for original in input_forms:
        f = tuple(original)
        if len(f) != n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('literal bounded parent-only Boolean input form required')
        f = min(f, (1-f[0], *[-v for v in f[1:]]))
        if f in seen_forms:
            continue
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('technology input is not INTEGER Boolean on complete care')
        seen_forms.add(f); roots.append((f[0], f[1:])); columns.append(pack(values))
    if not 1 <= len(roots) <= 320:
        raise ValueError('bounded verified free-root pool required')
    pairs = list(combinations(range(n), 2))
    quadratic = [affine.reduce(physical[i] & physical[j])[0] for i, j in pairs]
    target = affine.reduce(carry)[0]
    rem, initial, kernel, dimension = relation_coset(quadratic, target)
    report = dict(status='bounded_current_technology_NOT_infeasibility', input_roots=len(roots),
        quadratic_quotient_dimension=dimension, quadratic_care_kernel_dimension=len(kernel),
        maximum_outputs=maximum_outputs, nodes=0, counter_planes=0, counter_high_tests=0,
        counter_high_free=0, counter_polarities_checked=0, anchor_attempts=[], trace=[], witness=None,
        complete_gate_or_QUBO_search=False, source_positivity_NOT_assumed_from_care_only=True,
        allow_rank_neutral=allow_rank_neutral, neutral_candidates_screened=0, rank_neutral_moves=0,
        maximum_nodes=maximum_nodes, maximum_same_cost_refinements=2, node_depth_census={},
        dead_end_prunes=0, counter_arity_census={}, antipodal_care=antipodal,
        free_counter_care_relations=0, counter5_high_reuse_structurally_excluded=0,
        allow_counter_flattening=allow_counter_flattening, counter_count_flattening_tests=0,
        counter_count_flattening_hits=0, counter_count_flattening_seconds=0.,
        counter_count_flattening_diagnostics=[],
        scheduler='physical_output_cost_layers_with_prefix_diversity', beam_width=beam_width, beam_layers=[])
    if rem:
        return dict(report, status='carry_outside_THIS_one_layer_quadratic_span', seconds=time.monotonic()-started)
    problem = prepare_full_care(B); report['minor_denominator'] = problem['denominator']
    K = [matrix_rows(v, n) for v in kernel]; rng = Random(seed); visited = {}; high_cache = {}; flat_cache = {}
    from compiler.integer_count_range import verify as verify_count
    seeds_to_replay = tuple(tuple(f) for f in count_form_seeds)
    if len(seeds_to_replay) > 64:
        raise ValueError('bounded independently recovered count seeds required')
    for f in seeds_to_replay:
        parity = tuple(v & 1 for v in f[1:])
        if not verify_count(problem, parity, f):
            raise ValueError('count seed failed full-source integer range/parity replay')
        flat_cache[parity] = list(f)
    report['independently_replayed_count_form_seeds'] = len(seeds_to_replay)
    flattening_budget = min(8., seconds/4)
    frontier = [{} for _ in range(maximum_outputs)]
    sample = np.asarray(sorted(set([*problem['minor_rows'], *range(0, len(B), max(1, len(B)//128))])), dtype=int)
    def high_form(truth):
        key = min(truth, truth ^ full); flip = key != truth
        if key not in high_cache:
            report['counter_high_tests'] += 1
            minor = np.asarray([key >> i & 1 for i in problem['minor_rows']], dtype=np.int64)
            numerator = problem['numerator'] @ minor; D = problem['denominator']; f = None
            if not np.any(numerator % D):
                candidate = numerator//D
                values = np.unpackbits(np.frombuffer(key.to_bytes((len(B)+7)//8, 'little'), dtype=np.uint8),
                                       bitorder='little')[:len(B)]
                if (np.array_equal(A[sample] @ candidate, values[sample])
                        and np.array_equal(A @ candidate, values)):
                    f = list(map(int, candidate))
            if len(high_cache) < 20000:
                high_cache[key] = f
        else:
            f = high_cache[key]
        if f is not None and flip:
            f = [1-f[0], *[-v for v in f[1:]]]
        return f
    def finish(cells):
        output = 0
        for cell in cells:
            values = A @ np.asarray(cell['form'], dtype=np.int64)
            if cell['weights'] == [2]:
                if np.any((values < 0) | (values > 3)):
                    raise ValueError('one-output technology cell lost complete-care range')
                output ^= pack(values//2)
            elif cell['weights'] == [2, 4] and cell['decoder_mask'] == [1, 0]:
                if np.any((values < 0) | (values > 7)):
                    raise ValueError('two-output counter lost complete-care range')
                output ^= pack(values//2 % 2)
            else:
                raise ValueError('unreviewed technology block')
        rem, phase = affine.reduce(carry ^ output)
        if rem:
            raise ValueError('technology path failed full arithmetic-carry phase replay')
        if len(report['trace']) < 60:
            report['trace'].append(dict(rank=0, outputs=sum(len(c['weights']) for c in cells),
                                        node=report['nodes'], terminal_full_care_identity=True))
        return dict(blocks=cells, physical_output_cost=sum(len(c['weights']) for c in cells),
            genuine_auxiliary_outputs=sum(sum(v == 0 for v in c['decoder_mask']) for c in cells),
            phase=[phase >> i & 1 for i in range(n+1)], full_care_carry_identity_verified=True,
            global_cell_nonnegativity_by_integer_roots=True,
            NOT_a_compiled_modular_leaf_until_parent_and_portable_proof_replay=True)
    def plane_check(plane, truth):
        value = 0
        for i, col in enumerate(quadratic):
            if plane >> i & 1:
                value ^= col
        if value != affine.reduce(truth)[0]:
            raise ValueError('technology plane failed independent full-care parity identity')
    def dispatch(code, cells, cost, depth):
        if not code:
            return finish(cells)
        if cost >= maximum_outputs:
            report['dead_end_prunes'] += 1; return None
        bucket = frontier[cost]
        if code not in bucket and len(bucket) < 4000:
            bucket[code] = (cells, depth)
        elif len(bucket) >= 4000:
            report['beam_candidate_guard_NOT_infeasibility'] = True
        return None
    def visit(code, cells, cost, depth=0, refinements=0):
        if code == 0:
            return finish(cells)  # preserve a valid incumbent even at the time boundary.
        if time.monotonic() >= deadline or report['nodes'] >= maximum_nodes:
            return None
        if cost >= maximum_outputs:
            report['dead_end_prunes'] += 1; return None
        key = (code, len(roots))
        if visited.get(key, maximum_outputs+1) <= cost:
            return None
        visited[key] = cost; report['nodes'] += 1; rows = matrix_rows(code, n); r = rank(rows)
        report['node_depth_census'][str(cost)] = report['node_depth_census'].get(str(cost), 0)+1
        if len(report['trace']) < 60:
            report['trace'].append(dict(rank=r, outputs=cost, node=report['nodes']))
        if not r:
            return finish(cells)
        # Preserve counter-friendly representatives before rank/NNZ descent.
        if r >= 4:
            counter_options = ((arity, indices, plane) for arity in (7, 5) if r >= arity-1
                for indices, plane in counter_subtractions(rows, roots, deadline=deadline,
                                                           maximum=counter_limit, arity=arity))
            for arity, indices, plane in counter_options:
                report['counter_planes'] += 1
                report['counter_arity_census'][str(arity)] = report['counter_arity_census'].get(str(arity), 0)+1
                forms = [[roots[i][0], *roots[i][1]] for i in indices]
                truths = [columns[i] for i in indices]; canonical_low, _ = counter_planes(truths)
                plane_check(plane, canonical_low); block = None
                if not affine.reduce(canonical_low)[0]:
                    # This plane is an EXACT care relation modulo physical
                    # phase. Use it as free representative movement,not as
                    # a pointless newly allocated semantic/helper output.
                    report['free_counter_care_relations'] += 1
                    found = visit(code ^ plane, cells, cost, depth, refinements+1)
                    if found is not None:
                        return found
                    continue
                # On antipodal care,a nontrivial5-counter low bit cannot
                # have an integer-affine Boolean high bit: if S has center5
                # and high has center1,S-4high has center1 and lies0..3,
                # forcing its upper bit constant. Constant high cases also
                # force constant low. Literal complements preserve the
                # non-affine low class,so this covers all polarities.
                structural_no_reuse = arity == 5 and antipodal and all(v not in (0, full) for v in truths)
                if structural_no_reuse:
                    report['counter5_high_reuse_structurally_excluded'] += 1
                for polarity in (() if structural_no_reuse else range(1 << arity)):
                    if time.monotonic() >= deadline:
                        break
                    report['counter_polarities_checked'] += 1
                    chosen = [v ^ (full if polarity >> i & 1 else 0) for i, v in enumerate(truths)]
                    low, high = counter_planes(chosen); existing = high_form(high)
                    if existing is not None:
                        chosen_forms = [[1-f[0], *[-v for v in f[1:]]] if polarity >> i & 1 else f
                                        for i, f in enumerate(forms)]
                        total = [sum(f[i] for f in chosen_forms)-4*existing[i] for i in range(n+1)]
                        block = dict(form=total, weights=[2], decoder_mask=[1], kind=f'counter{arity}_free_high',
                                     high_form=existing, input_forms=chosen_forms, input_polarity=polarity)
                        report['counter_high_free'] += 1; plane_check(plane, low)
                        free = tuple(existing); free = min(free, (1-free[0], *[-v for v in free[1:]]))
                        if free not in seen_forms and len(roots) < 320:
                            seen_forms.add(free); roots.append((free[0], free[1:])); columns.append(
                                high if tuple(existing) == free else high ^ full)
                            report.setdefault('new_free_high_readout_forms', []).append(list(free))
                        break
                if block is None and allow_counter_flattening:
                    total = [sum(f[i] for f in forms) for i in range(n+1)]
                    parity = tuple(v & 1 for v in total[1:])
                    left = min(deadline-time.monotonic(),
                               flattening_budget-report['counter_count_flattening_seconds'])
                    if parity not in flat_cache and left >= .2:
                        from compiler.counter_count_flattening import flatten
                        fitted = flatten(problem, total, boolean_forms=[[c, *row] for c, row in roots],
                                         seconds=min(.4, left))
                        flat_cache[parity] = fitted['form']
                        report['counter_count_flattening_tests'] += 1
                        report['counter_count_flattening_seconds'] += fitted['seconds']
                        report['counter_count_flattening_diagnostics'].append(fitted)
                    fitted_form = flat_cache.get(parity)
                    if fitted_form is not None:
                        flattened_truth = pack((A @ np.asarray(fitted_form, dtype=np.int64))//2)
                        plane_check(plane, flattened_truth)
                        block = dict(form=fitted_form, weights=[2], decoder_mask=[1],
                                     kind=f'counter{arity}_flattened_count', input_forms=forms,
                                     same_variable_coefficient_parities_verified=True)
                        report['counter_count_flattening_hits'] += 1
                if block is None:
                    block = dict(form=[sum(f[i] for f in forms) for i in range(n+1)],
                        weights=[2, 4], decoder_mask=[1, 0], kind=f'counter{arity}_GENUINE_high_helper', input_forms=forms)
                charge = len(block['weights'])
                if cost+charge <= maximum_outputs:
                    found = dispatch(code ^ plane, [*cells, block], cost+charge, depth+1)
                    if found is not None:
                        return found
        if time.monotonic() >= deadline:
            return None
        bank, _, _ = gate_bank_for_rowspace(rows, roots); options = []
        for cell in bank.values():
            plane = gate_plane(cell, roots, n); remaining = code ^ plane
            if rank(matrix_rows(remaining, n)) != r-2:
                continue
            forms = [[roots[i][0], *roots[i][1]] for i in cell['indices']]
            truth = columns[cell['indices'][0]] & columns[cell['indices'][1]]
            if cell['kind'] == 'majority':
                truth ^= (columns[cell['indices'][0]] & columns[cell['indices'][2]]) ^ (
                          columns[cell['indices'][1]] & columns[cell['indices'][2]])
            plane_check(plane, truth)
            block = dict(form=[sum(f[i] for f in forms) for i in range(n+1)], weights=[2],
                         decoder_mask=[1], kind=cell['kind'], input_forms=forms)
            options.append((cell['cost'], remaining, block))
        for _, remaining, block in sorted(options, key=lambda v: (v[0], v[1]))[:branch_limit]:
            found = dispatch(remaining, [*cells, block], cost+1, depth+1)
            if found is not None:
                return found
        if r == 2 and time.monotonic() < deadline-.11:
            factors, _, _ = factor_quadratic(rows, 0)
            a, b = factors[0]; anchored = find_anchor(problem, B, a, b,
                seconds=min(.5, deadline-time.monotonic()))
            report['anchor_attempts'].append(anchored)
            if anchored['input_forms'] is not None:
                forms = anchored['input_forms']
                block = dict(form=[sum(f[i] for f in forms) for i in range(n+1)], weights=[2],
                    decoder_mask=[1], kind='targeted_anchor_MAJ', input_forms=forms)
                return finish([*cells, block])
        # Two input roots in the SAME rowspace coset and a third outside
        # produce a rank-neutral majority move. Requiring strict descent
        # excludes real small circuits (see the explicit seven-edge test).
        if allow_rank_neutral and cost+1 < maximum_outputs and time.monotonic() < deadline:
            image = BinarySpan(tuple(rows)); classes = {}; masks = []
            for i, (_, row) in enumerate(roots):
                mask = sum((v & 1) << j for j, v in enumerate(row)); masks.append(mask)
                remainder, _ = image.reduce(mask); classes.setdefault(remainder, []).append(i)
            seen_triples = set(); neutral = []; groups = list(classes.values()); rng.shuffle(groups)
            for group in groups:
                if len(group) < 2:
                    continue
                outsiders = [i for i in range(len(roots)) if i not in group]; rng.shuffle(outsiders)
                for i, j in combinations(group, 2):
                    for k in outsiders:
                        if time.monotonic() >= deadline or len(neutral) >= branch_limit*4:
                            break
                        indices = tuple(sorted((i, j, k)))
                        if indices in seen_triples:
                            continue
                        seen_triples.add(indices); report['neutral_candidates_screened'] += 1
                        u, v = masks[i] ^ masks[k], masks[j] ^ masks[k]
                        changed = tuple(row ^ (v if u >> axis & 1 else 0) ^ (u if v >> axis & 1 else 0)
                                        for axis, row in enumerate(rows))
                        if rank(changed) != r:
                            continue
                        cell = dict(kind='majority', indices=indices)
                        plane = gate_plane(cell, roots, n); remaining = code ^ plane
                        a, b, c = (columns[t] for t in indices)
                        plane_check(plane, (a & b) ^ (a & c) ^ (b & c))
                        forms = [[roots[t][0], *roots[t][1]] for t in indices]
                        block = dict(form=[sum(f[axis] for f in forms) for axis in range(n+1)],
                            weights=[2], decoder_mask=[1], kind='rank_neutral_majority', input_forms=forms)
                        neutral.append((remaining.bit_count(), sum(sum(map(abs, f)) for f in forms), remaining, block))
                    if time.monotonic() >= deadline or len(neutral) >= branch_limit*4:
                        break
                if time.monotonic() >= deadline or len(neutral) >= branch_limit*4:
                    break
            for _, _, remaining, block in sorted(neutral, key=lambda v: v[:3])[:branch_limit]:
                report['rank_neutral_moves'] += 1
                found = dispatch(remaining, [*cells, block], cost+1, depth+1)
                if found is not None:
                    return found
        if kernel and refinements < 2 and time.monotonic() < deadline:
            alternate, _, _ = descend_coset(code, K, kernel, n, rng, min(deadline, time.monotonic()+.06), restarts=1)
            if alternate != code:
                return visit(alternate, cells, cost, depth, refinements+1)
        return None
    seeds = {initial}
    for candidate in seed_codes:
        if type(candidate) is not int or not 0 <= candidate < 1 << len(quadratic):
            raise ValueError('literal source-bound quadratic seed required')
        value = 0
        for i, col in enumerate(quadratic):
            if candidate >> i & 1:
                value ^= col
        if value != target:
            raise ValueError('quadratic teacher seed uses another actual source')
        seeds.add(candidate)
    for _ in range(8):
        candidate = initial
        if kernel:
            for j in rng.sample(range(len(kernel)), min(len(kernel), rng.randrange(1, 5))):
                candidate ^= kernel[j]
        seeds.add(candidate)
    for code in seeds:
        immediate = dispatch(code, [], 0, 0)
        if immediate is not None:
            return dict(report, status='exact_full_care_current_technology_identity', witness=immediate,
                        final_input_roots=len(roots), seconds=time.monotonic()-started)
    for cost, candidates in enumerate(frontier):
        if time.monotonic() >= deadline:
            break
        groups = {}
        for code, (cells, depth) in candidates.items():
            prefix = None if not cells else (cells[0]['kind'], tuple(cells[0]['form']), tuple(cells[0]['decoder_mask']))
            groups.setdefault(prefix, []).append((rank(matrix_rows(code, n)), code.bit_count(), code, cells, depth))
        ordered = []
        for group in groups.values():
            group.sort(key=lambda v: v[:3])
        queues = sorted(groups.values(), key=lambda group: group[0][:3])
        while queues and len(ordered) < beam_width:
            next_queues = []
            for group in queues:
                ordered.append(group.pop(0))
                if group:
                    next_queues.append(group)
                if len(ordered) >= beam_width:
                    break
            queues = next_queues
        report['beam_layers'].append(dict(outputs=cost, candidates=len(candidates), first_cell_groups=len(groups),
                                         selected=len(ordered)))
        for _, _, code, cells, depth in ordered:
            if time.monotonic() >= deadline:
                break
            found = visit(code, cells, cost, depth)
            if found is not None:
                report.update(status='exact_full_care_current_technology_identity', witness=found); break
        if report['witness'] is not None:
            break
    report['final_input_roots'] = len(roots)
    report['seconds'] = time.monotonic()-started
    return report
