"""Exact high-orbit contraction of fixed-Q, fixed-trace affine recharting.

For M=2**r, r>=6, H=(M/8)Z/M preserves every unit trace u+u**-1.
Moreover H is the intersection of ALL trace-fiber root-difference sets:
the trace-2 fiber forces valuation >=ceil(r/2); the trace of 3 has
v2(u**-1-u)=3, so a common difference must have valuation >=r-3.

When three energy-free and trace-free source axes span H, completeness
forces any new weights on those axes to span the SAME H. Canonicalizing
them loses no complete decoder, nor any COPY-cost improvement. Matching
then takes place on the free-axis-zero representatives (64 times fewer
assignment choices). High lifts of all other coefficients are unrestricted
H translations, so their minimum COPY costs can be computed exactly.

This is an exhaustive reduction ONLY for this fixed Q and fixed trace.
It is neither a new physical state count nor a linear-size QUBO compiler.
"""
from __future__ import annotations
import argparse
from itertools import combinations
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_balanced_shared_rechart import affine_parity_kernel, rechart_domain
from scripts.search_equal_sum_fiber_rechart import matching_geometry
from scripts.search_inversion_orbit_rechart import orbit_decoder
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, verify_shared_leaf


def trace_difference_intersection(modulus):
    """Independent finite control for the all-width arithmetic lemma."""
    if not 64 <= modulus <= 8192 or modulus & (modulus - 1):
        raise ValueError('bounded dyadic trace census required')
    groups = {}
    for unit in range(1, modulus, 2):
        groups.setdefault((unit + pow(unit, -1, modulus)) % modulus, []).append(unit)
    common = set(range(modulus))
    for roots in groups.values():
        common.intersection_update((a - b) % modulus for a in roots for b in roots)
    return common


def contracted_domain(source, domain=None):
    m = source['modulus']; n = source['variables']; step = m // 8
    if not 128 <= m <= 4096 or m & (m - 1):
        raise ValueError('finite contraction limited to cached dyadic sources128..4096')
    if domain is None:
        domain = rechart_domain(source, 8)
    q = source['coefficients']
    if len(q) != n + n * (n - 1) // 2 + 1:
        raise ValueError('linear, lexicographic quadratic, constant-last order required')
    incident = [bool(q[i]) for i in range(n)]
    for coefficient, (i, j) in zip(q[n:-1], combinations(range(n), 2)):
        if coefficient:
            incident[i] = incident[j] = True
    free = tuple(i for i in range(n) if not incident[i])
    if len(free) != 3:
        raise ValueError('exactly three QUBO-free axes required')
    if any((source['left_weights'][i] + source['right_weights'][i]) % m for i in free):
        raise ValueError('free axes must also preserve the decoder trace')
    free_weights = tuple(source['right_weights'][i] for i in free)
    subset = {sum(w for i, w in enumerate(free_weights) if word >> i & 1) % m for word in range(8)}
    if subset != set(range(0, m, step)):
        raise ValueError('free axes must span the eight-element high subgroup bijectively')
    mask = sum(1 << i for i in free)
    zero_words = set(map(int, domain['words']))
    keep = np.flatnonzero((domain['words'] & np.uint64(mask)) == 0)
    if len(keep) != m // 16 or any(word | lift not in zero_words for word in map(int, domain['words'][keep])
                                 for lift in (sum(1 << free[i] for i in range(3) if t >> i & 1) for t in range(8))):
        raise ValueError('complete free cube is required, not a selected section')
    axes = tuple(i for i in range(n) if i not in free)
    bits = domain['bits'][keep][:, axes]
    words = [sum(int(bit) << i for i, bit in enumerate(row)) for row in bits]
    rank, _ = affine_parity_kernel(words, len(axes) + 1)
    if rank != len(axes) + 1:
        raise ValueError('odd affine minor needed for the complete modulo4 phase grammar')
    y = domain['y'][keep] % step
    if set(map(int, y)) != set(range(1, step, 2)):
        raise ValueError('each low unit must have exactly one prefix')
    trace = (domain['x'][keep] + domain['y'][keep]) % m
    x = (trace - y) % m
    if np.any(x * y % m != 1):
        raise AssertionError('high-subgroup trace invariance failed')
    prefix = dict(words=np.asarray(words, dtype=np.uint64), bits=bits,
                  chart=np.column_stack((np.ones(len(bits), dtype=np.int64), bits)), x=x, y=y)
    geometry = matching_geometry(prefix, m)
    return dict(prefix=prefix, geometry=geometry, axes=axes, free=free, step=step,
                parity_rank=rank, source_zero_count=len(domain['words']),
                source_assignment_choices=sum(len(rows) ** 2 for rows in matching_geometry(domain, m)['groups']))


def minimum_high_lift_decoder(source, contracted, phase):
    """Exact cheapest full decoder for the selected low decoder.

    A coefficient's high lift translates within H, leaving its prefix's
    complete unit coset unchanged. No coordinate can be left as a hidden
    auxiliary: trace-zero coordinates get a nonzero opposite-weight pair.
    """
    m = source['modulus']; step = contracted['step']; axes = contracted['axes']
    C = step // 4
    if len(phase) != len(axes) + 1 or any(type(v) is not int or not 0 <= v < C for v in phase):
        raise ValueError('canonical integer prefix phase required')
    right = list(source['right_weights'])
    for index, value in zip(axes, phase[1:]):
        low = (int(source['right_weights'][index]) + 4 * value) % step
        total = (int(source['left_weights'][index]) + int(source['right_weights'][index])) % m
        if not total:
            right[index] = low if low else step
        elif not low:
            right[index] = 0
        elif low == total % step:
            right[index] = total
        else:
            right[index] = low
    offset = (int(source['right_offset']) + 4 * phase[0]) % step
    leaf = orbit_decoder(source, (offset, *map(int, right)))
    leaf.update(construction='exact_fixed_Q_trace_free_high_orbit_contracted_matching',
                canonical_free_axes=contracted['free'], high_subgroup_step=step,
                prefix_phase_coefficients=phase,
                contraction_complete_for_fixed_Q_and_fixed_trace=True)
    if leaf['auxiliary_bits']:
        raise AssertionError('high lift created a hidden auxiliary')
    return leaf


def odd_minor_inverse(matrix, modulus):
    """Integer-only Gauss-Jordan over Z/(2**k), with odd pivots."""
    a = [[int(v) % modulus for v in row] for row in matrix]
    n = len(a)
    if not n or any(len(row) != n for row in a) or modulus < 2 or modulus & (modulus-1):
        raise ValueError('square odd-minor matrix and dyadic modulus required')
    inverse = [[int(i == j) for j in range(n)] for i in range(n)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j] % 2), None)
        if pivot is None:
            raise ValueError('matrix has no unit determinant')
        a[j], a[pivot] = a[pivot], a[j]; inverse[j], inverse[pivot] = inverse[pivot], inverse[j]
        unit = pow(a[j][j], -1, modulus)
        a[j] = [v*unit % modulus for v in a[j]]; inverse[j] = [v*unit % modulus for v in inverse[j]]
        for i in range(n):
            if i != j:
                factor = a[i][j]
                a[i] = [(v-factor*w) % modulus for v, w in zip(a[i], a[j])]
                inverse[i] = [(v-factor*w) % modulus for v, w in zip(inverse[i], inverse[j])]
    result = np.asarray(inverse, dtype=np.int64)
    if not np.array_equal(np.asarray(matrix, dtype=np.int64) @ result % modulus, np.eye(n, dtype=np.int64)):
        raise AssertionError('exact modular inverse replay failed')
    return result


def copied_quality(leaf):
    """Exact disjoint COPY+two-fixed-offset-port score; tested against compiler."""
    n = leaf['variables']; q = leaf['coefficients']
    shared = [int(bool(a and b)) for a, b in zip(leaf['left_weights'], leaf['right_weights'])]
    copies = sum(shared)
    coefficients = [int(q[i])+shared[i] for i in range(n)] + [1]*copies
    coefficients += list(map(int, q[n:-1])) + [-2]*copies + [-1, int(q[-1])+1]
    return (n+copies+2, max(map(abs, coefficients)), sum(v != 0 for v in coefficients), sum(map(abs, coefficients)))


def enumeration_basis(contracted):
    """Choose a full odd minor, preferring rows with few possible root labels."""
    prefix = contracted['prefix']; C = contracted['step']//4
    options = [None]*len(prefix['words'])
    for rows in contracted['geometry']['groups']:
        for row in rows:
            options[int(row)] = tuple(sorted({int((prefix['y'][other]-prefix['y'][row])//4) % C for other in rows}))
    selected = []; basis = {}
    for i in sorted(range(len(options)), key=lambda i: (len(options[i]), i)):
        row = 1+2*int(prefix['words'][i])
        while row:
            pivot = (row & -row).bit_length()-1
            if pivot in basis:
                row ^= basis[pivot]
            else:
                basis[pivot] = row; selected.append(i); break
        if len(selected) == len(contracted['axes'])+1:
            break
    if len(selected) != len(contracted['axes'])+1:
        raise ValueError('full odd minor unavailable')
    inverse = odd_minor_inverse(prefix['chart'][selected], C)
    count = 1
    for i in selected:
        count *= len(options[i])
    if count > 2**24:
        raise ValueError('bounded exact enumeration seed count exceeded')
    return selected, options, inverse, count


def enumerate_decoders(source, output, *, seconds=60):
    """Complete exact replay when the contracted odd minor has few choices.

    Every candidate phase is uniquely determined by its selected-row labels,
    since the minor is invertible modulo C. Enumerating those labels is thus
    exhaustive, not a sample of bases or a numerical optimality assertion.
    """
    if not 1 <= seconds <= 90:
        raise ValueError('short bounded integer replay required')
    started = time.monotonic(); contracted = contracted_domain(source)
    selected, options, inverse, count = enumeration_basis(contracted)
    prefix = contracted['prefix']; C = contracted['step']//4; width = len(selected)
    allowed = np.zeros((len(options), C), dtype=bool)
    for i, values in enumerate(options):
        allowed[i, list(values)] = True
    remaining = [i for i in sorted(range(len(options)), key=lambda i: (len(options[i]), i)) if i not in selected]
    strides = []; stride = 1
    for row in selected:
        strides.append(stride); stride *= len(options[row])
    best = minimum_high_lift_decoder(source, contracted, (0,)*width); best_score = copied_quality(best)
    root_charts = 0; complete_charts = 0; tested = 0; quality_profiles = set()
    for start in range(0, count, 512):
        if time.monotonic()-started > seconds:
            break
        codes = np.arange(start, min(start+512, count), dtype=np.int64)
        target = np.column_stack([np.asarray(options[row], dtype=np.int64)[codes//stride % len(options[row])]
                                  for row, stride in zip(selected, strides)])
        phases = target @ inverse.T % C
        for at in range(0, len(remaining), 8):
            rows = remaining[at:at+8]
            values = prefix['chart'][rows] @ phases.T % C
            accepted = np.all(np.take_along_axis(allowed[rows], values, axis=1), axis=0)
            phases = phases[accepted]
            if not len(phases):
                break
        root_charts += len(phases)
        if len(phases):
            y = (prefix['y'][:, None]+4*(prefix['chart'] @ phases.T % C)) % contracted['step']
            accepted = np.all(np.sort(y, axis=0) == np.arange(1, contracted['step'], 2)[:, None], axis=0)
            for phase in phases[accepted]:
                complete_charts += 1
                candidate = minimum_high_lift_decoder(source, contracted, tuple(map(int, phase)))
                score = copied_quality(candidate); quality_profiles.add(score)
                if score < best_score:
                    best = candidate; best_score = score
        tested += len(codes)
    best['verification'] = verify_shared_leaf(best, deadline=time.monotonic()+25)
    best['metrics'] = metrics(best)
    report = dict(format='cryptoqubo.integer-only-free-high-orbit-rechart.v1', modulus=source['modulus'],
                  total_seed_count=count, tested_seeds=tested, exact_enumeration_complete=tested == count,
                  selected_odd_minor_rows=selected, selected_row_root_counts=[len(options[i]) for i in selected],
                  root_labelable_charts=root_charts, complete_bijective_charts=complete_charts,
                  disjoint_COPY_quality_profiles=sorted(quality_profiles),
                  best_disjoint_COPY_quality=best_score, baseline_disjoint_COPY_quality=copied_quality(source),
                  improved_disjoint_COPY_quality=best_score < copied_quality(source),
                  best_certificate=best, integer_arithmetic=True, coefficient_solver_invoked=False,
                  numerical_solver_invoked=False, public_catalog_mutated=False,
                  contraction_complete_for_fixed_Q_and_fixed_trace=True,
                  uniform_linear_recurrence_proved=False, seconds=time.monotonic()-started)
    atomic_json(output, report)
    print({k: report[k] for k in ('modulus', 'total_seed_count', 'tested_seeds', 'exact_enumeration_complete',
                                 'best_disjoint_COPY_quality', 'improved_disjoint_COPY_quality', 'seconds')}, flush=True)
    return report


def search(source, output, *, seconds=30):
    import gurobipy as gp
    if not 1 <= seconds <= 90:
        raise ValueError('short bounded contracted matching probe required')
    started = time.monotonic(); contracted = contracted_domain(source)
    prefix = contracted['prefix']; geometry = contracted['geometry']; axes = contracted['axes']
    m = source['modulus']; n = source['variables']; C = contracted['step'] // 4; width = len(axes) + 1
    baseline = metrics(source)['shared_decoder_ports']
    seed_leaf = minimum_high_lift_decoder(source, contracted, (0,) * width)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('exact_free_high_orbit_matching_decoder', env=env) as model:
            model.Params.Threads = 1; model.Params.SoftMemLimit = 1; model.Params.MIPFocus = 1
            model.Params.PreSOS1BigM = 0; model.Params.FeasibilityTol = 1e-9; model.Params.IntFeasTol = 1e-9
            phase = model.addMVar(width, vtype=gp.GRB.INTEGER, lb=0, ub=C-1)
            assignment = model.addMVar(geometry['count'], vtype=gp.GRB.BINARY)
            quotient = model.addMVar(len(prefix['words']), vtype=gp.GRB.INTEGER, lb=0, ub=width+1)
            model.addMConstr(geometry['row_matrix'], assignment, gp.GRB.EQUAL, np.ones(len(prefix['words'])))
            model.addMConstr(geometry['column_matrix'], assignment, gp.GRB.EQUAL, np.ones(len(prefix['words'])))
            model.addConstr(prefix['chart'].astype(float) @ phase == geometry['target_matrix'] @ assignment + C*quotient)
            phasevars = phase.tolist(); costs = [len(contracted['free'])]
            for column, index in enumerate(axes, 1):
                a = int(source['left_weights'][index]); b = int(source['right_weights'][index]); total = (a+b) % m
                if not total or (a % 4 and b % 4):
                    costs.append(1); continue
                right_zero = model.addVar(vtype=gp.GRB.BINARY); left_zero = model.addVar(vtype=gp.GRB.BINARY)
                model.addConstr(right_zero + left_zero <= 1)
                if b % 4:
                    right_zero.UB = 0
                else:
                    model.addGenConstrIndicator(right_zero, True, phasevars[column], gp.GRB.EQUAL, (-b//4) % C)
                if a % 4:
                    left_zero.UB = 0
                else:
                    model.addGenConstrIndicator(left_zero, True, phasevars[column], gp.GRB.EQUAL, (a//4) % C)
                newa = seed_leaf['left_weights'][index]; newb = seed_leaf['right_weights'][index]
                right_zero.Start = int(newb == 0); left_zero.Start = int(newa == 0)
                costs.append(1 - right_zero - left_zero)
            model.setObjective(gp.quicksum(costs), gp.GRB.MINIMIZE)
            phase.Start = np.zeros(width); assignment.Start = geometry['start']; quotient.Start = np.zeros(len(prefix['words']))
            phase.BranchPriority = 10
            model.Params.TimeLimit = max(.1, seconds-(time.monotonic()-started)); model.optimize()
            best = None; failure = None
            if model.SolCount:
                values = np.asarray(phase.X); integers = tuple(map(int, np.rint(values)))
                if np.max(np.abs(values-np.asarray(integers))) < 1e-7:
                    candidate = minimum_high_lift_decoder(source, contracted, integers)
                    try:
                        candidate['verification'] = verify_shared_leaf(candidate, deadline=time.monotonic()+25)
                        candidate['metrics'] = metrics(candidate); best = candidate
                    except (ValueError, TimeoutError) as error:
                        failure = str(error)
            report = dict(format='cryptoqubo.free-high-orbit-contracted-rechart.v1', modulus=m,
                          physical_variables=n, source_shared_ports=baseline,
                          source_assignment_choices=contracted['source_assignment_choices'],
                          assignment_search_binaries=geometry['count'], quotient_zero_count=len(prefix['words']),
                          canonical_free_axes=contracted['free'], high_subgroup_step=contracted['step'],
                          exact_prefix_GF2_rank=contracted['parity_rank'], numeric_status=int(model.Status),
                          numeric_objective=float(model.ObjVal) if model.SolCount else None,
                          numeric_bound=float(model.ObjBound), numeric_nodes=float(model.NodeCount),
                          verified=best is not None, verification_failure=failure,
                          improved_decoder_port_count=best is not None and best['metrics']['shared_decoder_ports'] < baseline,
                          public_catalog_mutated=False, coefficient_solver_invoked=False,
                          complete_quadratic_feature_matrix_allocated=False,
                          search_binaries_not_physical_variables=True,
                          contraction_complete_for_fixed_Q_and_fixed_trace=True,
                          uniform_linear_recurrence_proved=False, seconds=time.monotonic()-started)
            if best:
                report.update(best_certificate=best, verified_shared_ports=best['metrics']['shared_decoder_ports'],
                              exact_port_COPY_total_with_two_odd_offset_ports=n+best['metrics']['shared_decoder_ports']+2)
    atomic_json(output, report)
    print({k: report[k] for k in ('modulus', 'source_shared_ports', 'verified', 'improved_decoder_port_count', 'seconds')}, flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, required=True)
    parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--enumerate', action='store_true', help='integer-only exhaustive odd-minor replay')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    action = enumerate_decoders if args.enumerate else search
    action(compile_shared_inverse_leaf(args.modulus), args.output, seconds=args.seconds)
