"""Synthesize ANY integer-affine0..7 count for a promised Gray output.

P(S-2u-4v) uniquely sets(u,v)to bits1,2 of S. Their XOR is the middle
band2<=S<=5. Unknown0..7 values on a unimodular affine minor determine
every integer coefficient. An arbitrary GF2-affine phase is eliminated
using its values on that SAME minor. Optional output_gap=q instead uses
S in{0,1,q,q+1},one output P(S-qz),and jointly chosen affine phase.
No coefficient cap or cell-bank restriction is imposed. Completeness is
only for this fixed-chart and specified output-shape family.
"""
from threading import Timer
import sys
import time
import numpy as np


def gray(values):
    return ((values//2) ^ (values//4)) & 1


def word_weights(output_gap):
    if output_gap is None:
        return (1, 2, 4)
    if type(output_gap) is not int or not 2 <= output_gap <= 16:
        raise ValueError('specified integer output gap2..16 required')
    return (1, output_gap)


def count_output(values, output_gap):
    return gray(values) if output_gap is None else (values >= output_gap).astype(np.int64)


def allowed_values(values, output_gap):
    if output_gap is None:
        return (0 <= values) & (values <= 7)
    return (values == 0) | (values == 1) | (values == output_gap) | (values == output_gap+1)


def validate(problem, target):
    A, C, N = (problem[k] for k in ('A', 'C', 'numerator'))
    target = np.asarray(target)
    if (problem['denominator'] != 1 or not 1 <= C.shape[1] <= 49 or len(C) > 8192
            or np.max(np.abs(C), initial=0) > 100000
            or np.max(np.abs(N), initial=0)*C.shape[1]*7 >= 2**48
            or target.shape != (len(C),) or np.any((target != 0) & (target != 1))
            or not np.array_equal(A@N, C)
            or not np.array_equal(C[problem['minor_rows']], np.eye(C.shape[1], dtype=np.int64))):
        raise ValueError('bounded exact unimodular chart and Boolean full-care target required')
    return target.astype(np.int64)


def xor_literal(bdd, literals):
    value = -bdd.truth
    for literal in literals:
        node = bdd.next_id
        bdd.next_id += 1
        # node <-> value XOR literal.
        for clause in ((-value, -literal, -node), (value, literal, -node),
                       (value, -literal, node), (-value, literal, node)):
            bdd.add(clause)
        value = node
    return value


def base_cnf(problem, target, output_gap=None, fixed_remainder_minor=None, fixed_low_minor=None):
    from scripts.certify_affine_root_enumeration import RangeBDD
    validate(problem, target)
    width = len(word_weights(output_gap))
    bdd = RangeBDD(width*problem['C'].shape[1], maximum_nodes=150000)
    # Gray:S->7-S preserves output. Gapped:S->q+1-S complements output,
    # absorbed by the free affine phase. Normalize the first high bit0.
    if fixed_low_minor is not None:
        if (output_gap is not None or fixed_remainder_minor is not None
                or len(fixed_low_minor) != problem['C'].shape[1]
                or any(type(v) is not int or not 0 <= v <= 3 for v in fixed_low_minor)):
            raise ValueError('exact0..3minor low digits for a Gray count required')
        for j, value in enumerate(fixed_low_minor):
            for bit in range(2):
                bdd.add([(3*j+bit+1)*(1 if value >> bit & 1 else -1)])
    elif fixed_remainder_minor is None:
        bdd.add([-width])
    else:
        if (output_gap is None or len(fixed_remainder_minor) != problem['C'].shape[1]
                or any(type(v) is not int or v not in (0, 1) for v in fixed_remainder_minor)):
            raise ValueError('aligned exact Boolean minor remainder for a gapped count required')
        for j, bit in enumerate(fixed_remainder_minor):
            bdd.add([(2*j+1)*(1 if bit else -1)])
    return bdd


def add_row(bdd, problem, target, index, output_gap=None, fixed_low_minor=None):
    row = problem['C'][index]
    if fixed_low_minor is not None:
        low = np.asarray(fixed_low_minor, dtype=np.int64)
        R = int(row@low)
        delta = int(target[index]) ^ int((row % 2)@target[problem['minor_rows']] % 2)
        actual = int(gray(np.asarray([R]))[0]) ^ int((row % 2)@(low//2) % 2)
        if delta != actual:
            bdd.add([])
        shift = R//4
        terms = tuple((3*j+3, int(v)) for j, v in enumerate(row) if v)
        bdd.add([bdd.encode(terms, -shift, 1-shift)])
        return
    weights = word_weights(output_gap)
    width = len(weights)
    terms = tuple((width*j+bit+1, int(value)*weight)
                  for j, value in enumerate(row) for bit, weight in enumerate(weights) if value)
    if output_gap is None:
        bdd.add([bdd.encode(terms, 0, 7)])
        middle = bdd.encode(terms, 2, 5)
    else:
        low = bdd.encode(terms, 0, 1)
        middle = bdd.encode(terms, output_gap, output_gap+1)
        bdd.add([low, middle])
    minor_target = target[problem['minor_rows']]
    odd = [j for j, value in enumerate(row) if value % 2]
    output_bits = (2, 3) if output_gap is None else (2,)
    phase = xor_literal(bdd, [width*j+bit for j in odd for bit in output_bits])
    required = (int(target[index])+sum(int(minor_target[j]) for j in odd)) % 2
    if required:
        bdd.add([middle, phase])
        bdd.add([-middle, -phase])
    else:
        bdd.add([-middle, phase])
        bdd.add([middle, -phase])


def subset_cnf(problem, target, rows, *, output_gap=None, fixed_remainder_minor=None, fixed_low_minor=None):
    target = validate(problem, target)
    rows = tuple(rows)
    if len(rows) != len(set(rows)) or any(type(i) is not int or not 0 <= i < len(target) for i in rows):
        raise ValueError('distinct exact full-care row indices required')
    bdd = base_cnf(problem, target, output_gap, fixed_remainder_minor, fixed_low_minor)
    for index in rows:
        add_row(bdd, problem, target, index, output_gap, fixed_low_minor)
    return bdd.clauses, bdd.next_id-1


def solve(problem, target, *, seconds=5, output_gap=None, fixed_remainder_minor=None, fixed_low_minor=None):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    if not .2 <= seconds <= 20:
        raise ValueError('finite Gray count synthesis budget required')
    started = time.monotonic()
    target = validate(problem, target)
    A, C, N = (problem[k] for k in ('A', 'C', 'numerator'))
    d = C.shape[1]
    weights = word_weights(output_gap)
    width = len(weights)
    if np.max(np.abs(N), initial=0)*d*(output_gap+1 if output_gap is not None else 7) >= 2**48:
        raise ValueError('minor coefficient safety bound exceeded')
    bdd = base_cnf(problem, target, output_gap, fixed_remainder_minor, fixed_low_minor)
    report = dict(status='Gray_count_range_budget_NOT_infeasibility', form=None, phase=None,
        physical_outputs=2 if output_gap is None else 1, output_gap=output_gap,
        fixed_remainder_minor=fixed_remainder_minor,
        fixed_low_minor=fixed_low_minor,
        complete_care_rows=len(target), solver_unknowns=width*d,
        coefficient_cap_imposed=False, encoded_row_indices_in_order=[],
        complement_symmetry_break=('fixed lower digits;no high-bit normalization imposed' if fixed_low_minor is not None else
                                   'fixed remainder;no high-bit normalization imposed' if fixed_remainder_minor is not None else
                                   'first high minor bit0;output complement absorbed by affine phase'),
        scope=('ANY integer-affine S in0..7 on this fixed supplied complete chart,withGray(S) equal the target up to aGF2-affine phase. Not all two-output cells or QUBOs.'
               if output_gap is None else
               'ANY integer-affine S in{0,1,q,q+1} for the specifiedq and fixed supplied complete chart,withband output equal the target up to aGF2-affine phase. Not all output weights,one-output cells or QUBOs.'))
    backend_proof = sys.platform != 'win32'
    with Solver(name='g4' if backend_proof else 'm22', bootstrap_with=bdd.clauses, with_proof=backend_proof) as solver:
        cursor, used = len(bdd.clauses), set()
        for iteration in range(128):
            report['iterations'] = iteration+1
            left = seconds-(time.monotonic()-started)
            if left < .01:
                break
            timer = Timer(left, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                lines = explicit_empty_step(solver.get_proof() if backend_proof else [])
                try:
                    checked = replay_rup(bdd.clauses, lines, bdd.next_id-1)
                except ValueError as error:
                    report.update(status='solver_UNSAT_NOT_independently_certified', proof_replay_error=str(error))
                    break
                report.update(status=('exact_THIS_two_output_Gray_count_excluded' if output_gap is None else
                                      'exact_THIS_gapped_single_count_excluded'),
                    independent_RUP=checked, proof_lines=lines)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            minor = np.asarray([sum(weight*assignment.get(width*j+bit+1, 0) for bit, weight in enumerate(weights))
                                for j in range(d)], dtype=np.int64)
            values = C@minor
            form = N@minor
            phase = N@(target[problem['minor_rows']] ^ count_output(minor, output_gap)) % 2
            mismatch = count_output(values, output_gap) ^ (A@phase % 2) ^ target
            bad = np.flatnonzero(~allowed_values(values, output_gap) | mismatch)
            if not len(bad):
                if (not np.array_equal(A@form, values) or np.any(~allowed_values(values, output_gap))
                        or np.any(count_output(A@form, output_gap) ^ (A@phase % 2) ^ target)):
                    raise ValueError('Gray count failed independent complete-care integer/phase replay')
                report.update(status=('exact_full_care_two_output_Gray_count' if output_gap is None else
                                      'exact_full_care_gapped_single_count'),
                    form=list(map(int, form)), phase=list(map(int, phase)),
                    full_care_count_min=int(values.min()), full_care_count_max=int(values.max()))
                break
            if any(int(i) in used for i in bad):
                raise ValueError('Gray model violates an already-encoded source row')
            maximum = 7 if output_gap is None else output_gap+1
            severity = np.maximum.reduce((-values[bad], values[bad]-maximum,
                (~allowed_values(values[bad], output_gap)).astype(np.int64), mismatch[bad]))
            strongest = bad[np.argsort(-severity, kind='stable')[:8]]
            spread = bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)]
            try:
                for index in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                    if time.monotonic()-started >= seconds:
                        break
                    add_row(bdd, problem, target, index, output_gap, fixed_low_minor)
                    report['encoded_row_indices_in_order'].append(index)
                    used.add(index)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'Gray_count_BDD_budget_NOT_infeasibility'
                break
            for clause in bdd.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(bdd.clauses)
    report.update(seconds=time.monotonic()-started, BDD_nodes=len(bdd.nodes),
        CNF_variables=bdd.next_id-1, CNF_clauses=len(bdd.clauses))
    return report
