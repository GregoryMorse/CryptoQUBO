"""Lazy exact three-output count synthesis with ANY old-coordinate parity.

Minor count values are four-bit integers; the old phase is completely free.
Every admitted point is integer-replayed on complete care. The CNF search
bits do not add physical outputs to P(S-2u-4v-8w). Native UNSAT is deliberately
not reported as a certified exclusion: saved row indices permit later RUP.
"""
from functools import reduce
from threading import Timer
import sys
import time
import numpy as np
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.three_output_count_projection import parity


def validate(problem, B, H):
    B = np.asarray(B, dtype=np.int64)
    H = np.asarray(H, dtype=np.int64)
    A, N, C = (np.asarray(problem[k]) for k in ('A', 'numerator', 'C'))
    if (problem['denominator'] != 1 or B.ndim != 2 or not 1 <= len(B) <= 8192
            or not 1 <= B.shape[1] <= 40 or H.shape != (len(B),)
            or np.any((B != 0) & (B != 1)) or np.any((H != 0) & (H != 1))
            or A.shape != (len(B), B.shape[1] + 1) or not np.all(A[:, 0] == 1)
            or not np.array_equal(A[:, 1:], B) or C.shape != A.shape
            or N.shape != (A.shape[1], A.shape[1])
            or N.dtype.kind not in 'iu' or C.dtype.kind not in 'iu'
            or np.max(np.abs(N), initial=0) > 100000
            or np.max(np.abs(C), initial=0) > 100000
            or not np.array_equal(A @ N, C)
            or not np.array_equal(C[np.asarray(problem['minor_rows'])], np.eye(A.shape[1], dtype=np.int64))):
        raise ValueError('bounded exact unimodular affine minor with aligned Boolean chart required')
    return A, N, C, B, H


def fractional_witness(problem, B, H):
    """The linear relaxation cannot reject ANY target in this joint model."""
    A, N, C, B, H = validate(problem, B, H)
    # Twice every minor value is15. Thus twice every full-care count is15.
    doubled = C @ np.full(A.shape[1], 15, dtype=np.int64)
    if not np.all(doubled == 15):
        raise ValueError('constant fractional count failed exact complete-care replay')
    # u=v=w=1/2 gives S-2u-4v-8w=1/2. All phases zero.
    # The parity-wrap variable is(3/2-H)/2 in{1/4,3/4}.
    return dict(every_target_has_a_feasible_continuous_relaxation=True,
                minor_counts='15/2', root_outputs=['1/2'] * 3, root_remainder='1/2',
                old_phase_all_zero=True, parity_wrap_values=['1/4', '3/4'],
                exact_complete_care_constant_count_replayed=True,
                numerical_LP_unnecessary_because_of_explicit_fractional_witness=True)


class Model:
    def __init__(self, problem, B, H, *, maximum_variables=180000):
        self.A, self.N, self.C, self.B, self.H = validate(problem, B, H)
        if not 1000 <= maximum_variables <= 300000:
            raise ValueError('bounded joint-count CNF size required')
        self.d = self.A.shape[1]
        self.cnf = WeightedRangeCNF(5 * self.d, maximum_variables=maximum_variables)
        self.rows = []
        self.used = set()

    def minor_id(self, j, bit):
        return 1 + 4 * j + bit

    def phase_id(self, j):
        return 1 + 4 * self.d + j

    def add_row(self, i):
        if type(i) is not int or not 0 <= i < len(self.A) or i in self.used:
            raise ValueError('new distinct complete-care row required')
        c = self.cnf
        terms = tuple((self.minor_id(j, bit), int(weight) * (1 << bit))
                      for j, weight in enumerate(self.C[i]) if weight for bit in range(4))
        c.add([c.encode(terms, 0, 15)])
        raw, offset, _total = c._weighted_bits(terms)
        # raw encodes S-offset. Add offset modulo16; the separately encoded
        # exact interval ensures these low bits really are the integer S.
        carry = -c.truth
        low = []
        for bit in range(4):
            a = raw[bit] if bit < len(raw) else -c.truth
            b = c.truth if offset >> bit & 1 else -c.truth
            low.append(c.xor(c.xor(a, b), carry))
            carry = c.majority(a, b, carry)
        literals = [*low[1:], self.phase_id(0),
                    *[self.phase_id(j + 1) for j, v in enumerate(self.B[i]) if v]]
        signal = reduce(c.xor, literals, -c.truth)
        c.add([signal if self.H[i] else -signal])
        self.used.add(i)
        self.rows.append(i)

    def values(self, assignment):
        minor = np.asarray([sum(assignment.get(self.minor_id(j, k), 0) << k for k in range(4))
                            for j in range(self.d)], dtype=np.int64)
        phase = np.asarray([assignment.get(self.phase_id(j), 0) for j in range(self.d)], dtype=np.int64)
        form = self.N @ minor
        S = self.A @ form
        bad_range = (S < 0) | (S > 15)
        bad_label = (parity(S) ^ ((self.A @ phase) & 1)) != self.H
        if any(bad_range[i] or bad_label[i] for i in self.used):
            raise ValueError('SAT model violates an already encoded exact row')
        return minor, phase, form, S, bad_range, bad_label


def solve(problem, B, H, *, seconds=20, maximum_rows=512, maximum_variables=180000):
    from pysat.solvers import Solver
    if not .1 <= seconds <= 90 or not 16 <= maximum_rows <= 1024:
        raise ValueError('bounded joint count-and-phase pilot required')
    started = time.monotonic()
    model = Model(problem, B, H, maximum_variables=maximum_variables)
    if maximum_rows < model.d:
        raise ValueError('row budget must retain the entire affine minor')
    report = dict(status='joint_count_phase_budget_NOT_infeasibility', point=None,
                  all_existing_coordinate_phases_allowed=True, arbitrary_coefficient_cap_used=False,
                  physical_output_cost=3, weights=[2, 4, 8], iterations=[],
                  fractional_relaxation=fractional_witness(problem, B, H),
                  scope='THIS three-output binary-count family on the supplied complete chart,not all QUBOs.')
    initial = [*problem['minor_rows'], *np.linspace(0, len(model.A)-1, min(12, len(model.A)), dtype=int)]
    for i in dict.fromkeys(map(int, initial)):
        if len(model.rows) >= maximum_rows:
            break
        model.add_row(i)
    backend = 'g4' if sys.platform != 'win32' else 'm22'
    report['SAT_backend'] = backend
    # Native claims are intentionally not certificates. No unbounded proof
    # trace is retained in RAM during this small feasibility pilot.
    with Solver(name=backend, bootstrap_with=model.cnf.clauses) as solver:
        cursor = len(model.cnf.clauses)
        for iteration in range(128):
            remaining = seconds - (time.monotonic() - started)
            if remaining <= .01:
                break
            timer = Timer(remaining, solver.interrupt)
            timer.start()
            solve_started = time.monotonic()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            record = dict(iteration=iteration, rows=len(model.rows), variables=model.cnf.top,
                          clauses=len(model.cnf.clauses), solve_seconds=time.monotonic()-solve_started,
                          answer='SAT' if answer is True else 'native_UNSAT' if answer is False else 'timeout')
            report['iterations'].append(record)
            if answer is None:
                break
            if answer is False:
                report['status'] = 'native_joint_count_phase_UNSAT_NEEDS_independent_RUP'
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            minor, phase, form, S, bad_range, bad_label = model.values(assignment)
            bad = np.flatnonzero(bad_range | bad_label)
            record.update(range_violations=int(bad_range.sum()), label_violations=int(bad_label.sum()))
            if not len(bad):
                report.update(status='exact_FULL_CARE_joint_three_output_count_phase',
                              point=dict(count_form=list(map(int, form)), phase=list(map(int, phase)),
                                         minor_values=list(map(int, minor)), weights=[2, 4, 8],
                                         physical_output_cost=3, full_integer_range_and_carry_verified=True,
                                         unique_root_code_by_disjoint_adjacent_intervals=True))
                break
            if len(model.rows) >= maximum_rows:
                report['status'] = 'joint_count_phase_row_guard_NOT_infeasibility'
                break
            severity = np.maximum(-S[bad], S[bad]-15)
            strongest = bad[np.argsort(-severity, kind='stable')[:12]]
            spread = bad[np.linspace(0, len(bad)-1, min(12, len(bad)), dtype=int)]
            try:
                for i in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                    if time.monotonic()-started >= seconds or len(model.rows) >= maximum_rows:
                        break
                    model.add_row(i)
            except ValueError as error:
                if 'node RAM guard' not in str(error):
                    raise
                report['status'] = 'joint_count_phase_CNF_guard_NOT_infeasibility'
                break
            for clause in model.cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(model.cnf.clauses)
        report['SAT_accumulated_stats'] = solver.accum_stats()
    report.update(encoded_row_indices_in_order=model.rows, CNF_variables=model.cnf.top,
                  CNF_clauses_loaded_in_solver=cursor,
                  CNF_clauses=len(model.cnf.clauses), seconds=time.monotonic()-started)
    return report
