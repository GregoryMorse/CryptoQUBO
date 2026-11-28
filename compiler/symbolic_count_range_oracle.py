"""Persistent symbolic count range with assumption-core Benders cuts.

Both bits of each unimodular minor value are SEARCH variables. Coefficient
parity masks are exposed as assumptions. All added care rows constrain the
SAME symbolic range model, so they survive mask changes. A failed assumption
core excludes every mask extending that core, not just one full mask.

Count reflection fixes constant parity zero WLOG. Native cores are disclosed
as native claims; a fresh CNF/RUP replay can independently certify each cut.
Every positive is integer-replayed on the original complete care.
The explicit streamed profile also admits dyadic inverse denominators up
to16, enforcing coefficient divisibility and parity modulo2D. The legacy
constructor still requires D=1 and at most8192 care rows.
"""
from threading import Timer
import sys
import time
import numpy as np
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.integer_count_range import verify


def compact_rup_lines(clauses, lines):
    """Drop only steps already present in the monotone RUP checker's database.

    The checker intentionally ignores deletions. Repeated original clauses
    and previously retained additions therefore need not be replayed again.
    Never delete a novel derivation; its RUP check remains mandatory.
    """
    known = {tuple(sorted(set(map(int, c)))) for c in clauses}
    retained = []
    stats = dict(raw_lines=len(lines), deleted_lines_ignored=0, already_present_additions=0)
    for line in lines:
        fields = line.split()
        if not fields or fields[0] == 'c':
            continue
        if fields[0] == 'd':
            stats['deleted_lines_ignored'] += 1
            continue
        values = list(map(int, fields))
        if not values or values[-1] != 0 or 0 in values[:-1]:
            raise ValueError('malformed RUP addition must not be silently removed')
        clause = tuple(sorted(set(values[:-1])))
        if clause in known and clause:
            stats['already_present_additions'] += 1
            continue
        known.add(clause)
        retained.append(' '.join(map(str, [*clause, 0])))
    stats['novel_additions_retained'] = len(retained)
    return retained, stats


class SymbolicCountRangeOracle:
    def __init__(self, problem):
        self._initialize(problem, maximum_rows=8192)

    def _initialize(self, problem, *, maximum_rows, maximum_dyadic_denominator=1):
        from pysat.solvers import Solver
        C = problem['C']
        d = C.shape[1]
        D = problem['denominator']
        if (maximum_rows not in (8192, 16384) or maximum_dyadic_denominator not in (1, 16)
                or type(D) is not int or not 1 <= D <= maximum_dyadic_denominator or D & (D-1)
                or not 1 <= len(C) <= maximum_rows or not 2 <= d <= 49
                or np.max(np.abs(C), initial=0) > 100000):
            raise ValueError('bounded exact unimodular care required')
        self.problem = problem
        self.n = d-1
        self.low = list(range(self.n+1, self.n+d+1))
        self.high = list(range(self.n+d+1, self.n+2*d+1))
        self.cnf = WeightedRangeCNF(self.n+2*d, maximum_variables=160000)
        self.rows = []
        self.row_set = set()
        self.exhausted = False
        for i, row in enumerate(problem['numerator']):
            if D != 1:
                # f=N*b/D is integral and has requested parity iff
                # N*b == D*parity (mod 2D). All b=low+2high are explicit
                # 0..3 minor values; no guessed coefficient bound is used.
                modulus = 2*D
                terms = tuple(sorted([*((x, int(w)%modulus) for x, w in zip(self.low, row) if int(w)%modulus),
                    *((x, (2*int(w))%modulus) for x, w in zip(self.high, row) if (2*int(w))%modulus)]))
                bits, offset, _ = self.cnf._weighted_bits(terms)
                if offset:
                    raise ValueError('nonnegative modular bit heap unexpectedly acquired an offset')
                for j in range(D.bit_length()-1):
                    self.cnf.add([-bits[j] if j < len(bits) else self.cnf.truth])
                bit = D.bit_length()-1
                signal = bits[bit] if bit < len(bits) else -self.cnf.truth
                self.cnf.add([-signal] if i == 0 else [-self.cnf.xor(i, signal)])
                continue
            signal = -self.cnf.truth
            for x, weight in zip(self.low, row):
                if int(weight) & 1:
                    signal = self.cnf.xor(signal, x)
            if i == 0:
                self.cnf.add([-signal])  # constant parity zero, by S -> 3-S.
            else:
                self.cnf.add([-self.cnf.xor(i, signal)])
        self.solver = Solver(name='g4' if sys.platform != 'win32' else 'm22', bootstrap_with=self.cnf.clauses)
        self.cursor = len(self.cnf.clauses)

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.solver.delete()

    def add_rows(self, indices):
        for index in indices:
            if type(index) is not int or not 0 <= index < len(self.problem['C']) or index in self.row_set:
                raise ValueError('distinct original care rows required')
            row = self.problem['C'][index]
            terms = [*( (x, int(w)) for x, w in zip(self.low, row) if w),
                     *( (x, 2*int(w)) for x, w in zip(self.high, row) if w)]
            self.cnf.add([self.cnf.encode(terms, 0, 3*self.problem['denominator'])])
            self.rows.append(index)
            self.row_set.add(index)
        for clause in self.cnf.clauses[self.cursor:]:
            self.solver.add_clause(clause)
        self.cursor = len(self.cnf.clauses)

    def certify_core(self, core, *, seconds=1):
        from pysat.solvers import Solver
        from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
        if sys.platform == 'win32':
            return dict(status='proof_backend_not_used_on_Windows')
        clauses = [*self.cnf.clauses, *[[x] for x in core]]
        with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
            timer = Timer(seconds, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
            if answer is not False:
                return dict(status='core_independent_certificate_budget_NOT_certified')
            lines = explicit_empty_step(solver.get_proof())
        lines, compression = compact_rup_lines(clauses, lines)
        if len(lines) > 12000:
            return dict(status='core_RUP_replay_size_guard_NOT_certified', proof_addition_lines=len(lines),
                        proof_compression=compression)
        try:
            proof = replay_rup(clauses, lines, self.cnf.top)
        except ValueError as error:
            return dict(status='core_RUP_replay_failed_NOT_certified', error=str(error))
        return dict(status='independently_RUP_verified_range_core', independent_RUP=proof,
                    core=core, encoded_row_indices=list(self.rows), proof_lines=lines,
                    CNF_variables=self.cnf.top, CNF_clauses=len(clauses), proof_compression=compression)

    def minimize_core(self, core, *, seconds=.12):
        """Only UNSAT under weaker assumptions licenses removing a literal."""
        started = time.monotonic()
        original = list(core)
        report = dict(original_width=len(core), calls=0, timeouts=0, complete_deletion_pass=False)
        for literal in original:
            if literal not in core:
                continue
            remaining = seconds-(time.monotonic()-started)
            if remaining <= .001:
                break
            trial = [x for x in core if x != literal]
            timer = Timer(min(.015, remaining), self.solver.interrupt)
            timer.start()
            try:
                answer = self.solver.solve_limited(assumptions=trial, expect_interrupt=True)
            finally:
                timer.cancel()
                self.solver.clear_interrupt()
            report['calls'] += 1
            if answer is False:
                smaller = sorted(self.solver.get_core() or [], key=abs)
                if not smaller or not set(smaller) <= set(trial):
                    raise ValueError('core minimization lost zero-count feasibility or assumption binding')
                core = smaller
            elif answer is None:
                report['timeouts'] += 1
        else:
            report['complete_deletion_pass'] = True
        report.update(final_width=len(core), seconds=time.monotonic()-started,
                      removed_only_after_native_UNSAT=True,
                      partial_row_SAT_NOT_claimed_full_care_feasibility=True)
        return core, report

    def solve(self, parity, *, seconds=4, proof_seconds=0, core_min_seconds=.12):
        if (len(parity) != self.n or any(type(x) is not int or x not in (0, 1) for x in parity)
                or not .1 <= seconds <= 20 or not 0 <= proof_seconds <= 3 or not 0 <= core_min_seconds <= 1):
            raise ValueError('bounded literal parity assumptions required')
        started = time.monotonic()
        r = dict(status='symbolic_range_budget_NOT_infeasibility', form=None, core=None,
            prior_encoded_rows=len(self.rows), integer_coefficient_cap_used=False,
            all_mask_parities_symbolic=True, persistent_range_constraints=True,
            constant_parity_zero_WLOG_by_count_reflection=True, iterations=0,
            exact_minor_denominator=self.problem['denominator'],
            integer_divisibility_and_coefficient_parity_encoded=True)
        if self.exhausted:
            r['status'] = 'symbolic_range_allocation_guard_NOT_infeasibility'
            return r
        assumptions = [i+1 if x else -i-1 for i, x in enumerate(parity)]
        for iteration in range(256):
            remaining = seconds-(time.monotonic()-started)
            if remaining <= .01:
                break
            r['iterations'] = iteration+1
            timer = Timer(remaining, self.solver.interrupt)
            timer.start()
            try:
                answer = self.solver.solve_limited(assumptions=assumptions, expect_interrupt=True)
            finally:
                timer.cancel()
                self.solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                core = sorted(self.solver.get_core() or [], key=abs)
                if not core or not set(core) <= set(assumptions):
                    raise ValueError('symbolic range lost its always-feasible zero count or parity-only core')
                if core_min_seconds:
                    core, minimization = self.minimize_core(core, seconds=core_min_seconds)
                    r['core_minimization'] = minimization
                r.update(status='native_symbolic_range_core_NEEDS_independent_proof', core=core,
                         learned_mask_clause=[-x for x in core], core_width=len(core),
                         mask_completions_excluded=1 << (self.n-len(core)))
                if proof_seconds:
                    certificate = self.certify_core(core, seconds=proof_seconds)
                    r['core_certificate'] = certificate
                    if certificate['status'] == 'independently_RUP_verified_range_core':
                        r['status'] = 'independently_certified_symbolic_range_core'
                break
            assignment = {abs(x): int(x > 0) for x in self.solver.get_model()}
            bits = np.asarray([assignment.get(x, 0)+2*assignment.get(y, 0)
                               for x, y in zip(self.low, self.high)], dtype=np.int64)
            numerator = self.problem['numerator']@bits
            D = self.problem['denominator']
            if np.any(numerator % D):
                raise ValueError('symbolic model violated exact coefficient divisibility')
            form = numerator//D
            values = self.problem['A']@form
            bad = np.flatnonzero((values < 0) | (values > 3))
            if not len(bad):
                f = list(map(int, form))
                if not verify(self.problem, parity, f):
                    raise ValueError('symbolic range positive lost original integer/parity semantics')
                r.update(status='exact_full_care_count_from_symbolic_range', form=f,
                         integer_range_and_parity_replayed=True)
                break
            if any(int(i) in self.row_set for i in bad):
                raise ValueError('range SAT assignment violates an already encoded original care row')
            severity = np.maximum(-values[bad], values[bad]-3)
            indices = list(dict.fromkeys(map(int, np.concatenate((
                bad[np.argsort(-severity, kind='stable')[:8]],
                bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)])))))
            try:
                self.add_rows(indices)
            except ValueError as error:
                if 'RAM guard' not in str(error):
                    raise
                self.exhausted = True
                r.update(status='symbolic_range_allocation_guard_NOT_infeasibility')
                break
        r.update(seconds=time.monotonic()-started, encoded_rows=len(self.rows),
                 CNF_variables=self.cnf.top, CNF_clauses=len(self.cnf.clauses))
        return r
