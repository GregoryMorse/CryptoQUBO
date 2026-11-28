"""Discover a NEW integer-affine count jointly with retained count features.

Unknown minor values in0..3 cover every integer-affine count on an exact
unimodular care minor, without guessing a coefficient cap. Range cuts are
lazy. A slave permits ANY local group function plus ANY old affine phase.
Literal perfect-matching obstructions couple the new count to the feature
selectors. On0..3, pair inequality is exactly nonzero difference modulo4;
its two-bit circuit needs no large signed integer comparison.

Functional positives are NOT QUBO entries. Local relation synthesis and a
complete globally nonnegative arithmetic certificate are separate duties.
"""
from threading import Timer
import sys
import time
import numpy as np
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.joint_count_phase_sat import validate
from compiler.count_relation_ports import GroupProblem
from compiler.feature_group_benders import TradeCNF, validate_trade


class Model:
    def __init__(self, problem, B, target, forms, *, retained=3, maximum_variables=180000):
        from pysat.card import CardEnc, EncType
        if (type(target) is not int or not 0 <= target < 1 << len(B)
                or retained not in (1, 2, 3) or not retained <= len(forms) <= 128
                or not 1000 <= maximum_variables <= 300000):
            raise ValueError('bounded new-count feature family required')
        H = np.asarray([target >> i & 1 for i in range(len(B))], dtype=np.int64)
        self.A, self.N, self.C, self.B, self.H = validate(problem, B, H)
        self.d = self.A.shape[1]
        self.target = target
        canonical = set()
        for f in forms:
            if len(f) != self.d or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
                raise ValueError('bounded exact old count primitives required')
            canonical.add(min(tuple(f), (3-f[0], *[-v for v in f[1:]])))
        self.forms = sorted(canonical)
        self.F = self.A @ np.asarray(self.forms, dtype=np.int64).T
        if len(self.forms) < retained or np.any((self.F < 0) | (self.F > 3)):
            raise ValueError('enough distinct full-care range-verified old counts required')
        self.retained = retained
        self.cnf = WeightedRangeCNF(2*self.d+len(self.forms), maximum_variables=maximum_variables)
        card = CardEnc.equals(lits=[self.selector(i) for i in range(len(self.forms))],
            bound=retained, top_id=self.cnf.top, encoding=EncType.seqcounter)
        self.cnf.top = card.nv
        for clause in card.clauses:
            self.cnf.add(clause)
        # Reflection S->3-S only relabels the new categorical feature.
        # Thus its first minor value may be fixed in{0,1} without loss.
        self.cnf.add([-self.minor_id(0, 1)])
        self.rows = []
        self.used = set()
        self.differences = {}

    def minor_id(self, j, bit):
        return 1+2*j+bit

    def selector(self, i):
        return 1+2*self.d+i

    def add_row(self, i):
        if type(i) is not int or not 0 <= i < len(self.A) or i in self.used:
            raise ValueError('new distinct full-care height row required')
        terms = tuple((self.minor_id(j, bit), int(w)*(1 << bit))
                      for j, w in enumerate(self.C[i]) if w for bit in range(2))
        self.cnf.add([self.cnf.encode(terms, 0, 3)])
        self.rows.append(i)
        self.used.add(i)

    def difference(self, r, s):
        """Return a reified nonzero difference MODULO4, not integer!=0."""
        if not 0 <= r < len(self.C) or not 0 <= s < len(self.C):
            raise ValueError('literal complete-care row pair required')
        residue = tuple(int(v) % 4 for v in self.C[r]-self.C[s])
        # Nonzero is unchanged by negating a difference.
        residue = min(residue, tuple(-v % 4 for v in residue))
        if residue in self.differences:
            return self.differences[residue]
        c = self.cnf
        lo = hi = -c.truth
        for j, w in enumerate(residue):
            if w & 1:
                a = self.minor_id(j, 0)
                carry = c.conjunction(lo, a)
                lo = c.xor(lo, a)
                hi = c.xor(hi, carry)
                hi = c.xor(hi, self.minor_id(j, 1))
            if w & 2:
                hi = c.xor(hi, self.minor_id(j, 0))
        nonzero = -c.conjunction(-lo, -hi)
        self.differences[residue] = nonzero
        return nonzero

    def add_matching(self, rows, pairs):
        validate_trade(self.B, self.target, rows)
        if (len(rows) > 128 or sorted(r for p in pairs for r in p) != sorted(rows)
                or any(len(p) != 2 for p in pairs)):
            raise ValueError('exact even-row perfect matching required')
        split = np.zeros(len(self.forms), dtype=bool)
        for r, s in pairs:
            split |= self.F[r] != self.F[s]
        clause = [self.selector(int(i)) for i in np.flatnonzero(split)]
        clause += [self.difference(r, s) for r, s in pairs]
        self.cnf.add(clause)
        return dict(rows=list(rows), pairs=[list(p) for p in pairs],
            old_feature_split_indices=list(map(int, np.flatnonzero(split))),
            new_count_split_by_exact_mod4_on_valid_range=True)

    def decode(self, assignment):
        minor = np.asarray([assignment.get(self.minor_id(j, 0), 0)
            +2*assignment.get(self.minor_id(j, 1), 0) for j in range(self.d)], dtype=np.int64)
        f = self.N @ minor
        S = self.A @ f
        ci = [i for i in range(len(self.forms)) if assignment.get(self.selector(i), 0)]
        if len(ci) != self.retained or any(not 0 <= S[r] <= 3 for r in self.rows):
            raise ValueError('SAT assignment violates already encoded cardinality/height')
        return minor, f, S, ci


def solve(problem, B, target, forms, *, retained=3, seconds=20, maximum_rows=512,
          maximum_variables=180000, seed_matchings=(), resume=None, initial_height_rows=()):
    from pysat.solvers import Solver
    if not .1 <= seconds <= 120 or not 16 <= maximum_rows <= 1024:
        raise ValueError('bounded joint new-count discovery pilot required')
    started = time.monotonic()
    model = Model(problem, B, target, forms, retained=retained, maximum_variables=maximum_variables)
    context = GroupProblem(B, target, maximum_groups=64 if retained < 3 else 256)
    report = dict(status='new_count_feature_budget_NOT_infeasibility', point=None,
        known_count_forms=[list(f) for f in model.forms], retained_old_counts=retained,
        new_minor_unknown_bits=2*model.d, arbitrary_coefficient_cap_used=False,
        constant_reflection_symmetry_removed=True, iterations=[], learned_matchings=[],
        scope='One unrestricted integer-affine0..3count plusretainedoldcounts,ANYlocalfunction+ANYoldphase. '
              'Functional positiveNOTaQUBO;nativeUNSATNOTindependentlycertified.')
    resume = resume or dict(encoded_height_rows=[], learned_matchings=[])
    initial = [*resume['encoded_height_rows'], *initial_height_rows, *problem['minor_rows'],
               *np.linspace(0, len(B)-1, min(16, len(B)), dtype=int)]
    for i in dict.fromkeys(map(int, initial)):
        model.add_row(i)
    if maximum_rows < len(model.rows):
        raise ValueError('range row budget must contain the affine minor')
    for seed in (*resume['learned_matchings'], *seed_matchings):
        report['learned_matchings'].append(dict(seed=True, **model.add_matching(seed['rows'], seed['pairs'])))
    report['seed_matching_count'] = len(report['learned_matchings'])
    report['resumed_height_rows'] = len(resume['encoded_height_rows'])
    report['transferred_universal_height_rows'] = len(tuple(initial_height_rows))
    with Solver(name='g4' if sys.platform != 'win32' else 'm22', bootstrap_with=model.cnf.clauses) as solver:
        cursor = len(model.cnf.clauses)
        for iteration in range(2000):
            remaining = seconds-(time.monotonic()-started)
            if remaining < .01:
                break
            timer = Timer(remaining, solver.interrupt)
            timer.start()
            t = time.monotonic()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            record = dict(iteration=iteration, range_rows=len(model.rows), CNF_variables=model.cnf.top,
                CNF_clauses=len(model.cnf.clauses), solve_seconds=time.monotonic()-t,
                answer='SAT' if answer is True else 'native_UNSAT' if answer is False else 'timeout')
            report['iterations'].append(record)
            if answer is None:
                break
            if answer is False:
                report['status'] = 'new_count_feature_native_UNSAT_NEEDS_independent_replay'
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            minor, f, S, ci = model.decode(assignment)
            bad = np.flatnonzero((S < 0) | (S > 3))
            record['range_violations'] = len(bad)
            try:
                if len(bad):
                    if len(model.rows) >= maximum_rows:
                        report['status'] = 'new_count_feature_row_guard_NOT_infeasibility'
                        break
                    severity = np.maximum(-S[bad], S[bad]-3)
                    take = np.r_[bad[np.argsort(-severity, kind='stable')[:12]],
                                 bad[np.linspace(0, len(bad)-1, min(12, len(bad)), dtype=int)]]
                    for i in dict.fromkeys(map(int, take)):
                        if len(model.rows) >= maximum_rows:
                            break
                        model.add_row(i)
                else:
                    keys = sum((4**j*model.F[:, i] for j, i in enumerate(ci)), np.zeros(len(B), dtype=np.int64))
                    keys += 4**retained*S
                    result = context.solve(keys)
                    if result['point'] is not None:
                        report.update(status='FULL_CARE_NEW_count_feature_NEEDS_local_QUBO', point=dict(
                            new_count_form=list(map(int, f)), minor_values=list(map(int, minor)),
                            old_count_forms=[list(model.forms[i]) for i in ci], old_count_indices=ci,
                            physical_count_state_cost_upper_bound=retained+1,
                            local_relation_helpers_NOT_yet_charged_or_synthesized=True, **result['point']))
                        break
                    rows = result['witness_rows']
                    categorical = np.column_stack((model.F, S))
                    cut = TradeCNF(categorical).add_matching_trade(rows, [*ci, len(model.forms)])
                    record['functional_obstruction_rows'] = len(rows)
                    report['learned_matchings'].append(dict(seed=False,
                        **model.add_matching(rows, cut['paired_original_rows'])))
                if len(model.cnf.clauses) > 800000:
                    raise ValueError('new-count clause guard reached')
            except ValueError as error:
                if 'guard' not in str(error):
                    raise
                report.update(status='new_count_feature_encoding_guard_NOT_infeasibility', guard=str(error))
                break
            for clause in model.cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(model.cnf.clauses)
        report['SAT_accumulated_stats'] = solver.accum_stats()
    report.update(encoded_height_rows=model.rows, CNF_variables=model.cnf.top,
        CNF_clauses=len(model.cnf.clauses), distinct_mod4_difference_circuits=len(model.differences),
        seconds=time.monotonic()-started)
    return report
