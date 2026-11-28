"""Joint feature selection for ANY local relation, using exact row-trade cuts.

The master chooses three count blocks and one/two Boolean readouts. A slave
checks whether the true carry is ANY function of those grouped inputs plus
ANY old affine parity. This is functional recognition, NOT a QUBO proof.
For four-row trades, a cut reduces to at most three short monotone clauses:
select an odd partition, or two different even 2+2 partition directions.
This uses actual group parity, never the stronger Sidon/plane-free proxy.
"""
from threading import Timer
from math import comb
import time
import sys
import numpy as np
from compiler.count_relation_ports import GroupProblem


class TradeCNF:
    def __init__(self, features):
        self.features = np.asarray(features)
        if (self.features.ndim != 2 or not 1 <= self.features.shape[0] <= 8192
                or not 1 <= self.features.shape[1] <= 448 or self.features.dtype.kind not in 'iu'
                or np.any((self.features < 0) | (self.features > 3))):
            raise ValueError('bounded exact categorical feature table required')
        self.top = self.features.shape[1]
        self.clauses = []

    def allocate(self):
        self.top += 1
        return self.top

    def xor(self, a, b):
        c = self.allocate()
        self.clauses.extend(([-a, -b, -c], [a, b, -c], [a, -b, c], [-a, b, c]))
        return c

    def add_matching_trade(self, rows, selected):
        """One monotone clause from a literal even-group perfect matching.

        If every chosen feature preserves every pair, every induced group
        remains even. Thus at least one selected feature MUST split a pair.
        This is weaker than encoding all matchings of a large trade, but is
        sound, rejects the current candidate, and needs NO auxiliary bits.
        """
        if (not 2 <= len(rows) <= 128 or len(rows) % 2 or len(set(rows)) != len(rows)
                or any(type(r) is not int or not 0 <= r < len(self.features) for r in rows)
                or any(type(i) is not int or not 0 <= i < self.features.shape[1] for i in selected)):
            raise ValueError('bounded literal matching rows and selected features required')
        groups = {}
        for r in rows:
            groups.setdefault(tuple(map(int, self.features[r, selected])), []).append(r)
        if any(len(g) % 2 for g in groups.values()):
            raise ValueError('matching source must have only even selected-feature groups')
        remaining = [list(g) for g in groups.values()]
        pairs = []
        split = 0
        while any(remaining):
            choices = []
            for g, values in enumerate(remaining):
                for i in range(len(values)):
                    for j in range(i):
                        a, b = values[i], values[j]
                        mask = sum(1 << int(k) for k in np.flatnonzero(self.features[a] != self.features[b]))
                        choices.append(((split | mask).bit_count(), a, b, g, mask))
            _, a, b, g, mask = min(choices)
            split |= mask
            pairs.append([a, b])
            remaining[g].remove(a)
            remaining[g].remove(b)
        clause = [i+1 for i in range(self.features.shape[1]) if split >> i & 1]
        if any(i+1 in clause for i in selected):
            raise ValueError('matching cut does not reject its source selection')
        self.clauses.append(clause)
        return dict(rows=list(rows), encoding='literal_even_group_matching_monotone_cut',
                    paired_original_rows=pairs, clause_feature_literals=clause, clauses_added=1)

    def add_trade(self, rows):
        if (len(rows) < 2 or len(rows) > 16 or len(set(rows)) != len(rows)
                or any(type(r) is not int or not 0 <= r < len(self.features) for r in rows)):
            raise ValueError('bounded2..16 distinct literal trade rows required')
        table = self.features[rows]
        start = len(self.clauses)
        if len(rows) in (2, 4):
            odd, directions = [], {}
            for i, values in enumerate(table.T):
                parts = tuple(sorted(sum(1 << j for j, v in enumerate(values) if v == label)
                                     for label in set(map(int, values))))
                if any(p.bit_count() & 1 for p in parts):
                    odd.append(i+1)
                elif len(parts) == 2:
                    directions.setdefault(parts, []).append(i+1)
            if len(directions) < 2:
                self.clauses.append(odd)
            else:
                # Exclude every candidate whose nonconstant selected even
                # features all lie in one partition direction.
                for p in directions:
                    self.clauses.append([*odd, *[v for q, vs in directions.items() if q != p for v in vs]])
            kind = 'literal_odd_or_distinct_even_partition_cut'
        else:
            equivalent = {}
            for r in range(len(rows)):
                for s in range(r):
                    v = self.allocate()
                    equivalent[r, s] = equivalent[s, r] = v
                    separators = [i+1 for i in range(table.shape[1]) if table[r, i] != table[s, i]]
                    self.clauses.extend([-v, -x] for x in separators)
                    self.clauses.append([v, *separators])
            odd_group = []
            for r in range(len(rows)):
                eq = [equivalent[r, s] for s in range(len(rows)) if s != r]
                parity = eq[0]
                for v in eq[1:]:
                    parity = self.xor(parity, v)
                # A row is itself in its equivalence class, so odd class size
                # means EVEN parity among its other equivalent rows.
                odd_group.append(-parity)
            self.clauses.append(odd_group)
            kind = 'literal_pair_equivalence_and_odd_group_cut'
        if self.top > 250000 or len(self.clauses) > 1000000:
            raise ValueError('finite feature-selector CNF guard reached')
        return dict(rows=list(rows), encoding=kind, clauses_added=len(self.clauses)-start)


def validate_trade(B, target, rows):
    if (not rows or len(set(rows)) != len(rows) or any(type(r) is not int or not 0 <= r < len(B) for r in rows)
            or len(rows) % 2 or np.any(np.asarray(B)[rows].sum(axis=0) % 2)
            or sum(target >> r & 1 for r in rows) % 2 != 1):
        raise ValueError('row trade must annihilate EVERY physical affine column and separate carry')


def search(B, target, count_forms, wire_forms, *, count_count=3, wire_count=1, seconds=75, seed_trades=()):
    from pysat.card import CardEnc, EncType
    from pysat.solvers import Solver
    if (count_count not in (3, 4) or wire_count not in (0, 1, 2)
            or 2*count_count+wire_count > 8 or not .1 <= seconds <= 150):
        raise ValueError('bounded three/four-count andzero/one/two-port family required')
    context = GroupProblem(B, target, maximum_groups=1 << (2*count_count+wire_count))
    B = context.B
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    def values(forms, height):
        canonical = set()
        for f in forms:
            if len(f) != A.shape[1] or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
                raise ValueError('bounded exact feature form required')
            canonical.add(min(tuple(f), (height-f[0], *[-v for v in f[1:]])))
        fs = sorted(canonical)
        data = A @ np.asarray(fs, dtype=np.int64).T
        if np.any((data < 0) | (data > height)):
            raise ValueError('feature bank failed full-care integer range')
        return fs, data
    if not count_count <= len(count_forms) <= 128 or not wire_count <= len(wire_forms) <= 320:
        raise ValueError('finite count/readout banks required')
    counts, C = values(count_forms, 3)
    wires, V = values(wire_forms, 1) if wire_forms else ([], np.empty((len(B), 0), dtype=np.int64))
    if len(counts) < count_count or len(wires) < wire_count:
        raise ValueError('enough DISTINCT source features required')
    features = np.column_stack((C, V))
    master = TradeCNF(features)
    for literals, k in ((list(range(1, len(counts)+1)), count_count),
                         (list(range(len(counts)+1, features.shape[1]+1)), wire_count)):
        if not literals:
            if k:
                raise ValueError('nonempty selection bank required')
            continue
        card = CardEnc.equals(lits=literals, bound=k, top_id=master.top, encoding=EncType.seqcounter)
        master.top = card.nv
        master.clauses.extend(card.clauses)
    report = dict(status='feature_master_budget_NOT_infeasibility', point=None,
        count_forms=[list(f) for f in counts], wire_forms=[list(f) for f in wires],
        required_counts=count_count, required_Boolean_ports=wire_count, declared_group_budget=context.maximum_groups,
        count_combinations=comb(len(counts), count_count), wire_combinations=comb(len(wires), wire_count),
        trades=[], master_calls=0, slave_calls=0, complete_iterator=False,
        scope='ANY function ofthe declared count/readout features fromTHIS finitebank,ANYold affinephase. '
              'Functional positives NOT QUBO entries;native UNSAT requires independent proof beforeexclusion claims.')
    for rows in seed_trades:
        validate_trade(B, target, rows)
        report['trades'].append(dict(seed=True, **master.add_trade(rows)))
    started = time.monotonic()
    with Solver(name='g4' if sys.platform != 'win32' else 'm22', bootstrap_with=master.clauses) as solver:
        cursor = len(master.clauses)
        for iteration in range(2000):
            remaining = seconds-(time.monotonic()-started)
            if remaining < .01:
                break
            timer = Timer(remaining, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            report['master_calls'] += 1
            if answer is None:
                break
            if answer is False:
                report.update(status='feature_master_native_UNSAT_NOT_independently_certified', complete_iterator=True)
                break
            assignment = set(v for v in solver.get_model() if v > 0)
            ci = [i for i in range(len(counts)) if i+1 in assignment]
            wi = [i for i in range(len(wires)) if len(counts)+i+1 in assignment]
            if len(ci) != count_count or len(wi) != wire_count:
                raise ValueError('feature master violated exact cardinality')
            keys = sum((4**j*C[:, i] for j, i in enumerate(ci)), np.zeros(len(B), dtype=np.int64))
            for j, i in enumerate(wi):
                keys += ((4**count_count) << j)*V[:, i]
            result = context.solve(keys)
            report['slave_calls'] += 1
            if result['point'] is not None:
                report.update(status='FULL_CARE_feature_relation_NEEDS_local_QUBO', point=dict(
                    count_forms=[list(counts[i]) for i in ci], wire_forms=[list(wires[i]) for i in wi],
                    count_indices=ci, wire_indices=wi, **result['point']))
                break
            rows = result['witness_rows']
            validate_trade(B, target, rows)
            try:
                cut = (master.add_trade(rows) if len(rows) <= 4 else
                       master.add_matching_trade(rows, [*ci, *[len(counts)+i for i in wi]]))
            except ValueError as error:
                if 'guard' not in str(error) and '2..16' not in str(error):
                    raise
                report.update(status='feature_master_encoding_guard_NOT_infeasibility', guard=str(error))
                break
            report['trades'].append(dict(seed=False, source_count_indices=ci, source_wire_indices=wi, **cut))
            for clause in master.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(master.clauses)
    report.update(CNF_variables=master.top, CNF_clauses=len(master.clauses), seconds=time.monotonic()-started)
    return report
