"""Exact GF(2)-Benders master for all two-count coefficient differences.

A differential dual w forces d out of radical(M_w),unless q_w(d)=w.target.
On radical(M_w),q_w is LINEAR. Each dual therefore gives one clause over
linear parities of d,without enumerating d and without quadratic SAT gates.
This master addresses geometry only; a positive is NOT a QUBO certificate.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.search_retained_geometry_height import packed, timed_solve
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.probe_retained_polarization import quadratic_value, differential_solution
from scripts.audit_retained_polarization import separator
from scripts.polish_streaming_fixed_leaf import atomic_json


def solve_linear_rows(rows, n):
    basis = {}
    for row, rhs in rows:
        while row:
            p = row.bit_length() - 1
            if p not in basis: basis[p] = (row, rhs); break
            other, value = basis[p]; row ^= other; rhs ^= value
        if not row and rhs: return None
    value = 0
    for p in sorted(basis):
        row, rhs = basis[p]
        if ((row & value).bit_count() & 1) != rhs: value ^= 1 << p
    kernel = []
    for free in range(n):
        if free in basis: continue
        v = 1 << free
        for p in sorted(basis):
            if (basis[p][0] & v).bit_count() & 1: v ^= 1 << p
        kernel.append(v)
    return value, kernel, [row for row, _ in basis.values()]


def radical_cut(Q, linear, target, witness):
    n = len(Q)
    if any((witness & v).bit_count() & 1 for v in linear):
        raise ValueError('dual must annihilate every free retained-high-bit column')
    rows = [sum(((witness & Q[i][j]).bit_count() & 1) << j for j in range(n)) for i in range(n)]
    _, kernel, independent = solve_linear_rows([(row, 0) for row in rows], n)
    values = [(k, (witness & quadratic_value(Q, k)).bit_count() & 1) for k in kernel]
    solved = solve_linear_rows(values, n)
    if solved is None: raise ValueError('quadratic form failed linearity on its polar radical')
    character = solved[0]
    if any((r & k).bit_count() & 1 for r in rows for k in kernel):
        raise ValueError('radical basis does not annihilate polar rows')
    return dict(dual=witness, polar_rows=independent, radical_character=character,
                target_character=(witness & target).bit_count() & 1, radical_dimension=len(kernel))


def cut_accepts(cut, difference):
    return any((row & difference).bit_count() & 1 for row in cut['polar_rows']) or (
        ((cut['radical_character'] & difference).bit_count() & 1) == cut['target_character'])


class ExactCutBank:
    """Vectorized exact parity replay, plus a short incremental tail."""
    def __init__(self, cuts):
        self.cuts = cuts; self.count = 0; self.vectorized = True
        self.byte_parity = np.asarray([v.bit_count() & 1 for v in range(256)], dtype=np.uint8)

    def accepts_all(self, difference):
        if difference.bit_length() > 64 or not self.vectorized:
            return all(cut_accepts(c, difference) for c in self.cuts)
        if not self.count or len(self.cuts) - self.count >= 64:
            masks = []; starts = []; ends = []; flips = []
            for cut in self.cuts:
                starts.append(len(masks)); masks.extend(cut['polar_rows'])
                ends.append(len(masks)); masks.append(cut['radical_character'])
                flips.append(1 - cut['target_character'])
            if any(v.bit_length() > 64 for v in masks):
                self.vectorized = False
                return all(cut_accepts(c, difference) for c in self.cuts)
            self.masks = np.asarray(masks, dtype=np.uint64)
            self.starts = np.asarray(starts, dtype=np.int64)
            self.ends = np.asarray(ends, dtype=np.int64)
            self.flips = np.asarray(flips, dtype=np.uint8)
            self.count = len(self.cuts)
        if self.count:
            values = self.masks & np.uint64(difference)
            if hasattr(np,'bitwise_count'):
                parity = np.bitwise_count(values) & 1
            else:
                # Main research venv uses NumPy1.x; the isolated CP venv2.x.
                parity = np.bitwise_xor.reduce(self.byte_parity[values.view(np.uint8).reshape(-1,8)],axis=1)
            parity[self.ends] ^= self.flips
            if not np.all(np.maximum.reduceat(parity, self.starts)): return False
        return all(cut_accepts(c, difference) for c in self.cuts[self.count:])


def polar_rank(Q, witness):
    basis = {}
    for row in Q:
        value = sum(((witness & v).bit_count() & 1) << j for j, v in enumerate(row))
        while value:
            p = value.bit_length() - 1
            if p not in basis: basis[p] = value; break
            value ^= basis[p]
    return len(basis)


def low_rank_separators(columns, rhs, Q, *, maximum_candidates=128, maximum_cuts=4):
    """Exact duals, ranked heuristically for larger excluded subspaces.

    Minimal rank is not claimed. Every returned vector independently
    annihilates every differential/free column and separates the RHS.
    """
    basis = {}
    for column in columns:
        value = column
        while value:
            p = value.bit_length() - 1
            if p not in basis: basis[p] = value; break
            value ^= basis[p]
    width = max([rhs.bit_length(), *(v.bit_length() for v in columns)])
    duals = []
    for p in range(width):
        if p in basis: continue
        w = 1 << p
        for q in sorted(basis):
            if (w & basis[q]).bit_count() & 1: w ^= 1 << q
        duals.append(w)
    positive = sorted((w for w in duals if (w & rhs).bit_count() & 1), key=lambda w: (w.bit_count(), w))
    zero = sorted((w for w in duals if not ((w & rhs).bit_count() & 1)), key=lambda w: (w.bit_count(), w))
    if not positive: raise ValueError('infeasible differential has no separating dual')
    ranked = {w: polar_rank(Q, w) for w in positive[:maximum_candidates]}
    # Two bounded local descent passes retain exact feasibility of the dual.
    current = min(ranked, key=lambda w: (ranked[w], w.bit_count(), w))
    for _ in range(2):
        proposals = [current ^ z for z in zero[:32]]
        for w in proposals:
            if w not in ranked: ranked[w] = polar_rank(Q, w)
        best = min(ranked, key=lambda w: (ranked[w], w.bit_count(), w))
        if ranked[best] >= ranked[current]: break
        current = best
    minimum = min(ranked.values())
    chosen = sorted((w for w in ranked if ranked[w] == minimum), key=lambda w: (w.bit_count(), w))[:maximum_cuts]
    for w in chosen:
        if any((w & c).bit_count() & 1 for c in columns) or not ((w & rhs).bit_count() & 1):
            raise ValueError('rank-selected dual failed exact annihilation')
    return chosen, dict(dual_basis_dimension=len(duals), rank_candidates=len(ranked), selected_ranks=[ranked[w] for w in chosen])


def encode_cut(cnf, variables, cut):
    def parity(mask):
        literal = -cnf.truth
        for i in range(len(variables)):
            if mask >> i & 1: literal = cnf.xor(literal, variables[i])
        return literal
    clause = [parity(row) for row in cut['polar_rows']]
    last = parity(cut['radical_character'])
    clause.append(last if cut['target_character'] else -last)
    cnf.clauses.append(clause)


def differential_columns(Q, difference):
    out = []
    for row in Q:
        value = 0
        for i, v in enumerate(row):
            if difference >> i & 1: value ^= v
        out.append(value)
    return out


def run(source, dual_bank, output, *, seconds=60, resume=None, rank_separation=False, checkpoint_seconds=2):
    from pysat.solvers import Solver
    started = time.monotonic(); deadline = started + seconds
    if not 1 <= seconds <= 120 or not .25 <= checkpoint_seconds <= 10: raise ValueError('bounded radical master required')
    if output.exists(): raise ValueError('fresh immutable master result required')
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}; meta = json.loads(str(f['metadata']))
    n = len(arrays['inverse_numerator']) - 1; Q = [[0] * n for _ in range(n)]
    for (i, j), row in zip(combinations(range(n), 2), arrays['quadratic']): Q[i][j] = Q[j][i] = packed(row)
    linear = [packed(row) for row in arrays['linear']]; target = packed(arrays['target'])
    with np.load(dual_bank, allow_pickle=False) as f:
        bm = json.loads(str(f['metadata'])); words = f['dual_words']
    if bm['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest(): raise ValueError('dual bank belongs to another model')
    counts = Counter(packed(row) for row in words)
    resume_sha = None
    if resume is not None:
        previous = json.loads(resume.read_text())
        if previous['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
            raise ValueError('resume belongs to another exact care/teacher model')
        for cut in previous['cuts']:
            if radical_cut(Q, linear, target, cut['dual']) != cut:
                raise ValueError('resume contains a changed or noncanonical radical cut')
            if cut['dual'] not in counts:
                counts[cut['dual']] = 0
        resume_sha = hashlib.sha256(resume.read_bytes()).hexdigest()
    cnf = WeightedCNF(n); variables = list(range(1, n + 1)); cuts = []
    for w, _ in counts.most_common():
        cut = radical_cut(Q, linear, target, w); encode_cut(cnf, variables, cut); cuts.append(cut)
    result = dict(format='cryptoqubo.polarization-radical-master.v1',
        status='all_difference_geometry_master_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), source_metadata=meta,
        dual_bank_sha256=hashlib.sha256(dual_bank.read_bytes()).hexdigest(), cuts=cuts,
        resume_sha256=resume_sha,
        low_rank_dual_separation=rank_separation, checkpoint_interval_seconds=checkpoint_seconds,
        queries=[], seed_dual_constraints=len(cuts), all_difference_masks_searched_symbolically=True,
        height_labelability_NOT_decided=True, public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True, exist_ok=True); seen = set(counts)
    bank = ExactCutBank(cuts); timings = Counter(); last_save = time.monotonic(); saves = 0
    atomic_json(output, result)
    with Solver(name='g4', bootstrap_with=cnf.clauses, with_proof=True) as sat:
        while time.monotonic() < deadline:
            before = time.monotonic(); state = timed_solve(sat, min(5, max(.01, deadline - before)))
            record = dict(SAT_status='SAT' if state is True else 'UNSAT' if state is False else 'UNKNOWN', SAT_seconds=time.monotonic() - before)
            if state is not True:
                result['queries'].append(record)
                if state is False:
                    result['status'] = 'solver_reported_all_two_count_geometry_UNSAT_REQUIRES_proof_replay'
                    file = output.with_suffix('.drup'); file.write_text('\n'.join(sat.get_proof()) + '\n')
                    result['proof_sha256'] = hashlib.sha256(file.read_bytes()).hexdigest()
                break
            assignment = {abs(v): v > 0 for v in sat.get_model()}
            d = sum(int(assignment[v]) << i for i, v in enumerate(variables)); record['difference'] = d
            before = time.monotonic()
            if not bank.accepts_all(d): raise ValueError('master violated its explicit radical cut')
            timings['exact_cut_replay_seconds'] += time.monotonic() - before
            before = time.monotonic()
            solved = differential_solution(Q, linear, target, d)
            timings['differential_oracle_seconds'] += time.monotonic() - before
            if solved is not None:
                vector, kernel = solved; a = vector & ((1 << n) - 1); b = a ^ d
                result.update(status='joint_count_geometry_feasible_REQUIRES_height_and_native_QUBO',
                    difference=d, odd_masks=[a, b], total_retained_bit1=vector >> n, geometry_kernel=kernel)
                result['queries'].append(record); break
            columns = [*differential_columns(Q, d), *linear]
            rhs = target ^ quadratic_value(Q, d)
            before = time.monotonic()
            if rank_separation:
                witnesses, info = low_rank_separators(columns, rhs, Q); record.update(info)
            else: witnesses = [separator(columns, rhs)]
            timings['dual_selection_seconds'] += time.monotonic() - before
            before = time.monotonic(); guarded = False
            for w in witnesses:
                if w is None or w in seen: raise ValueError('new master point lacks a new exact differential separator')
                cut = radical_cut(Q, linear, target, w)
                if cut_accepts(cut, d): raise ValueError('exact radical cut failed to reject its witness point')
                # Conservative preflight avoids partially appended gate state.
                need = sum(row.bit_count() for row in [*cut['polar_rows'],cut['radical_character']])
                if cnf.top + need >= cnf.maximum:
                    result['status'] = 'radical_master_CNF_guard_NOT_infeasibility'; guarded = True; break
                top = len(cnf.clauses); encode_cut(cnf, variables, cut)
                for clause in cnf.clauses[top:]: sat.add_clause(clause)
                cuts.append(cut); seen.add(w)
            timings['cut_construction_and_encoding_seconds'] += time.monotonic() - before
            result['queries'].append(record)
            result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses), stage_timings=dict(timings))
            if time.monotonic() - last_save >= checkpoint_seconds:
                before = time.monotonic(); atomic_json(output, result); saves += 1
                timings['checkpoint_write_seconds'] += time.monotonic() - before; last_save = time.monotonic()
            if guarded: break
    file = output.with_suffix('.cnf')
    with file.open('w') as stream:
        stream.write(f'p cnf {cnf.top} {len(cnf.clauses)}\n')
        for clause in cnf.clauses: stream.write(' '.join(map(str, clause)) + ' 0\n')
    result.update(seconds=time.monotonic() - started, SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses),
                  stage_timings=dict(timings), periodic_checkpoint_writes=saves,
                  final_CNF_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    atomic_json(output, result); print({k: result.get(k) for k in ('status', 'difference', 'seed_dual_constraints', 'seconds')}, flush=True); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'dual-bank', 'output'): p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--seconds', type=float, default=60)
    p.add_argument('--resume', type=Path)
    p.add_argument('--rank-separation', action='store_true')
    p.add_argument('--checkpoint-seconds', type=float, default=2)
    a = p.parse_args(); run(a.source, a.dual_bank, a.output, seconds=a.seconds, resume=a.resume,
                          rank_separation=a.rank_separation, checkpoint_seconds=a.checkpoint_seconds)
