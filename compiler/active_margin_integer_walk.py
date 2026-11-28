"""Deterministic integer-lattice walk for sparse energy deficits."""

from itertools import combinations
import time

import numpy as np


def repair_walk(start, basis, features, minimum, cap, *, deadline, steps=35,
                pair_pivots=12, seed=0):
    """Try signed lattice rows and paired moves, always preserving equalities.

    Score every move by the exact sum of current inequality deficits, with
    bound violations treated as additional energy rows. A small shortlist
    based on the violated rows steers the paired trials. This is a heuristic,
    not a decision procedure; a returned point needs a full-cube audit.
    """
    q = np.asarray(start, dtype=np.int64).copy()
    B = np.asarray(basis, dtype=np.int64)
    F = np.asarray(features, dtype=np.int64)
    lower = np.asarray(minimum, dtype=np.int64)
    if (q.ndim != 1 or not 1 <= len(q) <= 211 or B.ndim != 2
            or not 1 <= len(B) <= len(q) or B.shape[1] != len(q)
            or F.shape != (len(lower), len(q)) or not 1 <= len(F) <= 14000
            or np.max(np.abs(B)) > 100000 or np.max(np.abs(q)) > 1000000
            or np.any((F != 0) & (F != 1)) or np.max(np.abs(lower)) > 1000000
            or not 1 <= cap <= 100000 or not 1 <= pair_pivots <= 24
            or not 1 <= steps <= 120):
        raise ValueError('bounded exact integer margin neighborhood required')

    D = np.vstack((B, -B))
    changes = D @ F.T
    worst_single = np.max(np.abs(changes), axis=0)
    slack = F @ q - lower
    best = q.copy()
    rng = np.random.default_rng(seed)
    seen = {q.tobytes()}
    trials = 0

    def score(positions, slacks):
        excess = np.maximum(np.abs(positions[:, :-1]) - cap, 0)
        loss = np.maximum(-slacks, 0)
        return loss.sum(axis=1) + excess.sum(axis=1), (
            np.count_nonzero(loss, axis=1) + np.count_nonzero(excess, axis=1)
        )

    def current_rank():
        a, b = score(q[None], slack[None])
        return int(a[0]), int(b[0])

    best_rank = initial_rank = current_rank()
    for iteration in range(steps):
        if best_rank == (0, 0) or time.monotonic() >= deadline:
            break
        # All other rows provably cannot become negative in a two-row move.
        take = slack < 2 * worst_single
        S = slack[take]
        E = changes[:, take]
        issues = S < 0
        variants = []

        def consider(move, energy, combos):
            nonlocal trials
            points = q + move
            a, b = score(points, S + energy)
            trials += len(points)
            order = np.lexsort((np.sum(np.abs(move), axis=1), b, a))
            for i in order[:18]:
                if points[i].tobytes() not in seen:
                    variants.append((int(a[i]), int(b[i]), rng.random(), combos[i]))
                    break

        singles = [(i,) for i in range(len(D))]
        consider(D, E, singles)
        # Prioritize moves that help the current violated rows; also rotate
        # through basis directions that this greedy ordering would omit.
        if np.any(issues):
            steering = np.maximum(-(S[issues] + E[:, issues]), 0).sum(axis=1)
            order = np.lexsort((np.sum(np.abs(D), axis=1), steering))
        else:
            order = np.argsort(np.abs(q[:-1] + D[:, :-1]).max(axis=1), kind='stable')
        pivots = set(map(int, order[:pair_pivots]))
        pivots.update(map(int, rng.choice(len(D), min(6, len(D)), replace=False)))
        pairs = [(i, j) for i, j in combinations(range(len(D)), 2)
                 if (i in pivots or j in pivots) and abs(i-j) != len(B)]
        for begin in range(0, len(pairs), 96):
            if time.monotonic() >= deadline:
                break
            block = pairs[begin:begin+96]
            i, j = np.asarray(block).T
            consider(D[i]+D[j], E[i]+E[j], block)
        if not variants:
            break
        # Allow non-improving escapes but never forget the best exact point.
        a, b, _, combo = min(variants)
        q += D[list(combo)].sum(axis=0)
        slack += changes[list(combo)].sum(axis=0)
        seen.add(q.tobytes())
        if (a, b) < best_rank:
            best_rank = a, b
            best = q.copy()
    checked = F @ best - lower
    a, b = score(best[None], checked[None])
    if (int(a[0]), int(b[0])) != best_rank:
        raise AssertionError('incremental margin score did not replay')
    return tuple(map(int, best)), dict(initial_rank=initial_rank, final_rank=best_rank,
        evaluated_moves=trials, visited_points=len(seen), balanced_pairs=True)
