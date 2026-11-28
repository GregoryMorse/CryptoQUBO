"""Screen heterogeneous projective digit banks for compact prime squares."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _lift_root_labels, _parent_chart
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.admit_anchored_prime_squares import candidate_parents
from scripts.polish_streaming_fixed_leaf import atomic_json


def directions(rows, kernel, prime):
    """One direction simultaneously nonzero wherever the subspace permits."""
    k = rows.shape[1]
    values = rows @ kernel[:, :k].T % prime
    active = np.flatnonzero(values.any(axis=1))
    if not len(active):
        return None
    last = {int(i): int(np.flatnonzero(values[i])[-1]) for i in active}
    choice = np.zeros(len(kernel), dtype=np.int64)
    for j in range(len(kernel)):
        forbidden = {int(-values[i, :j] @ choice[:j])*pow(int(values[i, j]), -1, prime) % prime
                     for i in active if last[int(i)] == j}
        choice[j] = next(v for v in range(prime) if v not in forbidden)
    direction = choice @ kernel % prime
    if not np.array_equal(np.flatnonzero((rows @ direction[:k]) % prime), active):
        raise ValueError('projective hyperplane avoidance failed')
    return sum(1 << int(i) for i in active), direction.tolist()


def census(parent, slack=0):
    p, d, z, rows, l, r, x, y = _parent_chart(parent, None)
    _lift_root_labels(p, rows, l, r, x, y)
    digits = (p-1).bit_length()
    budget = 4*(p*p-1).bit_length() - d + slack
    # Enumerate every support of the verified root chart. A bank is an
    # independently gated binary choice, optionally using an explicit selector.
    best = {}
    passes = 0
    for s in range(1, d+1):
        for support in combinations(range(d), s):
            sub = rows[:, [0, *(j+1 for j in support)]]
            k = s+1
            space = nullspace_mod_prime(np.column_stack((-y[:, None]*sub, x[:, None]*sub)), p)
            if directions(sub, space, p) is None:
                continue
            passes += 1

            def keep(kernel, anchor, cost):
                ans = directions(sub, kernel, p)
                if ans is None:
                    return
                mask, row = ans
                if mask not in best or cost < best[mask]['cost']:
                    best[mask] = dict(mask=mask, cost=cost, support=support,
                                      anchor=anchor, direction=row)

            keep(space, None, s+1)
            # If every nonzero root chart word ate the same space, we still
            # must check the outside Boolean anchors, not just parent zeros.
            for word in range(1 << s):
                a = np.array((1, *(word>>i&1 for i in range(s))))
                constraints = np.stack((space[:, :k] @ a, space[:, k:] @ a)) % p
                ker = nullspace_mod_prime(constraints, p) @ space % p
                keep(ker, word, s)
    minima = [min((r['cost'] for mask,r in best.items() if mask>>i&1), default=None)
              for i in range(len(z))]
    report = dict(prime=p, parent=inverse_leaf_fingerprint(parent), parent_width=d,
                  bank_budget=budget, minimum_active_banks_per_root=digits,
                  minimum_bank_cost_per_root=minima, projective_supports=passes,
                  envelope_profiles=list(best.values()), roots=x.tolist())
    if None in minima or max(minima)*digits > budget:
        return dict(report, status='exact_rootwise_width_obstruction')
    vals = list(best.values())
    a = np.array([[v['mask']>>i&1 for v in vals] for i in range(len(z))], dtype=np.int64)
    c = np.array([v['cost'] for v in vals], dtype=np.int64)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        fit = milp(c, integrality=np.ones(len(c)), bounds=Bounds(0, digits),
                   constraints=LinearConstraint(a, digits, np.inf),
                   options={'time_limit': 3, 'threads': 1})
    if fit.x is None:
        return dict(report, status='cover_search_unresolved', solver_status=int(fit.status))
    u = np.rint(fit.x).astype(np.int64)
    if np.min(a @ u) < digits or min(u)<0 or max(u)>digits:
        raise ValueError('integer cover incumbent failed exact replay')
    bank  = [(int(i),int(n)) for i,n in enumerate(u) if n]
    return dict(report, status='count_cover', count_cover=bank, count_cover_cost=int(c@u),
                solver_status=int(fit.status))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--primes', nargs='+', type=int, default=(29,31))
    parser.add_argument('--slack', type=int, default=0)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('fresh receipt required')
    records = []
    seen = set()
    for leaf in candidate_parents(json.loads(SHARED_CATALOG.read_bytes())):
        if leaf['modulus'] not in args.primes or leaf['target']!=1 or leaf['variables']>11:
            continue
        key = inverse_leaf_fingerprint(leaf)
        if key in seen:
            continue
        seen.add(key)
        parent = {k: leaf[k] for k in PARENT_FIELDS}
        try:
            row = census(parent, args.slack)
        except ValueError as exc:
            row = dict(prime=parent['modulus'], parent=key, status='unsupported', reason=str(exc))
        print({k:v for k,v in row.items() if k not in ('envelope_profiles','roots')}, flush=True)
        records.append(row)
        atomic_json(args.output, dict(records=records, slack=args.slack))


if __name__ == '__main__':
    main()
