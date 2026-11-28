"""Exhaustively test two-bit state sections for the actual weighted trit decoders."""

import argparse
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.ternary_midpoint_extension import pair_keys, solve_ternary_rows
from compiler.ternary_phase_cells import PAIR_MONOMIALS, actual_states
from compiler.ternary_shifted_series import _recycled_midpoint, add
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.search_two_state_ternary_mod9 import care_rows, exact_rejection, replay_all, replay_rejection


@lru_cache(maxsize=1)
def sections():
    """Enumerate every section modulo two state complements, fixing z(0,0)=00."""
    ids = np.arange(4**8, dtype=np.int64)
    words = np.zeros((len(ids), 9), dtype=np.int8)
    words[:, (0, 1, 2, 3, 5, 6, 7, 8)] = (ids[:, None] >> (2*np.arange(8))) & 3
    states = (words[:, :, None] >> np.arange(2)) & 1
    rows = np.asarray([states[:, 3*i+j] - states[:, 3*i+1] - states[:, 3+j]
                       for i, j in product((0, 2), repeat=2)]).transpose(1, 0, 2)
    rank_two = np.full(len(ids), False)
    pivots = []
    for i, j in combinations(range(4), 2):
        det = rows[:, i, 0] * rows[:, j, 1] - rows[:, i, 1] * rows[:, j, 0]
        chosen = np.flatnonzero((det % 3 != 0) & ~rank_two)
        pivots.append((i, j, chosen, det[chosen]))
        rank_two[chosen] = True
    rest = np.flatnonzero(~rank_two)
    pix = (rows[rest] @ np.array(list(product(range(3), repeat=2)), dtype=np.int64).T) % 3
    return words, rows, pivots, rest, pix


def fits(tables, exponent):
    """Yield sections and state weights for multiple readouts, simultaneously.

    Removing row/column terms leaves four cross differences. Their values
    specify the entire additive quotient, so these equations are necessary
    and sufficient. Unit pivots are vectorized; all others use exact lifting.
    """
    modulus = 3**exponent
    words, rows, pivots, rest, pix = sections()
    T = np.asarray(tables, dtype=np.int64).reshape(-1, 3, 3)
    targets = np.asarray([T[:, i, j]-T[:, i, 1]-T[:, 1, j]+T[:, 1, 1]
                          for i, j in product((0, 2), repeat=2)]) % modulus
    for i, j, ids, det in pivots:
        R = rows[ids]
        inverse = np.zeros(len(ids), dtype=np.int64)
        for d in np.unique(det):
            inverse[det == d] = pow(int(d), -1, modulus)
        U = np.stack((R[:, j, 1, None]*targets[i] - R[:, i, 1, None]*targets[j],
                      R[:, i, 0, None]*targets[j] - R[:, j, 0, None]*targets[i]), axis=1)
        U = U*inverse[:, None, None] % modulus
        keep = ((R @ U - targets) % modulus == 0).all(axis=(1, 2))
        yield from zip(words[ids[keep]].tolist(), U[keep].transpose(0, 2, 1).tolist())

    viable = np.ones(len(rest), dtype=bool)
    for target in targets.T:
        viable &= (pix == target[None, :, None] % 3).all(axis=1).any(axis=1)
    for k in rest[viable]:
        all_weights = []
        for target in targets.T:
            W = solve_ternary_rows(rows[k].tolist(), target.tolist(), exponent)
            if W is None:
                break
            all_weights.append(W)
        else:
            yield words[k].tolist(), all_weights


def semantic_states(tables, words, weights, modulus):
    """Complete allowed state sets of the witness-generated affine readouts."""
    states = ((0, 0), (1, 0), (0, 1), (1, 1))
    additive, allowed = [], set()
    for table, (h, k) in zip(tables, weights, strict=True):
        e = [(v-h*(w & 1)-k*(w >> 1)) % modulus for v, w in zip(table, words, strict=True)]
        f = [e[3*i+1]-e[4] for i in range(3)]
        g = [e[3+j] for j in range(3)]
        if any((e[3*i+j]-f[i]-g[j]) % modulus for i, j in product(range(3), repeat=2)):
            raise ValueError("affine witness quotient did not replay")
        additive.append((f, g, h, k))
    for i, j, state in product(range(3), range(3), range(4)):
        a, b = states[state]
        if all((f[i]+g[j]+h*a+k*b-table[3*i+j]) % modulus == 0
               for table, (f, g, h, k) in zip(tables, additive, strict=True)):
            allowed.add((3*i+j, state))
    return additive, allowed


def _state_bits(a):
    return (a & 1, a >> 1)


def _cross_rows(words):
    z = np.array([_state_bits(w) for w in words])
    return [(z[3*i+j]-z[3*i+1]-z[3+j]+z[4]).tolist() for i, j in product((0,2), repeat=2)]


def scaled_product_floor(v, prior_proofs, *, replay_only=False):
    """Exclude two bits for 3**v*t*u modulo 3**(v+2), without dividing weights.

    For nonunit pivot sections, an off-section state is deemed permissible
    if *any* compatible choice of affine weights gives it the same readout
    as the selected state. This only relaxes the separator inequalities.
    """
    p = 3**v
    table = [p*t*u for t,u in product((-1,0,1), repeat=2)]
    care = care_rows()
    careflat = sorted(k for row in care for k in row)
    F = features(range(64), 6)[1].astype(np.int64)
    H = F[careflat]
    arithmetic, checks, degenerate, witnesses = 0, 0, 0, []
    for words, ws in fits([table], v+2):
        arithmetic += 1
        # Swapping the two state coordinates preserves both energy and
        # readout. The section must appear exactly once up to this symmetry.
        if words > [((w & 1) << 1) + (w >> 1) for w in words]:
            continue
        rank_two = any(d % 3 for d in _minors(words))
        if rank_two:
            if any(w % p for w in ws[0]):
                raise ValueError('unit-pivot weights do not divide by the common scale')
            # Both f and g can then also be chosen divisible, with the exact
            # permitted-state sets unchanged under division.
        else:
            degenerate += 1
        _, valid = semantic_states([table], words, ws, 9*p)
        if not rank_two:
            R, rhs = _cross_rows(words), [p, -p, -p, p]
            extra = {}
            for i, w in enumerate(words):
                a,b = _state_bits(w)
                for j in range(4):
                    if (i,j) in valid:
                        continue
                    c,d = _state_bits(j)
                    delta = (c-a,d-b)
                    if delta < (0,0):
                        delta = (-delta[0],-delta[1])
                    if delta not in extra:
                        extra[delta] = solve_ternary_rows(R+[list(delta)], rhs+[0], v+2) is not None
                    if extra[delta]:
                        valid.add((i,j))
        z = tuple(care[i][w] for i,w in enumerate(words))
        good = {care[k][s] for k,s in valid}
        b = np.array([int(w not in good) for w in careflat], dtype=np.int64)
        sig = (z,tuple(b.tolist()))
        if sig not in prior_proofs:
            if replay_only:
                raise ValueError('missing scaled-product Farkas proof')
            prior_proofs[sig] = exact_rejection(H,b,F[list(z)])
        if prior_proofs[sig] is None:
            witnesses.append(dict(words=words, allowed=sorted(valid)))
        else:
            replay_rejection(H,b,F[list(z)],prior_proofs[sig])
            checks += 1
    return dict(valuation=v,full_modulus=9*p,arithmetic_sections=arithmetic,
                checked_up_to_state_swap=checks,nonunit_pivot_sections=degenerate,unresolved=witnesses)


def scan(exponent):
    A, D = map(dict, _recycled_midpoint(exponent))
    modulus = 3**exponent
    X, Y = add(A, D, modulus), add(A, D, modulus, -1)
    care = care_rows()
    allowed_words = sorted(w for ws in care for w in ws)
    F = features(range(64), 6)[1].astype(np.int64)
    rows = []
    for i, j in combinations(range(1, exponent), 2):
        L, R = (tuple(c.get(k, 0) for k in pair_keys(exponent, i, j)) for c in (X, Y))
        if not any(L+R):
            continue
        before = actual_states(L, R, modulus)[0]
        valuation = 0
        while all(v % 3**(valuation+1) == 0 for v in L+R):
            valuation += 1
        scale = 3**valuation
        m = modulus//scale
        tables = [[sum((w//scale) * t**a * u**b for w, (a, b) in zip(weights, PAIR_MONOMIALS)) % m
                   for t, u in product((-1, 0, 1), repeat=2)] for weights in (L, R)]
        # Univariate shifts do not affect fits. Independent exact verification
        # below evaluates both complete weighted readouts, not only an isolated product.
        projections = list(fits(tables, exponent-valuation))
        row = dict(site=(i, j), before=before, effective_modulus=m,
                   coefficients=[L, R], arithmetic_sections=len(projections),
                   lp_infeasible=0, exact_rejections=0, candidates=0, candidate=None)
        proofs = []
        for words, weights in projections:
            additive, valid = semantic_states(tables, words, weights, m)
            z = [care[k][w] for k, w in enumerate(words)]
            good = {care[k][w] for k, w in valid}
            # For a necessary relaxation, require a strict gap only outside
            # the chosen section if the two bits uniquely identify the right
            # readouts; legitimate duplicates remain free to have zero energy.
            # In the rank-deficient case, `fits` gives one lift only, so leave
            # all non-selected cared-for rows nonnegative, not strictly positive.
            deficient = not any(d % 3 for d in _minors(words))
            b = np.array([int(w not in good) if not deficient else 0 for w in allowed_words])
            H, Z = F[allowed_words], F[z]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', OptimizeWarning)
                ans = linprog(np.zeros(F.shape[1]), A_ub=-H, b_ub=-b,
                              A_eq=Z, b_eq=np.zeros(len(Z)), bounds=(None, None),
                              options={'threads': 1}, method='highs')
            if ans.status == 2:
                row['lp_infeasible'] += 1
                proof = exact_rejection(H, b, Z)
                if proof is not None:
                    row['exact_rejections'] += 1
                    proofs.append(dict(words=words, weights=weights, dual=proof))
            elif ans.success:
                row['candidates'] += 1
                if row['candidate'] is None:
                    row['candidate'] = dict(words=words, readouts=additive, rank_deficient=deficient,
                                            relaxed_coefficients=ans.x.tolist())
            else:
                raise RuntimeError(f'unresolved local LP at site {(i,j)}: {ans.message}')
        row['proofs'] = proofs
        rows.append(row)
    return dict(exponent=exponent, sites=rows)


def exact_chart_floor(exponent, pure_product_receipt, *, saved=None):
    """Combine exact arithmetic non-fit with the universal mod-9 obstruction.

    A fixed-sign restriction remains quadratic for every unrestricted local
    QUBO. Both readouts are affine on the same state bits. We assume these
    bits are private to the site, not shared between different trit pairs.
    """
    source = json.loads(pure_product_receipt.read_bytes())
    proof = replay_all(source)
    A, D = map(dict, _recycled_midpoint(exponent))
    modulus = 3**exponent
    X, Y = add(A, D, modulus), add(A, D, modulus, -1)
    rows = []
    scaled = {}
    proof_bank = {(tuple(r['z']),tuple(r['floors'])):r['dual']
                  for r in saved['replayable_farkas_bank']} if saved is not None else {}
    for i, j in combinations(range(1, exponent), 2):
        L, R = (tuple(c.get(k, 0) for k in pair_keys(exponent, i, j)) for c in (X, Y))
        if not any(L+R):
            continue
        valuation = next(v for v in range(exponent) if any(k % 3**(v+1) for k in L+R))
        scale = 3**valuation
        a, b = [tuple(w//scale for w in c) for c in (L, R)]
        m = modulus//scale
        floor = actual_states(L, R, modulus)[0]
        if (a[0]+b[0]) % 3 == 0 or any((x+y) % 3 for x, y in zip(a[1:], b[1:])):
            raise ValueError(f'projection onto a unit times the product mod 3 failed at {(i,j)}')
        if floor == 2:
            # The projection just checked uses the nested-row proof for one
            # private state bit (round2813). A union of energy-zero states
            # does not evade its hypotheses: the mixed differences force
            # the state to be unique for each trit pair.
            why, count = 'unit_product_projection_mod3_one_state_impossible', None
        elif m >= 9 and a[0] % 3 and not any(x % 9 for x in a[1:]):
            if valuation not in scaled:
                scaled[valuation] = scaled_product_floor(valuation, proof_bank, replay_only=saved is not None)
            if scaled[valuation]['unresolved']:
                raise ValueError(f'scaled-product proof is incomplete at valuation {valuation}')
            why, count = 'scaled_unit_product_two_states_impossible', None
        else:
            T = [[sum(w*t**u*z**v for w, (u, v) in zip(c, PAIR_MONOMIALS)) % m
                  for t, z in product((-1, 0, 1), repeat=2)] for c in (a, b)]
            count = sum(1 for _ in fits(T, exponent-valuation))
            if count:
                raise ValueError(f'unresolved weighted site {(i,j)}: {count} sections')
            why = 'no_two_bit_affine_arithmetic_section'
        rows.append(dict(site=[i,j], state_floor=floor, effective_modulus=m, valuation=valuation,
                         normalized_coefficients=[a,b], arithmetic_sections=count,
                         proof_route=why))
    return dict(status='fixed_chart_private_pair_floor', exponent=exponent,
                exact_mod9_duals=proof, total_variables=2*exponent-1+sum(x['state_floor'] for x in rows),
                scaled_mod9_proofs=list(scaled.values()),
                replayable_farkas_bank=[dict(z=z, floors=floors, dual=d) for (z,floors),d in proof_bank.items()],
                sites=rows)


def _minors(words):
    def b(k):
        return np.array([words[k] & 1, words[k] >> 1])
    d = [b(3*i+j)-b(3*i+1)-b(3+j) for i, j in product((0, 2), repeat=2)]
    return [u[0]*v[1]-u[1]*v[0] for u, v in combinations(d, 2)]


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--exponent', type=int, choices=range(5, 12), default=11)
    p.add_argument('--floor-with', type=Path, help='exact pure-product mod-9 dual receipt')
    p.add_argument('--replay', action='store_true', help='read the saved floor without invoking an LP')
    a = p.parse_args()
    if a.replay:
        if a.floor_with is None:
            p.error('replay needs the unscaled product receipt too')
        saved = json.loads(a.output.read_bytes())
        r = exact_chart_floor(a.exponent, a.floor_with, saved=saved)
        if json.loads(json.dumps(r)) != saved:
            raise ValueError('saved floor did not match reconstruction')
        print('EXACT REPLAY', r['total_variables'], len(r['replayable_farkas_bank']), flush=True)
        sys.exit(0)
    if a.output.exists():
        p.error('fresh output required')
    report = exact_chart_floor(a.exponent, a.floor_with) if a.floor_with else scan(a.exponent)
    atomic_json(a.output, report)
    for row in report['sites']:
        print({k: v for k, v in row.items() if k not in ('candidate','proofs')}, flush=True)
