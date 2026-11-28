"""Finite, solver-free sign-sector trace compiler for dyadic inverse leaves.

For u=1+4v, u+u**-1=2+16*v**2/(1+4v). Compile its exact small
modular Mobius support as a product-state DAG. A common XOR sign lift
preserves quadratic degree: (s xor a)(s xor b)=ab+s-sa-sb.
Two explicit high-phase products and three free high-unit bits complete
the units. No omitted COPY costs, hidden auxiliary, or linear-size claim.
"""
from __future__ import annotations
import argparse
from itertools import combinations, product
from pathlib import Path
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.shared_inverse_leaf import restrict_coefficients, verify_shared_leaf, metrics


def vector(linear, pairs, constant=0):
    return tuple(map(int, linear)) + tuple(int(pairs.get(pair, 0)) for pair in combinations(range(len(linear)), 2)) + (int(constant),)


def terms(q, n):
    return list(map(int, q[:n])), {pair: int(c) for pair, c in zip(combinations(range(n), 2), q[n:-1]) if c}, int(q[-1])


def class_problem(exponent, *, folded_high=False):
    if not 7 <= exponent <= 11:
        raise ValueError('finite initial compiler/audit guard: exponents7..11')
    m = 1 << exponent; D = m//16; k = exponent-6+int(folded_high)
    f = [((1+4*v+pow(1+4*v, -1, m)-2) % m)//16 for v in range(1 << k)]
    coeff = list(f)
    for j in range(k):
        for word in range(1 << k):
            if word >> j & 1:
                coeff[word] = (coeff[word]-coeff[word ^ (1 << j)]) % D
    masks = [1 << i for i in range(k)]; index = {mask: i for i, mask in enumerate(masks)}; gates = []
    support = sorted((mask for mask, c in enumerate(coeff) if c and mask.bit_count() >= 2), key=lambda mask: (mask.bit_count(), mask))
    for mask in support:
        parent = next(((mask ^ (1 << j), 1 << j) for j in range(k) if mask >> j & 1 and mask ^ (1 << j) in index), None)
        if parent is None:
            raise ValueError('nonzero-support parent absent; do not add a hidden zero-weight state')
        out = len(masks); index[mask] = out; masks.append(mask); gates.append((index[parent[0]], index[parent[1]], out))
    n = len(masks); linear = [0]*n; pairs = {}
    for a, b, out in gates:
        linear[out] += 3
        for i, j, c in ((a, b, 1), (a, out, -2), (b, out, -2)):
            pair = tuple(sorted((i, j))); pairs[pair] = pairs.get(pair, 0)+c
    rows = [[int(v & mask == mask) for mask in masks] for v in range(1 << k)]
    decoded = np.asarray(rows, dtype=np.int64) @ np.asarray([coeff[mask] for mask in masks], dtype=np.int64) % D
    if not np.array_equal(decoded, np.asarray(f)):
        raise AssertionError('exact Mobius decoder replay failed')
    return dict(exponent=exponent, modulus=m, k=k, folded_high_unit=folded_high, masks=tuple(masks), gates=tuple(gates),
                coefficients=vector(linear, pairs), zero_rows=rows,
                right_weights=tuple(4*mask if mask.bit_count() == 1 else 0 for mask in masks),
                trace_weights=tuple(16*coeff[mask] % m for mask in masks), trace_offset=2,
                correction_values=f, mobius_coefficients=coeff)


def homogenize(q, n):
    """Exact Q(s xor x_0,...,s xor x_n), still quadratic."""
    linear, pairs, constant = terms(q, n); out = linear + [sum(linear)+sum(pairs.values())]
    updated = dict(pairs)
    for i in range(n):
        value = -2*linear[i]-sum(c for (a, b), c in pairs.items() if i in (a, b))
        if value:
            updated[i, n] = value
    return vector(out, updated, constant)


def compile_leaf(problem, gauge=0, orientations=(0, 0), class_q=None):
    m = problem['modulus']; H = m//8; D = m//16; g = len(problem['masks'])
    if not 0 <= gauge < 1 << g or len(orientations) != 2 or any(o not in (0, 1) for o in orientations):
        raise ValueError('finite coordinate gauge/high-product orientations required')
    q = problem['coefficients'] if class_q is None else class_q
    gauged = restrict_coefficients(q, tuple((i, gauge >> i & 1, 1-2*(gauge >> i & 1)) for i in range(g)), g)
    lin0, pair0, const = terms(homogenize(gauged, g), g+1)
    if problem.get('folded_high_unit'):
        n = g+4; s = g
        a = problem['right_weights']; b = problem['trace_weights']; signs = [1-2*(gauge >> i & 1) for i in range(g)]
        ro = (problem.get('right_offset', 1)+sum(a[i] for i in range(g) if gauge >> i & 1)) % m
        to = (problem['trace_offset']+sum(b[i] for i in range(g) if gauge >> i & 1)) % m
        right = [a[i]*signs[i] % m for i in range(g)]+[0]*4
        trace = [b[i]*signs[i] % m for i in range(g)]+[0]*4
        right[s] = -(2*ro+sum(right[:g])) % m
        trace[s] = -(2*to+sum(trace[:g])) % m
        for j in range(3):
            right[g+1+j] = H*(1 << j)
        left = tuple((c-r) % m for c, r in zip(trace, right))
        leaf = dict(modulus=m, target=1, variables=n, coefficients=vector(lin0+[0]*3, pair0, const),
                    left_offset=(to-ro) % m, right_offset=ro, left_weights=left, right_weights=tuple(right),
                    auxiliary_bits=sum(not x and not y for x, y in zip(left, right)),
                    construction='finite_trace_Mobius_folded_high_common_XOR_lift', class_coordinate_gauge=gauge,
                    class_product_masks=problem['masks'], high_phase_folded_before_homogenization=True,
                    interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                    uniform_linear_recurrence_proved=False, global_minimality_proved=False)
        if leaf['auxiliary_bits']:
            raise AssertionError('folded compiler contains a hidden zero-decoder state')
        return leaf
    n = g+7; s = g; t = g+1; outs = (g+2, g+3); free = (g+4, g+5, g+6)
    linear = lin0+[0]*(n-len(lin0)); pairs = dict(pair0)
    a = problem['right_weights']; b = problem['trace_weights']; signs = [1-2*(gauge >> i & 1) for i in range(g)]
    ro = (problem.get('right_offset', 1)+sum(a[i] for i in range(g) if gauge >> i & 1)) % m
    to = (problem['trace_offset']+sum(b[i] for i in range(g) if gauge >> i & 1)) % m
    right = [a[i]*signs[i] % m for i in range(g)]+[0]*7
    trace = [b[i]*signs[i] % m for i in range(g)]+[0]*7
    right[s] = -(2*ro+sum(right[:g])) % m; right[t] = D
    trace[s] = -(2*to+sum(trace[:g])) % m
    # At r=7, D**2=M/2 contributes an additional half-unit phase.
    # For r>=8 that second-order term vanishes modulo M.
    trace[t] = (m//2)*((gauge & 1)+int(m == 128)) % m
    for (a0, b0), out, orientation in zip(((s, t), (0, t)), outs, orientations):
        u, v = (a0, b0) if not orientation else (b0, a0)
        # out=(1-u)*v; a0*b0=v-out, including the modular half coefficient.
        linear[v] += 1; linear[out] += 1
        for i, j, c in ((u, v, -1), (u, out, 2), (v, out, -2)):
            pair = tuple(sorted((i, j))); pairs[pair] = pairs.get(pair, 0)+c
        trace[v] = (trace[v]+m//2) % m; trace[out] = m//2
    for j, axis in enumerate(free):
        right[axis] = H*(1 << j)
    left = tuple((c-r) % m for c, r in zip(trace, right))
    leaf = dict(modulus=m, target=1, variables=n, coefficients=vector(linear, pairs, const),
                left_offset=(to-ro) % m, right_offset=ro,
                left_weights=left, right_weights=tuple(right), auxiliary_bits=sum(not x and not y for x, y in zip(left, right)),
                construction='finite_trace_Mobius_common_XOR_sector_lift', class_coordinate_gauge=gauge,
                high_product_orientations=tuple(orientations),
                class_product_masks=(problem['masks'] if 'state_truth_words' not in problem else ()),
                class_state_truth_words=problem.get('state_truth_words', ()),
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    if leaf['auxiliary_bits']:
        raise AssertionError('sector compiler contains an uncounted zero-decoder state')
    return leaf


def verify_sector_witnesses(problem, leaf):
    """Replay every symbolic unit, independently of any coefficient solver."""
    g = len(problem['masks']); n = leaf['variables']; gauge = leaf['class_coordinate_gauge']
    folded = problem.get('folded_high_unit', False); orientations = leaf.get('high_product_orientations', ())
    covered = set(); words = []
    for raw, s, t in product(problem['zero_rows'], (0, 1), (0,) if folded else (0, 1)):
        chi = [int(v) ^ (gauge >> i & 1) ^ s for i, v in enumerate(raw)]
        out = []
        for (a, b), orientation in zip(((s, t), (chi[0], t)), orientations):
            u, v = (a, b) if not orientation else (b, a); out.append((1-u)*v)
        for high in product((0, 1), repeat=3):
            bits = chi+[s]+list(high) if folded else chi+[s, t]+out+list(high)
            x = (leaf['left_offset']+sum(a*b for a, b in zip(leaf['left_weights'], bits))) % leaf['modulus']
            y = (leaf['right_offset']+sum(a*b for a, b in zip(leaf['right_weights'], bits))) % leaf['modulus']
            if x*y % leaf['modulus'] != 1:
                raise AssertionError('sector/high-phase transport decoded an invalid unit')
            word = sum(int(b) << i for i, b in enumerate(bits)); words.append(word); covered.add(y)
    if covered != set(range(1, leaf['modulus'], 2)) or len(set(words)) != leaf['modulus']//2:
        raise AssertionError('missing or repeated symbolic unit transport')
    _, F = features(np.asarray(words, dtype=np.uint64), n)
    if np.any(F.astype(np.int64) @ np.asarray(leaf['coefficients'], dtype=np.int64)):
        raise AssertionError('symbolic witness has nonzero quadratic energy')
    return dict(unit_pairs=len(covered), source_zero_count=len(words), exact_witnesses=True)


def search(exponent, output, seconds=40, *, folded_high=False):
    if not 1 <= seconds <= 90:
        raise ValueError('short bounded exact gauge census required')
    started = time.monotonic(); problem = class_problem(exponent, folded_high=folded_high); g = len(problem['masks'])
    best = None; score = None; tested = 0; profiles = set()
    for gauge in range(1 << g):
        if time.monotonic()-started > seconds:
            break
        for orientations in ((0, 0),) if folded_high else product((0, 1), repeat=2):
            leaf = compile_leaf(problem, gauge, orientations); trial = copied_quality(leaf)
            tested += 1; profiles.add(trial[:2])
            if score is None or trial < score:
                best = leaf; score = trial
    best['symbolic_unit_audit'] = verify_sector_witnesses(problem, best)
    best['verification'] = verify_shared_leaf(best, deadline=time.monotonic()+50)
    best['metrics'] = metrics(best); best['COPY_quality'] = score
    report = dict(format='cryptoqubo.sector-trace-Mobius-compiler.v1', modulus=1 << exponent,
                  class_input_bits=problem['k'], class_product_states=g-problem['k'],
                  class_masks=problem['masks'], tested_gauges_and_orientations=tested,
                  gauge_census_complete=tested == (1 if folded_high else 4)*(1 << g), quality_profiles=sorted(profiles),
                  high_phase_folded_before_homogenization=folded_high,
                  best_certificate=best, verified=True, seconds=time.monotonic()-started,
                  public_catalog_mutated=False, uniform_linear_recurrence_proved=False,
                  scope='Finite exact trace support and product-state DAG; common-XOR lift remains quadratic. Gauge optimum only within this fixed weighted tile construction, not all separators or radix charts.')
    atomic_json(output, report)
    print(dict(modulus=1 << exponent, shared_physical=best['variables'], COPY_quality=score, census_complete=report['gauge_census_complete'], seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exponent', type=int, required=True); parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--fold-high', action='store_true')
    parser.add_argument('--output', type=Path, required=True); args = parser.parse_args()
    search(args.exponent, args.output, args.seconds, folded_high=args.fold_high)
