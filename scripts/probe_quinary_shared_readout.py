"""Exact small-radix census for the mixed digit readout of the 3125 leaf.

No optimization solver is used. The arbitrary-per-digit relaxation is
necessary even if every existing unary digit feature is made available.
"""

import argparse
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json


M = 25
ALL = (1 << M) - 1
DIGITS = (-2, -1, 0, 1, 2)
UNKNOWN = (-2, -1, 2)


def elements(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def rot(mask, k):
    k %= M
    return ((mask << k) | (mask >> (M-k))) & ALL


def subset_sums(weights):
    mask = 1
    for w in weights:
        mask |= rot(mask, w)
    return mask


def offset_candidates(mask):
    """Enumerate all f(0)=f(1)=0 surviving arbitrary column shifts."""
    two_rows = [mask & rot(mask, -slope) for slope in range(M)]
    if not all(two_rows):
        return
    slopes = sorted(range(M), key=lambda s: two_rows[s].bit_count())
    seed, *rest = slopes
    values = tuple(elements(mask))
    f4 = {s: [[rot(mask, f-u*s) for f in range(M)] for u in UNKNOWN] for s in rest}
    seen = set()
    for t in elements(two_rows[seed]):
        options = [((t+u*seed-v) % M for v in values) for u in UNKNOWN]
        for fa, fb, fc in product(*options):
            f = (fa, fb, fc)
            if f in seen:
                continue
            seen.add(f)
            allowed = []
            for s in rest:
                a, b, c = f4[s]
                valid = two_rows[s] & a[fa] & b[fb] & c[fc]
                if not valid:
                    break
                allowed.append((s, valid))
            else:
                rows = [0]*M
                rows[seed] = two_rows[seed]
                for u, shift in zip(UNKNOWN, f):
                    rows[seed] &= rot(mask, shift-u*seed)
                for s, allowed_t in allowed:
                    rows[s] = allowed_t
                yield dict(zip(UNKNOWN, f)) | {0: 0, 1: 0}, rows


def separable_offsets(rows):
    """Recover t(v,w)=A(v)+B(w), or prove none for this readout chart."""
    for delta in range(M):
        # f(1) was gauged away by translating the slope domain. Restore
        # every possible slope origin when checking separability.
        t = {(v, w): rows[(2*(v+5*w)-delta) % M] for v in DIGITS for w in DIGITS}
        columns = sorted(DIGITS, key=lambda w: t[0, w].bit_count())
        chosen = {}

        def visit(j, possible):
            if j == len(columns):
                return {v: next(elements(mask)) for v, mask in possible.items()}, dict(chosen)
            w = columns[j]
            for b in elements(t[0, w]):
                updated = {v: mask & rot(t[v, w], -b) for v, mask in possible.items()}
                if all(updated.values()):
                    chosen[w] = b
                    result = visit(j+1, updated)
                    if result is not None:
                        return result
            return None

        offsets = visit(0, {v: ALL if v else 1 for v in DIGITS})
        if offsets is not None:
            yield delta, offsets


def census(width, *, seconds, limit, diverse=False):
    stop = time.monotonic() + seconds
    row = dict(width=width, status="exhausted", weight_multisets=0,
               distinct_masks=0, full_difference_masks=0, arbitrary_shift_charts=0,
               separable_charts=0, solutions=[])
    seen = set()
    # Complements replace -w by +w and a constant shift. The latter is
    # absorbed by the arbitrary additive offsets; sorting only permutes bits.
    for weights in combinations_with_replacement(range(13), width):
        if time.monotonic() >= stop:
            row["status"] = "bounded_timeout"
            return row
        row["weight_multisets"] += 1
        mask = subset_sums(weights)
        if mask in seen:
            continue
        seen.add(mask)
        row["distinct_masks"] += 1
        if not all(mask & rot(mask, k) for k in range(M)):
            continue
        row["full_difference_masks"] += 1
        num_before = len(row["solutions"])
        for f, t in offset_candidates(mask):
            row["arbitrary_shift_charts"] += 1
            for delta, (a, b) in separable_offsets(t):
                coefficients = [tuple((f[u]+u*delta) % M for u in DIGITS),
                                tuple(-a[v] % M for v in DIGITS),
                                tuple(-b[w] % M for w in DIGITS)]
                residual = [((2*u*(v+5*w)-coefficients[0][i]
                              -coefficients[1][j]-coefficients[2][k]) % M)
                            for i, u in enumerate(DIGITS) for j, v in enumerate(DIGITS)
                            for k, w in enumerate(DIGITS)]
                if not all(mask >> x & 1 for x in residual):
                    raise AssertionError("shared-readout reconstruction failed")
                row["separable_charts"] += 1
                row["solutions"].append(dict(weights=weights, input_functions=coefficients,
                                              residual_values=sorted(set(residual))))
                if len(row["solutions"]) >= limit:
                    row["status"] = "solution_budget"
                    return row
                if diverse:
                    break
            if diverse and len(row["solutions"]) > num_before:
                break
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--bits", nargs="+", type=int, choices=(3, 4), default=(3, 4))
    p.add_argument("--seconds", type=int, choices=range(1, 61), default=30)
    p.add_argument("--limit", type=int, choices=range(1, 33), default=8)
    p.add_argument("--diverse", action="store_true",
                   help="skip later charts after the first witness for a distinct subset-sum mask")
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh output required")
    out = dict(scope="fixed signed-digit scaffold; exact affine readout only; no QUBO feasibility claimed",
               residue_modulus=M, digits=DIGITS, diverse=args.diverse, records=[])
    for width in args.bits:
        report = census(width, seconds=args.seconds, limit=args.limit, diverse=args.diverse)
        out["records"].append(report)
        atomic_json(args.output, out)
        print({k: v for k, v in report.items() if k != "solutions"}, flush=True)


if __name__ == "__main__":
    main()
