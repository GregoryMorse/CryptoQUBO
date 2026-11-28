"""Replay the cheaper mod-16 orbit and test the paid-state completion span."""

import argparse
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.four_bit_tangent_module import Mod16Basis, planes16
from compiler.three_bit_tangent_module import tangent_word
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.materialize_three_bit_tangent_leaf import materialize
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_four_bit_dyadic_orbit import orbit_fix, verify_selected_orbit, xor_chi
from scripts.probe_three_bit_weighted_rewrite import free_basis


def paid_columns(bits, cells):
    base = [np.ones(len(bits), dtype=np.int64), *bits.T]
    for cell in cells:
        phase = [(cell['mask'] >> i) & 1 for i in range(len(cell['axes']))]
        raw = (bits[:, cell['axes']] ^ phase).sum(axis=1) - cell['offset']
        if np.any((raw < 0) | (raw > 3)):
            raise ValueError('incumbent count escapes its promise')
        base.append(raw // 2)
    return np.column_stack(base)


def find_xor_triple(bank, target, seconds):
    """Bounded exact join: a linear sketch indexes all collisions, not a proof."""
    if len(bank) > 22000 or not 0 < seconds <= 18:
        raise ValueError('bounded single-process triple join required')
    if len(bank) < 3:
        return None, True
    rng = Random(2791)
    size = max(target.bit_length(), *(v.bit_length() for v in bank))
    masks = [rng.getrandbits(size) for _ in range(64)]

    def sketch(v):
        return sum(((v & mask).bit_count() & 1) << i for i, mask in enumerate(masks))

    items = list(bank)
    hashes = np.asarray([sketch(v) for v in items], dtype=np.uint64)
    need = np.uint64(sketch(target))
    bitmask = np.uint64(2**20-1)
    order = np.argsort(hashes & bitmask)
    items = [items[i] for i in order]
    hashes = hashes[order]
    keys, starts, counts = np.unique(hashes & bitmask, return_index=True, return_counts=True)
    table = np.full(2**20, -1, dtype=np.int32)
    lengths = np.zeros(2**20, dtype=np.int32)
    table[keys], lengths[keys] = starts, counts
    if max(counts, default=0) > 16:
        return None, False
    stop = time.monotonic()+seconds
    for i, first in enumerate(hashes):
        if time.monotonic() >= stop:
            return None, False
        query = hashes[i+1:] ^ first ^ need
        keys = query & bitmask
        idx, remaining = table[keys], lengths[keys]
        active = np.flatnonzero(remaining)
        while len(active):
            for v in active[query[active] == hashes[idx[active]]]:
                j, k = int(v)+i+1, int(idx[v])
                if j < k and items[i] ^ items[j] ^ items[k] == target:
                    return [bank[items[l]] for l in (i,j,k)], False
            idx[active] += 1
            remaining[active] -= 1
            active = active[remaining[active] > 0]
    return None, True


def find_xor_quartet(bank, target, seconds, *, bucket_bits=8):
    """Exact pair join, streaming complementary XOR buckets at bounded RAM."""
    if not 1 <= bucket_bits <= 9 or len(bank) > 22000 or not 0 < seconds <= 45:
        raise ValueError('bounded single-process quartet join required')
    items = tuple(bank)
    total = len(items)*(len(items)-1)//2
    if len(items) < 4:
        return None, dict(complete=True, pair_sums_processed=0, total_pair_sums=total)
    rng = Random(42791)
    size = max(target.bit_length(), *(v.bit_length() for v in items))
    masks = [rng.getrandbits(size) for _ in range(64)]

    def sketch(v):
        return sum(((v & mask).bit_count() & 1) << i for i, mask in enumerate(masks))

    stop = time.monotonic()+seconds
    h = np.asarray([sketch(v) for v in items], dtype=np.uint64)
    ht = np.uint64(sketch(target))
    k = 1 << bucket_bits
    groups = [np.flatnonzero((h & np.uint64(k-1)) == p).astype(np.uint32) for p in range(k)]
    sizes = [len(g) for g in groups]
    census = [sum(sizes[g]*sizes[g^p] for g in range(k))//2 if p
              else sum(n*(n-1)//2 for n in sizes) for p in range(k)]
    if sum(census) != total:
        raise AssertionError('pair buckets do not partition the full bank')
    report = dict(complete=False, pair_sums_processed=0, total_pair_sums=total,
                  largest_bucket=max(census), bucket_bits=bucket_bits, exact_collision_checks=0)
    if max(census) > 900000:
        return None, report | dict(stop='bucket_memory_guard')

    def pairs(p):
        keys = np.empty(census[p], dtype=np.uint64)
        ids = np.empty(census[p], dtype=np.uint32)
        i = 0
        for g, a in enumerate(groups):
            j = g ^ p
            if g > j or not len(a) or not len(groups[j]):
                continue
            if g == j:
                axes = np.triu_indices(len(a), 1)
                u, v = a[axes[0]], a[axes[1]]
            else:
                u, v = np.repeat(a, len(groups[j])), np.tile(groups[j], len(a))
            end = i+len(u)
            keys[i:end] = h[u] ^ h[v]
            ids[i:end] = (u << 16) | v
            i = end
        if i != census[p]:
            raise AssertionError('pair bucket cardinality changed')
        return keys, ids

    flip = int(ht) & (k-1)
    for p in range(k):
        q = p ^ flip
        if p > q:
            continue
        if time.monotonic() >= stop:
            return None, report | dict(stop='time_limit')
        first, a = pairs(p)
        second, b = (first, a) if p == q else pairs(q)
        order = np.argsort(first)
        sorted_first = first[order]
        need = second ^ ht
        at = np.searchsorted(sorted_first, need)
        candidates = np.flatnonzero(at < len(first))
        for j in candidates[sorted_first[at[candidates]] == need[candidates]]:
            c0, c1 = divmod(int(b[j]), 1 << 16)
            for t in range(at[j], len(first)):
                if sorted_first[t] != need[j]:
                    break
                d0, d1 = divmod(int(a[order[t]]), 1 << 16)
                support = (c0,c1,d0,d1)
                if len(set(support)) != 4:
                    continue
                report['exact_collision_checks'] += 1
                if items[c0] ^ items[c1] ^ items[d0] ^ items[d1] == target:
                    return [bank[items[l]] for l in support], report | dict(stop='exact_match')
        report['pair_sums_processed'] += len(first) + (len(second) if p != q else 0)
    if report['pair_sums_processed'] != total:
        raise AssertionError('not all pair sums were processed')
    return None, report | dict(stop='complete', complete=True)


def screen_top_plane(packed, directions, target, *, three_seconds=0, four_seconds=0):
    pairs = {axes: directions(packed[axes[0]] & packed[axes[1]])
             for axes in combinations(range(len(packed)), 2)}
    span = BinarySpan(tuple(v for cols in pairs.values() for v in cols))
    remainder, _ = span.reduce(target)
    if remainder:
        # ANDs span all quadratic parities after free constants and
        # singleton inputs; there is no need to enumerate 3-way supports.
        functional = 1 << (remainder.bit_length()-1)
        for i in sorted(span.basis):
            if (span.basis[i][0] & functional).bit_count() & 1:
                functional ^= 1 << i
        if not (functional & target).bit_count() & 1 or any(
            (functional & v).bit_count() & 1 for cols in pairs.values() for v in cols
        ):
            raise AssertionError('failed exact projected obstruction replay')
        return dict(module_rank=len(span.basis), module_member=False,
                    dual_row_indices=[i for i in range(functional.bit_length()) if functional >> i & 1],
                    distinct_nonzero_signatures=None, bounded_match=None)

    bank = {}

    def add(axes, u, v):
        for a, b, col in ((1, 0, u), (0, 1, v), (1, 1, u ^ v)):
            if col:
                bank.setdefault(col, (*axes, a, b))

    for axes, (u, v) in pairs.items():
        add(axes, u, v)
    for i, j, k in combinations(range(len(packed)), 3):
        u, v = (a ^ b ^ c for a, b, c in zip(pairs[i, j], pairs[i, k], pairs[j, k]))
        add((i, j, k), u, v)
    match = [] if not target else [bank[target]] if target in bank else next(
        ([a, bank[target ^ col]] for col, a in bank.items() if target ^ col in bank), None)
    exhaustive = 2
    if match is None and three_seconds:
        match, complete = find_xor_triple(bank, target, three_seconds)
        exhaustive = 3 if complete else 2
    report = {}
    if match is None and four_seconds and exhaustive == 3:
        match, report['quartet_join'] = find_xor_quartet(bank, target, four_seconds)
        if report['quartet_join']['complete']:
            exhaustive = 4
    return dict(report, module_rank=len(span.basis), module_member=True, dual_row_indices=None,
                distinct_nonzero_signatures=len(bank), bounded_match=match, exhaustive_cardinality=exhaustive)


def audit(source, catalog, *, three_seconds=0, four_seconds=0):
    raw = json.loads(source.read_bytes())['best']
    m = raw['parent_modulus']
    nmod = 16*m
    if m != 8192:
        raise ValueError('reviewed paid seed is the three-bit lift of modulus 8192')
    parent = next(p for p in json.loads(catalog.read_bytes())['entries']
                  if p['modulus'] == m and inverse_leaf_fingerprint(p) == raw['parent_fingerprint'])
    chart = dict(certified_chart(parent), modulus=m)
    bits, left, right = (chart[k] for k in ('B', 'L', 'R'))
    chi = orbit_fix(left)
    derivative = xor_chi(bits, chi)
    if not derivative:
        raise ValueError('parent lacks the required two-literal derivative readout')
    replay = verify_selected_orbit(m, left, right, bits, derivative)
    _, _, kernels = free_basis(chart)
    spec = materialize(parent, raw['coefficients'], kernels)['affine_port_lift']['spec']
    if spec.get('bundles'):
        raise ValueError('plain paid count seed required')
    cells = spec['cells']
    affine = paid_columns(bits, ())
    paid = paid_columns(bits, cells)
    x, y = left.copy(), right.copy()
    for a in spec['translations']:
        if a['D']**2 < 8*m:
            raise ValueError('seed translations are not in the four-bit tangent domain')
        x += a['D']*(affine@a['left'])
        y += a['D']*(affine@a['right'])
    x %= nmod
    y = (y + m*(paid@[*spec['phase'], *[c['weight'] for c in cells]])) % nmod
    if np.any((x*y-1) % (8*m)):
        raise ValueError('seed lost its exact three-bit lift')
    target = planes16((-left*((x*y-1)//m)) % 16)
    free = Mod16Basis()
    for column in paid.T:
        free.insert(planes16(column))
        free.insert((0, 0, 0, pack(column & chi)))
    for exp in range(4, m.bit_length()-1):
        d = 1 << exp
        if d*d >= 8*m and m//d <= 128:
            for col in tangent_word(chart, d, bits=4)[0]:
                free.insert(col)
    project = free.quotient()
    residual = project(target)
    if any(residual[:3]):
        raise AssertionError('expected a pure top-plane correction')
    # Parity of floor(S/2) is quadratic for every integer affine S.
    # Thus ANDs and their shear images span the top-plane contributions
    # of any parallel affine-count digits, once their lower weight is fixed.
    chi_word = pack(chi)

    def directions(value):
        return tuple(project((0, 0, 0, v))[3] for v in (value, value & chi_word))

    base_packed = tuple(map(pack, bits.T))
    paid_packed = tuple(map(pack, paid[:, 1:].T))
    parallel = screen_top_plane(base_packed, directions, residual[3])
    reused = screen_top_plane(paid_packed, directions, residual[3], three_seconds=three_seconds,
                              four_seconds=four_seconds)
    return dict(parent_modulus=m, parent_fingerprint=inverse_leaf_fingerprint(parent),
                child_modulus=nmod, parent_variables=parent['variables'], orbit=replay,
                derivative=derivative, paid_count_digits=len(cells), paid_module_ranks=free.ranks(),
                free_completion=not bool(residual[3]), parallel_counts=parallel,
                counts_reusing_paid_outputs=reused,
                scope='Fixed paid seed; exact four-bit affine/tangent retuning, with new count digits only at net top-plane weight or in a signed bilateral shear. No general QUBO infeasibility claim.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('paid_seed', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--catalog', type=Path, default=SHARED_CATALOG)
    p.add_argument('--three-seconds', type=int, default=0, choices=range(19))
    p.add_argument('--four-seconds', type=int, default=0, choices=range(46))
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh audit output required')
    result = audit(a.paid_seed, a.catalog, three_seconds=a.three_seconds, four_seconds=a.four_seconds)
    atomic_json(a.output, result)
    print({k: ({a: b for a, b in v.items() if a != 'dual_row_indices'} if isinstance(v, dict) else v)
           for k, v in result.items()}, flush=True)


if __name__ == '__main__':
    main()
