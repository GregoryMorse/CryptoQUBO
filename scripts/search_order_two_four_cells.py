"""Exact four-cell syndrome matching with bounded, compact pair storage.

A seeded linear 128-bit fingerprint is ONLY a necessary filter. Every hash
match, including every member of a colliding pair group, is replayed against
the complete arbitrary-precision truth vector. Thus a finished negative is
exact even if the fingerprints collide. A table identity is not a QUBO.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import random
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.synthesize_order_two_cell_syndrome import span_basis, reduce_word
from scripts.polish_streaming_fixed_leaf import atomic_json


def linear_fingerprints(values, target, bits=128, seed=1361):
    if not 0 <= bits <= 128 or any(v < 0 for v in [*values, target]):
        raise ValueError('nonnegative vectors and at most 128 hash bits required')
    width = max((v.bit_length() for v in [*values, target]), default=0)
    rng = random.Random(seed)
    masks = [rng.getrandbits(width) for _ in range(bits)]

    def image(value):
        return sum(((value & mask).bit_count() & 1) << i
                   for i, mask in enumerate(masks))

    return [image(v) for v in values], image(target)


def four_xor_mitm(values, target, *, fingerprint_bits=128, deadline=None,
                  block_size=65536):
    """Return four DISTINCT indices or an explicitly scoped exhausted result."""
    count = len(values)
    if (not 4 <= count <= 6000 or block_size < 1
            or len(set(values)) != count):
        raise ValueError('4..6000 distinct bounded cell syndromes required')
    began = time.monotonic()
    pairs = count*(count-1)//2
    report = dict(pair_count=pairs, fingerprint_bits=fingerprint_bits,
                  query_pairs_processed=0, fingerprint_pair_matches_replayed=0,
                  false_fingerprint_matches=0, four_distinct_cells_only=True,
                  exhausted=False, winner=None)

    def expired():
        return deadline is not None and time.monotonic() >= deadline

    def finish(phase):
        report.update(phase=phase, seconds=time.monotonic()-began)
        return report

    fingerprints, target_hash = linear_fingerprints(
        values, target, fingerprint_bits)
    low = np.empty(pairs, dtype=np.uint64)
    high = np.empty(pairs, dtype=np.uint64)
    codes = np.empty(pairs, dtype=np.uint32)
    lows = np.asarray([v & ((1 << 64)-1) for v in fingerprints], dtype=np.uint64)
    highs = np.asarray([v >> 64 for v in fingerprints], dtype=np.uint64)
    cursor = 0
    for i in range(count-1):
        if i % 128 == 0 and expired():
            return finish('pair_generation_timeout')
        length = count-i-1
        low[cursor:cursor+length] = lows[i] ^ lows[i+1:]
        high[cursor:cursor+length] = highs[i] ^ highs[i+1:]
        codes[cursor:cursor+length] = i*count + np.arange(i+1, count, dtype=np.uint32)
        cursor += length
    if expired():
        return finish('before_sort_timeout')
    order = np.lexsort((low, high))
    keys = np.empty(pairs, dtype=[('hi', '<u8'), ('lo', '<u8')])
    keys['hi'] = high[order]
    keys['lo'] = low[order]
    sorted_codes = codes[order]
    del low, high, codes, order
    report['compact_pair_storage_bytes'] = keys.nbytes + sorted_codes.nbytes
    report['preparation_seconds'] = time.monotonic()-began
    target_hi = np.uint64(target_hash >> 64)
    target_lo = np.uint64(target_hash & ((1 << 64)-1))
    for start in range(0, pairs, block_size):
        if expired():
            return finish('pair_query_timeout')
        stop = min(pairs, start+block_size)
        query = np.empty(stop-start, dtype=keys.dtype)
        query['hi'] = keys['hi'][start:stop] ^ target_hi
        query['lo'] = keys['lo'][start:stop] ^ target_lo
        left = np.searchsorted(keys, query, side='left')
        right = np.searchsorted(keys, query, side='right')
        for local in np.flatnonzero(left < right):
            if expired():
                return finish('collision_replay_timeout')
            i, j = divmod(int(sorted_codes[start+int(local)]), count)
            for hit in range(int(left[local]), int(right[local])):
                # Test every collision, not just the first pair in a hash group.
                if hit % 4096 == 0 and expired():
                    return finish('collision_replay_timeout')
                k, ell = divmod(int(sorted_codes[hit]), count)
                if len({i, j, k, ell}) != 4:
                    continue
                report['fingerprint_pair_matches_replayed'] += 1
                if values[i] ^ values[j] ^ values[k] ^ values[ell] == target:
                    report['winner'] = sorted((i, j, k, ell))
                    report['query_pairs_processed'] = start+int(local)+1
                    return finish('exact_four_cell_hit')
                report['false_fingerprint_matches'] += 1
        report['query_pairs_processed'] = stop
    report['exhausted'] = True
    return finish('exact_four_cell_dictionary_exhausted')


def run(source, output, axes, seconds=90):
    if output.exists() or not 10 <= seconds <= 150:
        raise ValueError('fresh bounded four-cell synthesis required')
    began = time.monotonic()
    raw = source.read_bytes()
    data = json.loads(raw)
    n = data['core_bits']
    axes = tuple(sorted(axes))
    words = data['required_core_zero_words']
    kept = tuple(i for i in range(n) if i not in axes)
    count, rows = len(kept), len(words)
    if (not 2 <= len(axes) <= 12 or len(set(axes)) != len(axes)
            or any(not 0 <= i < n for i in axes) or count > 40 or rows > 4096):
        raise ValueError('small complete native table required')
    old = data['decoder']
    modulus = old['modulus']
    column = tuple(old[name][axes[0]] % modulus
                   for name in ('left_weights', 'right_weights'))
    if (column == (0, 0) or any(2*v % modulus for v in column)
            or any(tuple(old[name][i] % modulus
                         for name in ('left_weights', 'right_weights')) != column
                   for i in axes)):
        raise ValueError('equal joint order-two decoder block required')
    bits = np.asarray([[(w >> i) & 1 for i in kept] for w in words], dtype=np.uint8)
    pack = lambda values: int.from_bytes(
        np.packbits(values, bitorder='little').tobytes(), 'little')
    columns = [pack(bits[:, i]) for i in range(count)]
    target = pack(np.asarray([sum((w >> i) & 1 for i in axes) & 1
                              for w in words], dtype=np.uint8))
    basis = span_basis(columns+[(1 << rows)-1])
    syndrome, _ = reduce_word(target, basis)
    cells = {}

    def add(kind, indices, truth):
        residual, _ = reduce_word(truth, basis)
        if residual and residual not in cells:
            cells[residual] = dict(kind=kind, inputs=indices, truth=truth)

    for i, j in combinations(range(count), 2):
        add('and2', (i, j), columns[i] & columns[j])
    for i, j, k in combinations(range(count), 3):
        add('majority3', (i, j, k), (columns[i] & columns[j])
            ^ (columns[i] & columns[k]) ^ (columns[j] & columns[k]))
    keys = list(cells)
    search = four_xor_mitm(keys, syndrome, deadline=began+seconds)
    report = dict(format='cryptoqubo.order-two-four-cell-syndrome-search.v1',
                  status=search['phase'], source_sha256=hashlib.sha256(raw).hexdigest(),
                  source_core_bits=n, retained_prefix_axes=kept,
                  replaced_order_two_axes=axes, joint_order_two_column=column,
                  complete_required_rows=rows, affine_truth_rank=len(basis),
                  distinct_nonaffine_cell_syndromes=len(cells), search=search,
                  whole_arithmetic_QUBO_or_uniform_compiler_NOT_claimed=True,
                  public_catalog_mutated=False)
    if search['winner'] is not None:
        residual = target
        chosen = []
        for i in search['winner']:
            cell = cells[keys[i]]
            residual ^= cell['truth']
            chosen.append({k: v for k, v in cell.items() if k != 'truth'})
        remaining, phase = reduce_word(residual, basis)
        if remaining:
            raise ValueError('complete packed truth identity failed')
        for row, word in enumerate(words):
            predicted = (phase >> count) & 1
            predicted ^= sum(int(bits[row, i]) for i in range(count) if phase >> i & 1) & 1
            for cell in chosen:
                values = [int(bits[row, i]) for i in cell['inputs']]
                predicted ^= int(all(values)) if cell['kind'] == 'and2' else int(sum(values) >= 2)
            if predicted != (sum((word >> i) & 1 for i in axes) & 1):
                raise ValueError('independent literal row replay failed')
        report.update(status='complete_required_four_cell_identity_verified_NOT_QUBO',
                      cells=chosen, output_coordinates=len(chosen),
                      affine_phase_prefix_bits=[i for i in range(count) if phase >> i & 1],
                      affine_phase_constant=(phase >> count) & 1,
                      potential_native_coordinates=count+len(chosen),
                      required_rows_independently_replayed=rows)
    report['seconds'] = time.monotonic()-began
    atomic_json(output, report)
    print(report['status'], len(cells), report.get('output_coordinates'),
          report['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--axes', type=int, nargs='+', required=True)
    parser.add_argument('--seconds', type=float, default=90)
    args = parser.parse_args()
    run(args.source, args.output, tuple(args.axes), args.seconds)
