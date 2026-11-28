"""Exact four-syndrome fallback AFTER two-cell closure, with RAM guard."""
import math
import time
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def four_cell_join(values, target, *, seconds=30, maximum_bytes=384 * 2**20):
    values = tuple(values)
    if len(set(values)) != len(values) or not target or any(not v for v in values):
        raise ValueError('distinct nonzero exact cell syndromes required')
    lookup = set(values)
    if any(target ^ value in lookup for value in values):
        # One stored pair per syndrome suffices only in this fallback scope:
        # if the stored pair overlapped the current pair, their XOR would
        # already be a two-cell representation of target. Refuse that scope
        # instead of falsely claiming exhaustive four-cell closure there.
        raise ValueError('close the lower-order two-cell join before this four-cell fallback')
    if not 0 < seconds <= 90 or not 1 <= maximum_bytes <= 1536 * 2**20:
        raise ValueError('finite time and <=1536MiB explicitly estimated pair-table budget required')
    # Quotient truth columns can be thousands of bits. Re-express them in an
    # independent syndrome basis BEFORE allocating a pair table.
    raw = BinarySpan(values)
    compressed = BinarySpan(tuple(v for v, _ in raw.basis.values()))
    remainder, wanted = compressed.reduce(target)
    if remainder:
        return dict(status='target_outside_all_cell_syndromes', indices=None, pairs_tested=0)
    keys = [compressed.reduce(v)[1] for v in values]
    count = len(keys); pair_count = count * (count - 1) // 2
    estimate = pair_count * (192 + math.ceil(len(compressed.columns) / 8))
    if estimate > maximum_bytes:
        raise ValueError('compressed four-cell pair-table preallocation estimate exceeds budget')
    report = dict(status='four_cell_join_exhausted', indices=None,
        compressed_syndrome_bits=len(compressed.columns), estimated_maximum_pair_bytes=estimate,
        pair_table_budget_bytes=maximum_bytes, pairs_tested=0, pair_entries=0)
    stop = time.monotonic() + seconds; pairs = {}
    for i, first in enumerate(keys):
        for j in range(i + 1, count):
            if j % 128 == 0 and time.monotonic() >= stop:
                report.update(status='four_cell_join_deadline_NOT_infeasibility', pair_entries=len(pairs))
                return report
            value = first ^ keys[j]; other = pairs.get(wanted ^ value)
            report['pairs_tested'] += 1
            if other is not None:
                a, b = divmod(other, count)
                if len({i, j, a, b}) == 4:
                    if values[i] ^ values[j] ^ values[a] ^ values[b] != target:
                        raise AssertionError('compressed cell join corrupted the exact syndrome')
                    report.update(status='four_cell_join_found', indices=[i, j, a, b], pair_entries=len(pairs))
                    return report
            pairs.setdefault(value, i * count + j)
    report['pair_entries'] = len(pairs)
    return report
