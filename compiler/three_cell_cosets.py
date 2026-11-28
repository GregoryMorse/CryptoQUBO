"""Exact two-arbitrary-plus-one-designated cell exchanges over GF2.

Project into the span of old states AND the designated third-cell bank.
Only equal quotient buckets can contain a pair which,with a third cell,
replaces old states. A tiny target-coordinate dictionary avoids a third
loop inside each bucket. This exhausts that finite family on completion,
not all three-cell replacements or coefficient ties.
"""
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def best_three(old, thirds, cells, *, maximum_cells=600000, maximum_comparisons=3000000):
    old, thirds = tuple(old), tuple(thirds)
    if (not 4 <= len(old) <= 8 or not 1 <= len(thirds) <= 64
            or any(type(v) is not int or v <= 0 or v.bit_length() > 8192 for v in old)
            or any(type(v) is not int or v <= 0 or v.bit_length() > 8192 for v, _ in thirds)
            or not 1 <= maximum_cells <= 600000 or not 1 <= maximum_comparisons <= 10000000):
        raise ValueError('bounded independent old states,third-cell bank and work budget required')
    if len(BinarySpan(old).basis) != len(old):
        raise ValueError('old states must be independent')
    augmented = BinarySpan((*old, *(v for v, _ in thirds)))
    targets = {}
    for mask in range(1, 1 << len(old)):
        if mask.bit_count() < 4:
            continue
        value = 0
        for j, v in enumerate(old):
            if mask >> j & 1:
                value ^= v
        for index, (third, _) in enumerate(thirds):
            remainder, coordinate = augmented.reduce(value ^ third)
            if remainder:
                raise ValueError('an augmented target escaped its declared span')
            previous = targets.get(coordinate)
            if previous is None or (-mask.bit_count(), mask, index) < (-previous[0].bit_count(), *previous):
                targets[coordinate] = mask, index
    buckets = {}
    report = dict(cells_processed=0, distinct_cell_classes=0, augmented_rank=len(augmented.basis),
        designated_third_classes=len(thirds), target_coordinates=len(targets), cosets=0,
        pair_comparisons=0, best_retired_count=0, best=None,
        complete_declared_iterator=False, work_budget_exhausted_NOT_infeasibility=False,
        all_coefficient_ties_NOT_enumerated=True)
    stopped = False
    for code, description in cells:
        if report['cells_processed'] >= maximum_cells:
            report['work_budget_exhausted_NOT_infeasibility'] = True
            break
        report['cells_processed'] += 1
        if type(code) is not int or code < 0 or code.bit_length() > 8192:
            raise ValueError('exact bounded cell syndrome required')
        if not code:
            continue
        remainder, coordinate = augmented.reduce(code)
        bucket = buckets.setdefault(remainder, {})
        if coordinate in bucket:
            continue
        for previous_coordinate, (previous_code, previous_description) in bucket.items():
            if report['pair_comparisons'] >= maximum_comparisons:
                report['work_budget_exhausted_NOT_infeasibility'] = stopped = True
                break
            report['pair_comparisons'] += 1
            target = targets.get(coordinate ^ previous_coordinate)
            if target is None:
                continue
            mask, index = target
            if mask.bit_count() <= report['best_retired_count']:
                continue
            value = 0
            for j, v in enumerate(old):
                if mask >> j & 1:
                    value ^= v
            third, third_description = thirds[index]
            if value != code ^ previous_code ^ third:
                raise ValueError('three-cell exchange failed independent full-code XOR replay')
            report.update(best_retired_count=mask.bit_count(), best=dict(
                selected=[j for j in range(len(old)) if mask >> j & 1],
                cells=[previous_description, description, third_description],
                codes=[previous_code, code, third]))
        if stopped:
            break
        bucket[coordinate] = code, description
        report['distinct_cell_classes'] += 1
        if report['best_retired_count'] == len(old):
            report['early_stop_at_universal_retirement_upper_bound'] = True
            break
    else:
        report['complete_declared_iterator'] = True
    report['cosets'] = len(buckets)
    return report
