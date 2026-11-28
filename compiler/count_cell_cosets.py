"""Exact streaming pair replacement modulo a fixed old-state GF2 span."""
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def best_pair(old, cells, *, maximum_cells=500000):
    old = tuple(old)
    if (not 3 <= len(old) <= 8 or any(type(c) is not int or c <= 0 or c.bit_length() > 8192 for c in old)
            or not 1 <= maximum_cells <= 600000):
        raise ValueError('bounded independent old count classes required')
    span = BinarySpan(old)
    if len(span.basis) != len(old):
        raise ValueError('old count classes must be independent;retire affine dependencies first')
    buckets = {}
    report = dict(cells_processed=0, distinct_cell_classes=0, cosets=0,
        best_retired_count=0, best=None, complete_declared_iterator=False,
        all_coefficient_ties_NOT_enumerated=True)
    for code, description in cells:
        report['cells_processed'] += 1
        if report['cells_processed'] > maximum_cells:
            raise ValueError('explicit finite cell-budget exceeded;not an infeasibility result')
        if type(code) is not int or code < 0 or code.bit_length() > 8192:
            raise ValueError('exact bounded cell syndrome required')
        if not code:
            continue
        remainder, selector = span.reduce(code)
        bucket = buckets.setdefault(remainder, {})
        if selector in bucket:
            continue
        for previous_selector, (previous_code, previous_description) in bucket.items():
            selected = selector ^ previous_selector
            count = selected.bit_count()
            if count < 3 or count <= report['best_retired_count']:
                continue
            value = 0
            for i, column in enumerate(old):
                if selected >> i & 1:
                    value ^= column
            if value != code ^ previous_code:
                raise ValueError('coset selector failed independent exact XOR replay')
            report.update(best_retired_count=count, best=dict(
                selected=[i for i in range(len(old)) if selected >> i & 1],
                cells=[previous_description, description], codes=[previous_code, code]))
        bucket[selector] = (code, description)
        report['distinct_cell_classes'] += 1
        if report['best_retired_count'] == len(old):
            report['early_stop_at_universal_retirement_upper_bound'] = True
            break
    else:
        report['complete_declared_iterator'] = True
    report['cosets'] = len(buckets)
    return report
