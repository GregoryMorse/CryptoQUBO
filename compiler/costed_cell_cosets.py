"""Joint one/two-cell exchanges with actual physical OUTPUT costs.

Do not require each cell's parity to lie in affine+old span: two equal
OUTSIDE cosets cancel jointly. Keep a cheapest output-cost representative
per coset/old-selector label. This is complete for variable-saving single
or pair choices in the supplied finite bank, not for coefficient ties or
arbitrary multi-cell circuits.
"""
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def best_exchange(affine, old, cells, *, maximum_cells=600000):
    affine, old = tuple(affine), tuple(old)
    if (not 1 <= len(affine) <= 49 or not 3 <= len(old) <= 8
            or any(type(v) is not int or v < 0 or v.bit_length() > 8192 for v in (*affine, *old))
            or not 1 <= maximum_cells <= 600000):
        raise ValueError('bounded exact affine/old columns and cell budget required')
    span = BinarySpan((*affine, *old)); d = len(affine)
    if len(span.basis) != d+len(old):
        raise ValueError('independent physical affine and old-state columns required')
    buckets = {}; best_score = (0, 0, 0)
    report = dict(cells_processed=0, distinct_cost_labels=0, cosets=0, pair_comparisons=0,
        best_variable_gain=0, best=None, iterator_completed=False,
        all_equal_cost_coefficient_ties_NOT_enumerated=True)
    def consider(entries, coordinate):
        nonlocal best_score
        selected = coordinate >> d; cost = sum(e['cost'] for e in entries)
        retired = selected.bit_count(); gain = retired-cost
        score = (gain, -cost, retired)
        if gain <= 0 or score <= best_score:
            return
        value = 0
        for e in entries:
            value ^= e['truth']
        for i, col in enumerate(old):
            if selected >> i & 1:
                value ^= col
        phase = coordinate & ((1 << d)-1)
        for i, col in enumerate(affine):
            if phase >> i & 1:
                value ^= col
        if value:
            raise ValueError('joint costed exchange failed independent full-column XOR replay')
        best_score = score
        report.update(best_variable_gain=gain, best=dict(
            selected=[j for j in range(len(old)) if selected >> j & 1], output_cost=cost,
            retired=retired, variable_gain=gain, affine_phase_word=phase,
            cells=[e['description'] for e in entries], cell_costs=[e['cost'] for e in entries]))
    for truth, cost, description in cells:
        if report['cells_processed'] >= maximum_cells:
            report['cell_budget_exhausted_NOT_infeasibility'] = True
            break
        if (type(truth) is not int or truth < 0 or truth.bit_length() > 8192
                or type(cost) is not int or not 1 <= cost <= 4):
            raise ValueError('exact full truth and literal physical output cost required')
        report['cells_processed'] += 1
        remainder, coordinate = span.reduce(truth)
        entry = dict(truth=truth, coordinate=coordinate, cost=cost, description=description)
        if not remainder:
            consider([entry], coordinate)
        bucket = buckets.setdefault(remainder, {})
        selector = coordinate >> d; previous = bucket.get(selector)
        if previous is not None and previous['cost'] <= cost:
            continue
        for label, other in bucket.items():
            if label == selector:
                continue
            report['pair_comparisons'] += 1
            consider([other, entry], other['coordinate'] ^ coordinate)
        if previous is None:
            report['distinct_cost_labels'] += 1
        bucket[selector] = entry
    else:
        report['iterator_completed'] = True
    report['cosets'] = len(buckets)
    return report
