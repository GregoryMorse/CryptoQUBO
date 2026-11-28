"""Exact finite-bank XOR coverage up to six cells by3+3 meet-in-middle.

Keep one minimum-cardinality representative per half-syndrome. This is
complete for existence and minimum CARDINALITY up to six,not for all
minimum-cardinality formulas or their coefficient costs.
"""
from itertools import combinations
import hashlib
import json


def minimum_up_to_six(columns, target):
    columns = tuple(columns)
    if (not 1 <= len(columns) <= 64 or type(target) is not int or target < 0
            or target.bit_length() > 8192 or any(type(c) is not int or c <= 0 or c.bit_length() > 8192 for c in columns)):
        raise ValueError('bounded exact positive finite-bank columns and target required')
    table = {0: 0}
    examined = 1
    for size in range(1, 4):
        for group in combinations(range(len(columns)), size):
            value, mask = 0, 0
            for index in group:
                value ^= columns[index]
                mask |= 1 << index
            previous = table.get(value)
            if previous is None or (mask.bit_count(), mask) < (previous.bit_count(), previous):
                table[value] = mask
            examined += 1
    best = None
    for value, left in table.items():
        right = table.get(value ^ target)
        if right is None:
            continue
        mask = left ^ right
        if best is None or (mask.bit_count(), mask) < (best.bit_count(), best):
            best = mask
    selected = None if best is None else [i for i in range(len(columns)) if best >> i & 1]
    if selected is not None:
        value = 0
        for index in selected:
            value ^= columns[index]
        if value != target or len(selected) > 6:
            raise ValueError('meet-in-middle cover failed exact XOR replay')
    digest = hashlib.sha256(json.dumps(sorted(table.items()), separators=(',', ':')).encode()).hexdigest()
    return dict(selected=selected, minimum_cardinality_up_to6=None if selected is None else len(selected),
        all_subsets_of_size_at_most3_enumerated=examined, half_syndromes=len(table),
        canonical_minimum_half_table_sha256=digest,
        no_up_to6_cover_in_THIS_finite_bank=selected is None,
        all_minimum_ties_and_coefficient_costs_NOT_enumerated=True)
