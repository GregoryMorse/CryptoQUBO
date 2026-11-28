"""Exact memory-bounded AND/MAJ technology mapping in compressed quotient space.

All pair products are replayed on complete care ONCE. Their outside
cosets have rank <= binom(parent_ports,2), then MAJ(a,b,c)=ab^ac^bc
gives every triple by three compressed XORs. Fixed-width records are
sorted by the EXACT coset,not a hash. Equal-coset old labels are joined.
This enumerates finite one/two-cell replacements,not arbitrary circuits.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
import time
import numpy as np
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def describe(code, count):
    cube = count**3
    if code >= cube:
        i, j = divmod(code-cube, count)
        return dict(kind='AND', wire_indices=[i, j])
    i, tail = divmod(code, count*count); j, k = divmod(tail, count)
    return dict(kind='MAJ', wire_indices=[i, j, k])


def truth_for(description, wires):
    values = [wires[i] for i in description['wire_indices']]
    if description['kind'] == 'AND' and len(values) == 2:
        return values[0] & values[1]
    if description['kind'] == 'MAJ' and len(values) == 3:
        a, b, c = values
        return (a & b) ^ (a & c) ^ (b & c)
    raise ValueError('reviewed AND/MAJ description required')


def product_labels(affine, old, wires, *, maximum_old_states=8, return_basis=False):
    return _product_labels(affine,old,wires,maximum_old_states=maximum_old_states,return_basis=return_basis,
                           limits=(8192,40))


def streamed_product_labels(affine,old,wires,*,maximum_old_states=32,return_basis=False):
    return _product_labels(affine,old,wires,maximum_old_states=maximum_old_states,return_basis=return_basis,
                           limits=(16384,48))


def _product_labels(affine,old,wires,*,maximum_old_states,return_basis,limits):
    # Default legacy callers retain their eight-state budget. A larger
    # explicit budget is only for exact Python-int syndrome bookkeeping;
    # no fixed-width record or physical-variable allocation is changed here.
    d, k, w = len(affine), len(old), len(wires)
    if (limits not in ((8192,40),(16384,48)) or not 3 <= maximum_old_states <= 32
            or not 2 <= d <= limits[1]+1 or not 2 <= k <= maximum_old_states or not 1 <= w <= 320
            or any(type(v) is not int or v < 0 or v.bit_length() > limits[0] for v in (*affine, *old, *wires))):
        raise ValueError('bounded physical-affine/old/readout truth columns required')
    full = BinarySpan(tuple([*affine, *old])); physical = BinarySpan(tuple(affine))
    if len(full.basis) != d+k or any(physical.reduce(v)[0] for v in wires):
        raise ValueError('independent affine/old columns and genuinely free parity readouts required')
    outside = {}; basis_rows = []; q = [[0]*w for _ in range(w)]; c = [[0]*w for _ in range(w)]
    for i, j in combinations_with_replacement(range(w), 2):
        actual = wires[i] & wires[j]; remainder, coordinate = full.reduce(actual)
        value, compressed = remainder, 0
        while value:
            pivot = value.bit_length()-1
            if pivot not in outside:
                outside[pivot] = (value, len(basis_rows)); basis_rows.append(value)
            row, index = outside[pivot]; value ^= row; compressed ^= 1 << index
        replay = 0
        for index, row in enumerate(basis_rows):
            if compressed >> index & 1:
                replay ^= row
        if replay != remainder:
            raise ValueError('compressed outside product failed independent full-care replay')
        for index, col in enumerate((*affine, *old)):
            if coordinate >> index & 1:
                replay ^= col
        if replay != actual:
            raise ValueError('product coset/coordinate failed complete physical truth identity')
        q[i][j] = q[j][i] = compressed; c[i][j] = c[j][i] = coordinate
    if len(basis_rows) > comb(d-1, 2):
        raise ValueError('outside product rank exceeded physical quadratic dimension')
    result = dict(q=q, c=c, rank=len(basis_rows), products_replayed=w*(w+1)//2,
                  source_full_care_replay=True)
    if return_basis:
        result['outside_basis_rows'] = basis_rows
    return result


def best_exchange(affine, old, wires, *, seconds=120, maximum_records=3000000):
    affine, old, wires = tuple(affine), tuple(old), tuple(wires)
    if not 1 <= seconds <= 300 or not 1 <= maximum_records <= 3000000:
        raise ValueError('finite bulk cell time and record limits required')
    started = time.monotonic(); w = len(wires); declared = w*(w+1)//2+comb(w, 3)
    report = dict(status='bulk_cell_budget_NOT_infeasibility', cells_declared=declared,
        cells_filled=0, cells_joined=0, iterator_completed=False, best_variable_gain=0,
        best=None, pair_label_comparisons=0, cosets=0, labels=0,
        coefficient_ties_NOT_exhaustively_enumerated=True,
        scope='ALL one/two AND/MAJ cells from THIS free-readout bank. Repeated MAJ inputs are dominated free readouts. Input polarities differ only by physical-affine phases. Not arbitrary circuits.')
    if declared > maximum_records:
        return dict(report, record_limit=maximum_records)
    labels = product_labels(affine, old, wires); q, c = labels['q'], labels['c']
    width = max(1, (labels['rank']+7)//8)
    dtype = np.dtype([('coset', f'V{width}'), ('coordinate', '<u8'), ('code', '<u4')])
    if declared*dtype.itemsize > 1 << 30:
        return dict(report, status='bulk_cell_allocation_guard_NOT_infeasibility')
    records = np.empty(declared, dtype=dtype); axis = 0; cube = w**3
    report.update(outside_product_rank=labels['rank'], products_replayed=labels['products_replayed'],
                  exact_coset_bytes=width, allocated_record_bytes=records.nbytes,
                  source_product_full_care_replay=True)
    for i, j in combinations_with_replacement(range(w), 2):
        records[axis] = (q[i][j].to_bytes(width, 'little'), c[i][j], cube+i*w+j); axis += 1
    for i, j, k in combinations(range(w), 3):
        if axis % 4096 == 0 and time.monotonic()-started >= seconds:
            return dict(report, cells_filled=axis, seconds=time.monotonic()-started)
        records[axis] = ((q[i][j] ^ q[i][k] ^ q[j][k]).to_bytes(width, 'little'),
                        c[i][j] ^ c[i][k] ^ c[j][k], i*w*w+j*w+k)
        axis += 1
    if axis != declared:
        raise ValueError('bulk cell exact record count changed')
    report['cells_filled'] = axis; records.sort(order='coset', kind='quicksort')
    d = len(affine); previous = None; bucket = {}; best_score = (0, 0, 0); zero = bytes(width)
    def consider(codes, coordinate):
        nonlocal best_score
        selected = coordinate >> d; cost = len(codes); retired = selected.bit_count(); gain = retired-cost
        score = (gain, -cost, retired)
        if gain <= 0 or score <= best_score:
            return
        descriptions = [describe(code, w) for code in codes]; value = 0
        for cell in descriptions:
            value ^= truth_for(cell, wires)
        for j, col in enumerate((*affine, *old)):
            if coordinate >> j & 1:
                value ^= col
        if value:
            raise ValueError('compressed bulk gain failed independent FULL truth replay')
        best_score = score
        report.update(best_variable_gain=gain, best=dict(selected=[j for j in range(len(old)) if selected >> j & 1],
            output_cost=cost, retired=retired, variable_gain=gain,
            affine_phase_word=coordinate & ((1 << d)-1), cells=descriptions))
    for row in records:
        if report['cells_joined'] % 4096 == 0 and time.monotonic()-started >= seconds:
            break
        report['cells_joined'] += 1; key = bytes(row['coset']); coordinate = int(row['coordinate']); code = int(row['code'])
        if key != previous:
            report['cosets'] += 1; bucket = {}; previous = key
        if key == zero:
            consider([code], coordinate)
        selector = coordinate >> d
        if selector in bucket:
            continue  # same exact coset,old label and output cost; phase is free.
        for other_coordinate, other_code in bucket.values():
            report['pair_label_comparisons'] += 1
            consider([other_code, code], other_coordinate ^ coordinate)
        bucket[selector] = (coordinate, code); report['labels'] += 1
    else:
        report['iterator_completed'] = True
        report['status'] = 'exact_bulk_AND_MAJ_single_pair_bank_completed'
    report['seconds'] = time.monotonic()-started
    return report
