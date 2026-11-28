"""Costed count prefix feeding ONE/TWO new AND/MAJ cells on complete care.

Unlike parity-only helpers, h=floor(S/2) itself may feed later gates.
The residual low bit W=S-2h is also an integer-affine Boolean port on
the extended graph. Every prefix is charged one real physical output.
The optional old/new join pairs a new prefix-consuming gate with an
old-port-only gate. It still does not search deeper chains.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
import time
import numpy as np
from compiler.bulk_free_readout_cells import product_labels, describe, truth_for
from compiler.count_cell_mixed_cover import count_distances
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(B, carry, count_forms, wire_forms):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or not 2 <= len(count_forms) <= 128
            or not 1 <= len(wire_forms) <= 320):
        raise ValueError('bounded complete-care prefix technology bank required')
    n = B.shape[1]; A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    physical = ((1 << len(B))-1, *map(pack, B.T)); affine = BinarySpan(physical)
    if len(affine.basis) != n+1:
        raise ValueError('full physical-affine column rank required')
    def values(f, maximum):
        if len(f) != n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('bounded integer source form required')
        v = A @ np.asarray(f, dtype=np.int64)
        if np.any((v < 0) | (v > maximum)):
            raise ValueError('source form failed complete-care range replay')
        return v
    counts = {}; forms = {}; columns = {}
    for raw in count_forms:
        f = min(tuple(raw), (3-raw[0], *[-v for v in raw[1:]]))
        col = pack(values(f, 3)//2); label = affine.reduce(col)[0]
        if label:
            counts.setdefault(label, f)
    count_space = BinarySpan(tuple(counts))
    basis = tuple(count_space.basis[p][0] for p in sorted(count_space.basis))
    coordinate_space = BinarySpan(basis); rank = len(basis)
    if not 2 <= rank <= 18 or len(counts) > 64:
        raise ValueError('bounded exact count-cost syndrome required')
    target = affine.reduce(carry)[0]
    if not count_space.reduce(target)[0]:
        raise ValueError('handle count-only carry before prefix enrichment')
    generators = [coordinate_space.reduce(c)[1] for c in counts]
    distances, selections = count_distances(generators, rank)
    for raw in wire_forms:
        f = min(tuple(raw), (1-raw[0], *[-v for v in raw[1:]]))
        forms.setdefault(f, pack(values(f, 1)))
    forms.setdefault(tuple([0]*(n+1)), 0)
    if len(forms) > 320:
        raise ValueError('finite readout-bank guard exceeded')
    wire_forms = list(forms); wires = list(forms.values())
    full_columns = (*physical, *basis, target); full = BinarySpan(full_columns)
    labels = product_labels(physical, [*basis, target], wires,
                            maximum_old_states=32, return_basis=True)
    return dict(B=B, A=A, carry=carry, n=n, physical=physical, affine=affine,
        count_forms=list(counts.values()), count_columns=[pack(values(f, 3)//2) for f in counts.values()],
        coordinate_space=coordinate_space, count_rank=rank, distances=distances,
        selections=selections, wire_forms=wire_forms, wires=wires,
        full_columns=full_columns, full=full, labels=labels)


def prepare_old_cells(bank):
    """Build and sort the old-only gate table once, reused by every prefix."""
    if 'old_cells' in bank:
        return
    w = len(bank['wires']); labels = bank['labels']; width = max(1, (labels['rank']+7)//8)
    declared = w*(w+1)//2+comb(w, 3)
    dtype = np.dtype([('outside', f'V{width}'), ('inside', '<u4'), ('code', '<u4')])
    if declared > 5500000 or declared*dtype.itemsize > 1 << 29:
        raise ValueError('one reusable old-gate table allocation guard exceeded')
    records = np.empty(declared, dtype=dtype); q, c = labels['q'], labels['c']; axis = 0; d = bank['n']+1
    for i, j in combinations_with_replacement(range(w), 2):
        records[axis] = (q[i][j].to_bytes(width, 'little'), c[i][j] >> d, w**3+i*w+j); axis += 1
    for i, j, k in combinations(range(w), 3):
        records[axis] = ((q[i][j]^q[i][k]^q[j][k]).to_bytes(width, 'little'),
                        (c[i][j]^c[i][k]^c[j][k]) >> d, i*w*w+j*w+k); axis += 1
    if axis != declared:
        raise ValueError('old-only cell iterator cardinality changed')
    records.sort(order=('outside', 'inside'), kind='quicksort')
    bank.update(old_cells=records, old_outside_bytes=width)


def search_prefix(bank, form, *, maximum_outputs=6, seconds=10, include_old_new=True):
    if not 2 <= maximum_outputs <= 6 or not .1 <= seconds <= 60:
        raise ValueError('bounded costed prefix search required')
    started = time.monotonic(); n = bank['n']; A = bank['A']; w = len(bank['wires'])
    if (len(form) != n+1 or any(type(v) is not int for v in form)
            or sum(map(abs, form)) >= 2**20):
        raise ValueError('bounded literal prefix count form required')
    S = A @ np.asarray(form, dtype=np.int64)
    if np.any((S < 0) | (S > 3)):
        raise ValueError('prefix count failed complete-care range')
    h, low = pack(S//2), pack(S & 1); g_rem, g = bank['coordinate_space'].reduce(bank['affine'].reduce(h)[0])
    if g_rem:
        raise ValueError('this scout requires a prefix from the verified count-bank span')
    wires = [*bank['wires'], h, low]; total = w+2
    labels = bank['labels']; q = [[0]*total for _ in range(total)]; c = [[0]*total for _ in range(total)]
    for i in range(w):
        q[i][:w] = labels['q'][i]; c[i][:w] = labels['c'][i]
    rows = list(labels['outside_basis_rows']); outside = {v.bit_length()-1:(v, i) for i, v in enumerate(rows)}
    for i in range(total):
        for j in range(max(w, i), total):
            actual = wires[i] & wires[j]; value, coordinate = bank['full'].reduce(actual)
            remainder = value; compressed = 0
            while value:
                pivot = value.bit_length()-1
                if pivot not in outside:
                    outside[pivot] = (value, len(rows)); rows.append(value)
                row, k = outside[pivot]; value ^= row; compressed ^= 1 << k
            replay = 0
            for k, row in enumerate(rows):
                if compressed >> k & 1:
                    replay ^= row
            if replay != remainder:
                raise ValueError('prefix product outside coordinate failed full replay')
            for k, col in enumerate(bank['full_columns']):
                if coordinate >> k & 1:
                    replay ^= col
            if replay != actual:
                raise ValueError('prefix product physical/syndrome identity failed full replay')
            q[i][j] = q[j][i] = compressed; c[i][j] = c[j][i] = coordinate
    if len(rows) > comb(n, 2)+2*w+3:
        raise ValueError('prefix product rank exceeded explicit source-product dimension')
    width = max(1, (len(rows)+7)//8)
    dtype = np.dtype([('outside', f'V{width}'), ('inside', '<u4'), ('code', '<u4')])
    declared = comb(total, 3)-comb(w, 3)+total*(total+1)//2-w*(w+1)//2
    if declared > 110000 or declared*dtype.itemsize > 1 << 27:
        raise ValueError('small prefix-cell record allocation guard exceeded')
    records = np.empty(declared, dtype=dtype); axis = 0; cube = total**3; d = n+1
    for j in (w, w+1):
        for i in range(j+1):
            records[axis] = (q[i][j].to_bytes(width, 'little'), c[i][j] >> d, cube+i*total+j); axis += 1
    for i, j in combinations(range(w), 2):
        for k in (w, w+1):
            records[axis] = ((q[i][j]^q[i][k]^q[j][k]).to_bytes(width, 'little'),
                            (c[i][j]^c[i][k]^c[j][k]) >> d, i*total*total+j*total+k); axis += 1
    for i in range(w):
        records[axis] = ((q[i][w]^q[i][w+1]^q[w][w+1]).to_bytes(width, 'little'),
                        (c[i][w]^c[i][w+1]^c[w][w+1]) >> d, i*total*total+w*total+w+1); axis += 1
    if axis != declared:
        raise ValueError('prefix technology iterator cardinality changed')
    records.sort(order=('outside', 'inside'), kind='quicksort')
    out = records['outside']; boundaries = np.r_[0, np.flatnonzero(out[1:] != out[:-1])+1, len(records)]
    distance = bank['distances']; count_rank = bank['count_rank']; count_mask = (1 << count_rank)-1
    report = dict(status='prefix_cell_budget_NOT_infeasibility', prefix_form=list(form),
        prefix_physical_output_cost=1, cells_declared=declared, cells_filled=axis,
        allocated_record_bytes=records.nbytes, outside_product_rank=len(rows),
        groups_joined=0, complete_iterator=False, best=None,
        old_new_pairs_included=include_old_new, old_new_pair_iterator_complete=False,
        scope='THIS prefix plusONE/TWO AND/MAJ gates,at leastONE using h or W,plusTHIS finite count bank. '
              'Old/new pairs are included only when explicitly reported. Deeper chains are NOT included.')
    best = maximum_outputs+1
    def consider(codes, syndrome):
        nonlocal best
        gamma = int(distance[syndrome ^ g] < distance[syndrome]); state = syndrome ^ (g if gamma else 0)
        cost = 1+len(codes)+int(distance[state])
        if cost >= best or cost > maximum_outputs:
            return
        selection = int(bank['selections'][state]); selected = [i for i in range(len(bank['count_forms'])) if selection >> i & 1]
        cells = [describe(code, total) for code in codes]; output = h if gamma else 0
        for cell in cells:
            output ^= truth_for(cell, wires)
        for i in selected:
            output ^= bank['count_columns'][i]
        rem, phase = bank['affine'].reduce(bank['carry'] ^ output)
        if rem:
            raise ValueError('prefix cover failed independent complete-care carry replay')
        best = cost
        report['best'] = dict(physical_output_cost=cost, prefix_physical_output_cost=1,
            prefix_carry_coefficient=gamma, cells=cells, count_indices=selected,
            phase=[phase >> i & 1 for i in range(n+1)],
            full_care_carry_identity_verified=True, all_intermediate_outputs_charged=True)
    zero = bytes(width)
    interrupted = False
    for left, right in zip(boundaries[:-1], boundaries[1:]):
        if time.monotonic()-started >= seconds:
            break
        report['groups_joined'] += 1; group = records[left:right]
        if bytes(out[left]) == zero:
            valid = group[group['inside'] >> count_rank == 1]
            if len(valid):
                sy = valid['inside'] & count_mask; scores = np.minimum(distance[sy], distance[sy ^ g])
                index = int(np.argmin(scores)); consider([int(valid[index]['code'])], int(sy[index]))
        _labels, first = np.unique(group['inside'], return_index=True); group = group[first]
        a = group[group['inside'] >> count_rank == 0]; b = group[group['inside'] >> count_rank == 1]
        if not len(a) or not len(b):
            continue
        chunk = max(1, (1 << 19)//len(b))
        for start in range(0, len(a), chunk):
            if time.monotonic()-started >= seconds:
                interrupted = True
                break
            aa = a[start:start+chunk]; sy = (aa['inside'][:, None] ^ b['inside'][None, :]) & count_mask
            scores = np.minimum(distance[sy], distance[sy ^ g]); idx = int(np.argmin(scores)); i, j = divmod(idx, len(b))
            consider([int(aa[i]['code']), int(b[j]['code'])], int(sy[i, j]))
        if interrupted:
            break
    else:
        report.update(status='exact_finite_count_prefix_new_cell_family_complete', complete_iterator=True)
    if include_old_new and report['complete_iterator']:
        prepare_old_cells(bank); old = bank['old_cells']; old_width = bank['old_outside_bytes']
        old_outside = old['outside']; base_rank = labels['rank']; joined = 0
        for record in records:
            if time.monotonic()-started >= seconds:
                report.update(status='prefix_old_new_join_budget_NOT_infeasibility', complete_iterator=False)
                break
            key = int.from_bytes(bytes(record['outside']), 'little')
            if key >> base_rank:
                continue
            key = np.void(key.to_bytes(old_width, 'little'))
            left = int(np.searchsorted(old_outside, key, side='left'))
            right = int(np.searchsorted(old_outside, key, side='right'))
            if left == right:
                continue
            inside = int(record['inside']); group = old[left:right]
            group = group[(group['inside'] >> count_rank) != (inside >> count_rank)]
            if not len(group):
                continue
            sy = (group['inside'] ^ inside) & count_mask
            scores = np.minimum(distance[sy], distance[sy ^ g]); index = int(np.argmin(scores))
            desc = describe(int(group[index]['code']), w); parts = desc['wire_indices']
            code = (total**3+parts[0]*total+parts[1] if desc['kind'] == 'AND'
                    else parts[0]*total*total+parts[1]*total+parts[2])
            consider([code, int(record['code'])], int(sy[index])); joined += 1
        else:
            report.update(old_new_pair_iterator_complete=True,
                          status='exact_finite_count_prefix_new_AND_old_cell_family_complete')
        report.update(old_new_groups_joined=joined, old_cell_records=len(old),
                      shared_old_record_bytes=old.nbytes)
    report['seconds'] = time.monotonic()-started
    return report
