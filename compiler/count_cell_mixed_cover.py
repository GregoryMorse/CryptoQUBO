"""Exact finite count-bank plus one/two AND/MAJ cells;variable cost first.

Reuse full-care pair-product compression. The extra coordinates are an
INDEPENDENT COUNT-SYNDROME BASIS plus the target carry,not physical ports.
Exact BFS gives minimum count cost for every syndrome. Opposite target-bit
labels in identical outside cosets are joined by bounded NumPy tiles.
"""
from collections import deque
from itertools import combinations, combinations_with_replacement
from math import comb
import time
import numpy as np
from compiler.bulk_free_readout_cells import product_labels, describe, truth_for
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def count_distances(generators, dimension):
    return _count_distances(generators,dimension,maximum_dimension=18)


def _count_distances(generators,dimension,*,maximum_dimension):
    if (maximum_dimension not in (18,20) or not 2 <= dimension <= maximum_dimension or not 1 <= len(generators) <= 64
            or any(type(v) is not int or not 0 < v < 1 << dimension for v in generators)
            or len(BinarySpan(tuple(generators)).basis) != dimension):
        raise ValueError('bounded spanning exact count-coordinate bank required')
    distance = np.full(1 << dimension, 255, dtype=np.uint8)
    words = np.zeros(1 << dimension, dtype=np.uint64); distance[0] = 0; queue = deque([0])
    while queue:
        source = queue.popleft()
        for i, g in enumerate(generators):
            target = source ^ g
            if distance[target] == 255:
                distance[target] = int(distance[source])+1
                words[target] = np.uint64(int(words[source]) ^ (1 << i)); queue.append(target)
    if np.any(distance == 255):
        raise ValueError('BFS missed a supposedly spanned count syndrome')
    states = np.arange(len(distance), dtype=np.uint32); exact = distance.astype(np.int16)
    for g in generators:
        if np.any(np.abs(exact-exact[states ^ g]) > 1):
            raise ValueError('count distances failed independent unit-edge Lipschitz lower-bound check')
    for target in range(len(distance)):
        word = int(words[target]); value = 0
        for i, g in enumerate(generators):
            if word >> i & 1:
                value ^= g
        if value != target or word.bit_count() != int(distance[target]):
            raise ValueError('BFS count-cost witness failed exact XOR/cardinality replay')
    return distance, words


def best_cover(B, carry, count_forms, wire_forms, *, maximum_outputs=6, seconds=120):
    return _best_cover(B,carry,count_forms,wire_forms,maximum_outputs=maximum_outputs,seconds=seconds,
                       limits=(8192,40,6,18))


def best_cover_streamed(context,count_forms,wire_forms,*,maximum_outputs=8,seconds=180):
    from compiler.streamed_count_context import _validate_problem
    _validate_problem(context['problem'])
    if not np.array_equal(context['B'],context['problem']['A'][:,1:]) or pack(context['labels'])!=context['carry']:
        raise ValueError('explicit streamed complete-care context changed')
    return _best_cover(context['B'],context['carry'],count_forms,wire_forms,
        maximum_outputs=maximum_outputs,seconds=seconds,limits=(16384,48,8,20))


def _best_cover(B,carry,count_forms,wire_forms,*,maximum_outputs,seconds,limits):
    started = time.monotonic(); deadline = started+seconds; B = np.asarray(B, dtype=np.int64)
    if (limits not in ((8192,40,6,18),(16384,48,8,20))
            or B.ndim != 2 or not 1 <= len(B) <= limits[0] or not 1 <= B.shape[1] <= limits[1]
            or np.any((B != 0) & (B != 1)) or not 1 <= len(count_forms) <= 128
            or not 1 <= len(wire_forms) <= 320 or not 1 <= maximum_outputs <= limits[2]
            or not 1 <= seconds <= 240):
        raise ValueError('bounded actual-care mixed count/cell cover required')
    n = B.shape[1]; A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = ((1 << len(B))-1, *map(pack, B.T)); physical = BinarySpan(affine)
    if len(physical.basis) != n+1:
        raise ValueError('independent complete-care affine source required')
    def values(f, maximum):
        if len(f) != n+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20:
            raise ValueError('literal bounded source form required')
        result = A @ np.asarray(f, dtype=np.int64)
        if np.any((result < 0) | (result > maximum)):
            raise ValueError('source form failed complete-care integer range')
        return result
    counts = {}; canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    for f in count_forms:
        f = canonical(f); column = pack(values(f, 3)//2); label = physical.reduce(column)[0]
        score = lambda g: (max(map(abs, g)), sum(map(abs, g)), tuple(g))
        if label and (label not in counts or score(f) < score(counts[label])):
            counts[label] = f
    target = physical.reduce(carry)[0]; count_space = BinarySpan(tuple(counts)); r = len(count_space.basis)
    if not 2 <= r <= limits[3] or len(counts) > 64:
        raise ValueError('finite mixed-cover count-syndrome budget exceeded')
    basis = tuple(count_space.basis[p][0] for p in sorted(count_space.basis)); coordinate_space = BinarySpan(basis)
    generators = []
    for label in counts:
        rem, coordinate = coordinate_space.reduce(label)
        if rem:
            raise ValueError('count label left its exact coordinate basis')
        generators.append(coordinate)
    distance, words = _count_distances(generators,r,maximum_dimension=limits[3])
    outside_target = bool(count_space.reduce(target)[0])
    target_coordinate = coordinate_space.reduce(target)[1] if not outside_target else 0
    wire_records = {}; count_list = list(counts.values()); count_columns = [pack(values(f, 3)//2) for f in count_list]
    for f in wire_forms:
        f = min(tuple(f), (1-f[0], *[-v for v in f[1:]])); wire_records.setdefault(f, pack(values(f, 1)))
    forms = list(wire_records); wires = list(wire_records.values()); w = len(wires)
    if limits[0]==16384:
        from compiler.bulk_free_readout_cells import streamed_product_labels
        labeler=streamed_product_labels
    else:
        labeler=product_labels
    labels = labeler(affine, [*basis, *([target] if outside_target else [])], wires, maximum_old_states=32)
    q, c = labels['q'], labels['c']; d = len(affine); width = max(1, (labels['rank']+7)//8)
    declared = w*(w+1)//2+comb(w, 3)
    dtype = np.dtype([('outside', f'V{width}'), ('inside', '<u4'), ('code', '<u4')])
    if declared > 3000000 or declared*dtype.itemsize > 1 << 30:
        raise ValueError('finite mixed technology-bank allocation guard exceeded')
    records = np.empty(declared, dtype=dtype); axis = 0; cube = w**3
    report = dict(status='mixed_count_cell_budget_NOT_infeasibility', best=None,
        complete_iterator=False, records_declared=declared, records_filled=0, count_labels=len(counts),
        count_syndrome_dimension=r, exact_BFS_states=len(distance), source_products_replayed=labels['products_replayed'],
        target_outside_cached_count_span=outside_target,
        outside_product_rank=labels['rank'], allocated_record_bytes=records.nbytes,
        groups_joined=0, pair_distance_comparisons=0, best_output_cost=None,
        minimum_output_cost_observed=None,
        count_forms=[list(f) for f in count_list], wire_forms=[list(f) for f in forms],
        scope='THIS finite count bank plusALL one/two AND/MAJ cells fromTHIS verified wire bank. '
              'Minimum output cost in the enumerated family,not all circuits or coefficient ties.')
    for i, j in combinations_with_replacement(range(w), 2):
        records[axis] = (q[i][j].to_bytes(width, 'little'), c[i][j] >> d, cube+i*w+j); axis += 1
    for i, j, k in combinations(range(w), 3):
        if axis % 4096 == 0 and time.monotonic() >= deadline:
            return dict(report, records_filled=axis, seconds=time.monotonic()-started)
        records[axis] = ((q[i][j] ^ q[i][k] ^ q[j][k]).to_bytes(width, 'little'),
                        (c[i][j] ^ c[i][k] ^ c[j][k]) >> d, i*w*w+j*w+k); axis += 1
    report['records_filled'] = axis; records.sort(order=('outside', 'inside'), kind='quicksort')
    outside = records['outside']; boundaries = np.r_[0, np.flatnonzero(outside[1:] != outside[:-1])+1, len(records)]
    zero = bytes(width); count_mask = (1 << r)-1; best = maximum_outputs+1
    def consider(codes, syndrome):
        nonlocal best
        total = len(codes)+int(distance[syndrome])
        observed=report['minimum_output_cost_observed']
        if observed is None or total<observed:
            report['minimum_output_cost_observed']=total
        if total >= best or total > maximum_outputs:
            return
        selection = int(words[syndrome]); count_indices = [i for i in range(len(count_list)) if selection >> i & 1]
        cells = [describe(code, w) for code in codes]; output = 0
        for cell in cells:
            output ^= truth_for(cell, wires)
        for i in count_indices:
            output ^= count_columns[i]
        rem, phase = physical.reduce(carry ^ output)
        if rem:
            raise ValueError('mixed cover failed independent FULL-care arithmetic carry identity')
        best = total
        report.update(best_output_cost=total, best=dict(count_indices=count_indices, cells=cells,
            physical_output_cost=total, phase=[phase >> i & 1 for i in range(n+1)],
            full_care_count_and_cell_identity_verified=True))
    for left, right in zip(boundaries[:-1], boundaries[1:]):
        if time.monotonic() >= deadline:
            break
        report['groups_joined'] += 1
        if bytes(outside[left]) == zero:
            candidates = records[left:right]
            valid = candidates[(candidates['inside'] >> r) == 1] if outside_target else candidates
            if len(valid):
                syndromes = (valid['inside'] ^ target_coordinate) & count_mask
                scores = distance[syndromes]; i = int(np.argmin(scores))
                consider([int(valid[i]['code'])], int(syndromes[i]))
        if best <= 2 or right-left < 2:
            continue
        group = records[left:right]
        _unique, first = np.unique(group['inside'], return_index=True); group = group[first]
        if outside_target:
            a = group[(group['inside'] >> r) == 0]; b = group[(group['inside'] >> r) == 1]
        else:
            a = b = group
        if not len(a) or not len(b):
            continue
        chunk = max(1, (1 << 20)//len(b))
        for start in range(0, len(a), chunk):
            aa = a[start:start+chunk]
            syndrome = (aa['inside'][:, None] ^ b['inside'][None, :] ^ target_coordinate) & count_mask
            scores = distance[syndrome]; index = int(np.argmin(scores)); row, col = divmod(index, len(b))
            report['pair_distance_comparisons'] += scores.size
            consider([int(aa[row]['code']), int(b[col]['code'])], int(syndrome[row, col]))
            if time.monotonic() >= deadline:
                break
    else:
        report.update(complete_iterator=True, status='exact_finite_mixed_count_cell_family_completed')
    report['seconds'] = time.monotonic()-started
    return report
