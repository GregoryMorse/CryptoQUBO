"""Reuse audited minimum-width dyadic catalog graphs, not larger raw supports.

Remove exactly three energy/trace-free high coordinates and the sign port.
Coefficientwise replay checks the resulting common-XOR relation; numerical
zero metadata merely proposes this reduction and never certifies it. Optionally
split one exposed output weight. Full-cube LP separation and integer audits
precede every result. All COPY and offset ports remain counted.
"""
from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import quotient_candidate, restrict_coefficients, verify_shared_leaf
from scripts.compile_sector_trace_mobius_leaf import compile_leaf, homogenize, verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features, atomic_json
from scripts.search_trace_relation_window import solve_window, assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality


def catalog_folded_case(modulus):
    if modulus not in (1024, 2048):
        raise ValueError('finite catalog-derived1024/2048 windows only')
    entry = load_modular_cache()[(modulus, 1, False)]
    source = quotient_candidate(modulus, entry)
    if source['auxiliary_bits'] or not all(source['left_weights']):
        raise ValueError('audited all-left-port source required')
    audit = verify_shared_leaf(source, deadline=time.monotonic()+20)
    n = source['variables']; q = source['coefficients']
    active = {i for i in range(n) if q[i]}
    active.update(i for pair, c in zip(combinations(range(n), 2), q[n:-1]) if c for i in pair)
    free = tuple(i for i in range(n) if i not in active)
    sign = [i for i in active if source['right_weights'][i] % 4 == 2]
    if len(free) != 3 or len(sign) != 1:
        raise ValueError('three free high axes and one sign axis are required')
    sign = sign[0]; high = modulus//8
    if any((source['left_weights'][i]+source['right_weights'][i]) % modulus for i in free):
        raise ValueError('free axes must preserve the trace')
    if {sum(source['right_weights'][i] for j, i in enumerate(free) if word >> j & 1) % modulus
        for word in range(8)} != set(range(0, modulus, high)):
        raise ValueError('free axes do not span the complete high subgroup')
    inputs = tuple(i for i in sorted(active) if i != sign and source['right_weights'][i])
    outputs = tuple(i for i in sorted(active) if i != sign and not source['right_weights'][i])
    axes = inputs+outputs; g, k = len(axes), len(inputs)
    if k != modulus.bit_length()-6 or g > 16:
        raise ValueError('unexpected finite folded input geometry')
    aliases = tuple((axes.index(i), 0, 1) if i in axes else (None, 0, 0) for i in range(n))
    core_q = restrict_coefficients(q, aliases, g)
    order = axes+(sign,)+free
    reordered = restrict_coefficients(q, tuple((order.index(i), 0, 1) for i in range(n)), n)
    hq = homogenize(core_q, g)
    extension = tuple((i, 0, 1) for i in range(g+1))
    expected = restrict_coefficients(hq, extension, n)
    if expected != reordered:
        raise AssertionError('catalog source is not exactly its folded common-XOR relation')
    fixed_mask = sum(1 << i for i in (sign, *free))
    selected = sorted({sum(((word >> old) & 1) << i for i, old in enumerate(axes))
                       for word in audit['all_zero_words'] if not word & fixed_mask})
    if len(selected) != 1 << k:
        raise ValueError('a complete folded input cube is required')
    bits, F = features(np.arange(1 << g, dtype=np.uint64), g)
    labels = bits[np.asarray(selected), :k].astype(np.int64) @ np.asarray([1 << j for j in range(k)])
    if set(map(int, labels)) != set(range(1 << k)):
        raise ValueError('folded witnesses do not represent every input word')
    right = tuple(source['right_weights'][i] for i in axes)
    trace = tuple((source['right_weights'][i]+source['left_weights'][i]) % modulus for i in axes)
    problem = dict(modulus=modulus, exponent=modulus.bit_length()-1, k=k,
        masks=tuple(range(g)), folded_high_unit=True, coefficients=core_q,
        zero_rows=bits[np.asarray(selected)].tolist(), right_weights=right,
        trace_weights=trace, trace_offset=(source['left_offset']+source['right_offset']) % modulus,
        right_offset=source['right_offset'])
    u = (problem['right_offset']+bits.astype(np.int64) @ np.asarray(right)) % modulus
    t = (problem['trace_offset']+bits.astype(np.int64) @ np.asarray(trace)) % modulus
    valid = (t-u)*u % modulus == 1
    case = dict(problem=problem, bits=bits, F=F.astype(float), integerF=F.astype(np.int64),
        valid=valid, selected=np.asarray(selected), known_cell_q=core_q,
        force_seeded_master=True, family='audited_catalog_graph_folded_common_XOR',
        original_catalog_source_variables=n, old_core_axes=axes, old_sign_axis=sign,
        old_free_axes=free, source_full_cube_audit=audit)
    integer_energy = case['integerF'] @ np.asarray(core_q, dtype=np.int64)
    if np.any(integer_energy < (~valid).astype(np.int64)) or np.any(integer_energy[case['selected']]):
        raise AssertionError('folded core fails its complete integer cube')
    leaf = compile_leaf(problem)
    assert_counted_geometry(problem, 0)
    verify_sector_witnesses(problem, leaf)
    verify_shared_leaf(leaf, deadline=time.monotonic()+20)
    if copied_quality(leaf)[0] != sum(entry[:2]):
        raise AssertionError('folding failed to preserve the fully counted interface width')
    return case


def split_output_case(base, index):
    parent = base['problem']; k = parent['k']; old_g = len(parent['masks'])
    if not k <= index < old_g:
        raise ValueError('only a nonzero exposed output radix may be split')
    m = parent['modulus']; weight = parent['trace_weights'][index]
    divisor = weight & -weight
    first = divisor//2 if weight == divisor else weight-divisor
    second = weight-first
    if not 0 < first < m or not 0 < second < m:
        raise ValueError('the split must expose two nonzero radix digits')
    trace = list(parent['trace_weights']); trace[index] = first; trace.append(second)
    right = (*parent['right_weights'], 0); g = old_g+1
    bits, F = features(np.arange(1 << g, dtype=np.uint64), g)
    u = (parent['right_offset']+bits.astype(np.int64) @ np.asarray(right)) % m
    t = (parent['trace_offset']+bits.astype(np.int64) @ np.asarray(trace)) % m
    valid = (t-u)*u % m == 1
    selected = np.asarray([int(w)+(((int(w) >> index) & 1) << old_g) for w in base['selected']])
    linear = list(parent['coefficients'][:old_g])+[1]; linear[index] += 1
    pairs = {p: int(c) for p, c in zip(combinations(range(old_g), 2), parent['coefficients'][old_g:-1]) if c}
    pairs[index, old_g] = -2
    known = tuple(linear)+tuple(pairs.get(p, 0) for p in combinations(range(g), 2))+(parent['coefficients'][-1],)
    problem = dict(parent, masks=tuple(range(g)), coefficients=known, right_weights=right,
                   trace_weights=tuple(trace), zero_rows=bits[selected].tolist())
    case = dict(problem=problem, bits=bits, F=F.astype(float), integerF=F.astype(np.int64),
        valid=valid, selected=selected, known_cell_q=known, force_seeded_master=True,
        family='catalog_multioutput_one_exposed_radix_split', split_index=index, weight_split=(first, second))
    energy = case['integerF'] @ np.asarray(known, dtype=np.int64)
    if np.any(energy < (~valid).astype(np.int64)) or np.any(energy[selected]):
        raise AssertionError('split output seed fails its complete integer cube')
    assert_counted_geometry(problem, 0)
    return case


def run(modulus, output, seconds=120, maximum_gauges=48):
    import gurobipy as gp
    if not 1 <= seconds <= 120 or not 1 <= maximum_gauges <= 128:
        raise ValueError('finite per-window time and gauge budget required')
    started = time.monotonic(); deadline = started+seconds
    base = catalog_folded_case(modulus); g = len(base['problem']['masks']); k = base['problem']['k']
    cases = [None]+list(range(k, g)); rows = []; best = None; bounded = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for index in cases:
            if time.monotonic() >= deadline:
                break
            case = base if index is None else split_output_case(base, index)
            case_deadline = min(deadline, time.monotonic()+seconds/len(cases))
            leaf, solves, proof = solve_window(case, env, case_deadline, maximum_gauges=maximum_gauges)
            row = dict(split_index=index, solves=solves, fixed_graph_negative_proof=proof)
            if leaf is not None:
                leaf['class_product_masks'] = []
                row['COPY_quality'] = leaf['COPY_quality']
                if best is None or tuple(leaf['COPY_quality']) < tuple(best['COPY_quality']):
                    best = leaf
                if leaf['COPY_quality'][1] <= 2 and (bounded is None or tuple(leaf['COPY_quality']) < tuple(bounded['COPY_quality'])):
                    bounded = leaf
                    print(dict(event='verified_catalog_graph_maxQ2',modulus=modulus,quality=leaf['COPY_quality']),flush=True)
            rows.append(row)
            if bounded is not None and bounded['COPY_quality'][0] == sum(load_modular_cache()[(modulus,1,False)][:2]):
                break
    result = dict(format='cryptoqubo.catalog-trace-window.v1',modulus=modulus,records=rows,
        tested=len(rows),proposed=len(cases),best_variable_first_certificate=best,best_maxQ2_certificate=bounded,
        source_variables=base['original_catalog_source_variables'],folded_variables=g,input_variables=k,
        seconds=time.monotonic()-started,public_catalog_mutated=False,global_minimality_proved=False,
        uniform_linear_recurrence_proved=False,
        scope='One independently audited catalog graph, canonical free-high subgroup and sign reduction; optional one exposed output split. All COPY/offset costs included; different representatives and other graphs are not excluded.')
    atomic_json(output,result)
    print(dict(modulus=modulus,tested=len(rows),bounded=bounded['COPY_quality'] if bounded else None),flush=True)
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus',type=int,choices=(1024,2048),required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=120)
    parser.add_argument('--maximum-gauges',type=int,default=48)
    args=parser.parse_args();run(args.modulus,args.output,args.seconds,args.maximum_gauges)
