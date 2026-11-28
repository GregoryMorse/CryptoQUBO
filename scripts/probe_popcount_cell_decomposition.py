#!/usr/bin/env python3
"""Explain a verified small separator as a nonnegative sum of symmetric cells.

The candidate alphabet is copy/inequality and odd midpoint-popcount relations.
All cells vanish on EVERY source zero. Exact rational reconstruction, not the
floating LP status, gates a decomposition claim. This is a finite-chart probe,
not an all-width compiler or a claim that constraints are an evaluable DAG.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_cached_modular_leaf import lifted_qubo_features
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def cell_coefficients(width,indices,negations):
    """Integer coefficients of (T-1)^2 or (T-a)(T-a-1)/2."""
    size = len(indices)
    if size not in (2,3,5,7) or len(negations) != size or len(set(indices)) != size:
        raise ValueError('only two/three/five/seven distinct literal cells are allowed')
    weights = np.zeros(width,dtype=np.int64)
    for index,negation in zip(indices,negations):
        if not 0 <= index < width or negation not in (0,1):
            raise ValueError('invalid literal')
        weights[index] = 1-2*negation
    constant = sum(negations)
    if size == 2:
        scale,linear,shift = 2,2*(constant-1), (constant-1)**2
        singles = weights*weights+linear*weights
    else:
        a = size//2
        scale = 1
        singles = (weights*weights+(2*constant-2*a-1)*weights)//2
        shift = (constant-a)*(constant-a-1)//2
    pairs = [scale*int(weights[i])*int(weights[j])
             for i in range(width) for j in range(i+1,width)]
    return tuple(map(int,(*singles,*pairs,shift)))


def enumerate_cells(bits,zero_words,sizes=(2,3,5)):
    """Complement-gauge deduplicated cells which contain the source chart."""
    width = bits.shape[1]
    if width > 16 or set(sizes)-{2,3,5,7} or not len(zero_words):
        raise ValueError('finite cell enumeration is limited to sixteen coordinates')
    chart = bits[zero_words]
    cells = []
    for size in sizes:
        for indices in combinations(range(width),size):
            for mask in range(1 << (size-1)):
                negations = (0,)+tuple(mask >> i & 1 for i in range(size-1))
                counts = (chart[:,indices]*(1-2*np.asarray(negations))+np.asarray(negations)).sum(axis=1)
                allowed = (1,) if size == 2 else (size//2,size//2+1)
                if not np.all(np.isin(counts,allowed)):
                    continue
                coefficients = cell_coefficients(width,indices,negations)
                cells.append(dict(indices=indices,negations=negations,
                    allowed_popcounts=allowed,coefficients=coefficients))
    return cells


def exact_weights(matrix,target,floating):
    """A failed rational recovery is unknown, not a false exact certificate."""
    for limit in (100,10000,1000000):
        weights = [Fraction(float(value)).limit_denominator(limit) for value in floating]
        if min(weights,default=Fraction(0)) < 0:
            continue
        rebuilt = [sum((int(value)*weight for value,weight in zip(row,weights)),Fraction(0))
                   for row in matrix]
        if rebuilt == list(map(Fraction,target)):
            return weights
    return None


def greedy_relation_cover(features,cells,source_energy):
    """A short integer cell conjunction; not a minimum-cover claim."""
    uncovered = source_energy != 0
    coefficients = np.zeros(features.shape[1],dtype=np.int64)
    chosen = []
    while np.any(uncovered):
        best = None
        for index,cell in enumerate(cells):
            if index in chosen:
                continue
            q = np.asarray(cell['coefficients'],dtype=np.int64)
            energy = features[uncovered] @ q
            killed = int(np.count_nonzero(energy))
            score = (-killed,int(np.max(np.abs(coefficients+q))),len(cell['indices']),index)
            if best is None or score < best[0]:
                best = score,index,q
        if best is None or best[0][0] == 0:
            return None
        _,index,q = best
        chosen.append(index)
        coefficients += q
        uncovered &= features @ q == 0
    final = features @ coefficients
    if np.any(final < 0) or not np.array_equal(final == 0,source_energy == 0):
        raise AssertionError('integer cell conjunction failed complete-cube reconstruction')
    return dict(active_cells=len(chosen),coefficients=coefficients.tolist(),
        max_abs_coefficient=int(np.max(np.abs(coefficients))),
        nonzero_coefficients=int(np.count_nonzero(coefficients)),
        coefficient_l1=int(np.abs(coefficients).sum()),
        minimum_nonzero_energy=int(final[final > 0].min()),
        terms=[dict(indices=cells[i]['indices'],negations=cells[i]['negations'],
                    allowed_popcounts=cells[i]['allowed_popcounts'],weight=[1,1]) for i in chosen],
        exact_zero_set_reconstruction=True,minimal_cell_count_proved=False)


def probe(source,timeout,threads):
    if source.get('auxiliary_bits',0):
        raise ValueError('this explanatory probe uses aux-free charts only')
    audit = (verify_affine_leaf(source) if source.get('left_offset',0) or source.get('right_offset',0)
             else verified_streaming_entry(source)[2])
    width = len(source['left_basis'])+len(source['right_basis'])
    if width > 12:
        raise ValueError('this cell probe is limited to twelve coordinates')
    words = np.arange(1 << width,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width,dtype=np.uint64)) & 1).astype(np.int8)
    features = lifted_qubo_features(bits,width).astype(np.int8)
    target = tuple(map(int,source['coefficients']))
    source_energy = features @ np.asarray(target,dtype=np.int64)
    zero_words = np.flatnonzero(source_energy == 0)
    cells = enumerate_cells(bits,zero_words)
    coefficients = np.asarray([cell['coefficients'] for cell in cells],dtype=np.int64).T
    common = np.ones(len(words),dtype=bool)
    for cell in cells:
        energy = features @ np.asarray(cell['coefficients'],dtype=np.int64)
        if np.any(energy < 0) or np.any(energy[zero_words] != 0):
            raise AssertionError('symmetric primitive failed complete integer audit')
        common &= energy == 0
    report = dict(format='cryptoqubo.popcount-cell-decomposition.v1',status='unknown',
        modulus=source['modulus'],variables=width,auxiliary_bits=0,
        source_coefficients=target,source_verification=audit,
        candidate_counts={str(size):sum(len(c['indices']) == size for c in cells) for size in (2,3,5)},
        source_zero_states=len(zero_words),all_cells_zero_states=int(common.sum()),
        all_cells_zero_set_matches_source=bool(np.array_equal(common,source_energy == 0)),
        scope='one verified chart and copy/three/five-input symmetric cells; no uniform recurrence claim')
    report['greedy_integer_relation_cover'] = greedy_relation_cover(features,cells,source_energy)
    if not cells:
        report['status'] = 'empty_alphabet'
        return report
    import gurobipy as gp
    started = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0)
        env.start()
        with gp.Model(env=env) as model:
            model.Params.Threads = threads
            model.Params.TimeLimit = timeout
            weights = model.addMVar(len(cells),lb=0)
            model.addConstr(coefficients @ weights == np.asarray(target,dtype=np.float64))
            model.setObjective(weights.sum(),gp.GRB.MINIMIZE)
            model.optimize()
            report.update(lp_status=int(model.Status),seconds=time.monotonic()-started)
            if model.SolCount:
                rational = exact_weights(coefficients,target,weights.X)
                if rational is not None:
                    active = [(cell,weight) for cell,weight in zip(cells,rational) if weight]
                    active_zero = np.ones(len(words),dtype=bool)
                    for cell,weight in active:
                        active_zero &= features @ np.asarray(cell['coefficients'],dtype=np.int64) == 0
                    if not np.array_equal(active_zero,source_energy == 0):
                        raise AssertionError('positive exact decomposition has a different zero set')
                    report.update(status='exact_decomposition',active_cells=len(active),
                        terms=[dict(indices=c['indices'],negations=c['negations'],
                                    allowed_popcounts=c['allowed_popcounts'],
                                    weight=[w.numerator,w.denominator]) for c,w in active],
                        exact_coefficient_reconstruction=True,
                        exact_zero_set_reconstruction=True,
                        minimal_cell_count_proved=False)
                else:
                    report['status'] = 'rational_recovery_unknown'
            elif model.Status == gp.GRB.INFEASIBLE:
                report['status'] = 'restricted_decomposition_infeasible'
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--max-seconds',type=float,default=15)
    parser.add_argument('--threads',type=int,default=4)
    args = parser.parse_args()
    if args.max_seconds <= 0 or not np.isfinite(args.max_seconds) or args.threads < 1:
        parser.error('finite positive budgets required')
    source = min(certificate_records(json.loads(args.input.read_text())),
                 key=lambda c:c['max_abs_coefficient'])
    report = probe(source,args.max_seconds,args.threads)
    report['source'] = str(args.input)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
