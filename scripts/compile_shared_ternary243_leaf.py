#!/usr/bin/env python3
"""Publishable compact shared243 cores from verified finite ternary cells.

Nine COPY pairs in the23-port affine source can share physical ports. Source
zero metadata may propose additional aliases, but the entire reduced cube and
all162 unit pairs are independently checked. Preserve both affine offsets.
The25-port zero-offset wrapper remains outside the unchanged primary density
threshold; do not promote it to the legacy catalog or claim a recurrence.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER
from sat_qubo.shared_inverse_leaf import quotient_affine_candidate,verify_shared_leaf,metrics,complement_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.ternary_radix_qubo import direct_ternary243_recharted_affine_unit_product_qubo
from scripts.compile_ternary243_merged_leaf import compile_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def compile_shared(q=TERNARY243_MERGED_CORRECTION_CELL,decoder=TERNARY243_MERGED_CORRECTION_DECODER,source='verified finite ternary merged cell'):
    disjoint=compile_leaf(tuple(map(int,q)),tuple(map(int,decoder)))
    return compile_source(disjoint,source,q,decoder)


def compile_source(disjoint,source,q=(),decoder=()):
    leaf=quotient_affine_candidate(disjoint)
    if leaf['auxiliary_bits']:raise ValueError('shared ternary candidate retained a hidden auxiliary')
    leaf.update(construction_type='finite_ternary_merged_cell_with_exact_COPY_port_quotient',
        source=source,cell_coefficients=tuple(map(int,q)),decoder_coefficients=tuple(map(int,decoder)),
        cell_verification=disjoint['cell_verification'],
        source_affine_variables=23,equivalent_zero_offset_wrapper_variables=25,
        primary_zero_offset_catalog_eligible=False,unit_targets_only=True,
        binary_modulo_adapters_included=False,factor_range_constraints_included=False,
        minor_embedding_measured=False,global_minimality_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def preferred_shared():
    problem,encoding=direct_ternary243_recharted_affine_unit_product_qubo()
    source=dict(modulus=243,target=1,variables=encoding.n,auxiliary_bits=0,
        left_basis=problem.left_basis,right_basis=problem.right_basis,
        left_offset=problem.left_offset,right_offset=problem.right_offset,
        coefficients=tuple(encoding.coefficients),
        expected_raw_zero_words=sorted(sum(b<<i for i,b in enumerate(bits)) for _,bits,_ in encoding.zero_witnesses),
        cell_verification=dict(assignments=4096,all_actual_unit_groups_composition_checked=True))
    return compile_source(source,'preferred published integer-state rechart')


def best_gauge(leaf):
    """Exact exhaustive complement census; not optimization over QUBO formulas."""
    n=leaf['variables']
    if n>18:raise ValueError('small finite gauge census only')
    c,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n)
    if sum(map(abs,leaf['coefficients']))>=1<<40:raise ValueError('safe int64 norm required')
    words=np.arange(1<<n,dtype=np.uint64)
    bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    adjacency=np.zeros((n,n),dtype=np.int64)
    for (i,j),v in pairs.items():adjacency[i,j]=adjacency[j,i]=v
    cross=bits@adjacency
    diagonals=(1-2*bits)*(cross+np.asarray(linear))
    constants=c+bits@np.asarray(linear)+(bits*cross).sum(axis=1)//2
    pair_max=max(map(abs,pairs.values()),default=0)
    radius=np.maximum(np.abs(diagonals).max(axis=1),np.maximum(np.abs(constants),pair_max))
    nnz=np.count_nonzero(diagonals,axis=1)+(constants!=0)+sum(v!=0 for v in pairs.values())
    l1=np.abs(diagonals).sum(axis=1)+np.abs(constants)+sum(map(abs,pairs.values()))
    best=int(np.lexsort((words,l1,nnz,radius))[0])
    result=complement_shared_leaf(leaf,best)
    result['verification']=verify_shared_leaf(result);result['metrics']=metrics(result)
    expected=(int(radius[best]),int(nnz[best]),int(l1[best]))
    if expected!=(result['metrics']['maxQ'],result['metrics']['nnz'],result['metrics']['L1']):
        raise AssertionError('gauge census disagrees with independent coefficient metrics')
    result.update(complement_gauge_census_assignments=1<<n,
        optimal_only_over_complements_of_fixed_polynomial=True)
    return result


def score(leaf):
    m=metrics(leaf)
    return leaf['variables'],leaf['auxiliary_bits'],m['maxQ'],m['nnz'],m['L1']


def run(output,portfolio=None):
    certificates=[compile_shared(),preferred_shared()]
    if portfolio is not None:
        records=json.loads(Path(portfolio).read_text())['parents']
        for record in records:
            certificates.append(compile_shared(record['coefficients'],record['decoder_coefficients'],
                dict(portfolio=str(portfolio),parent_id=record['id'])))
    gauged=[best_gauge(c) for c in certificates]
    best=min(gauged,key=score)
    report=dict(format='cryptoqubo.shared-ternary243-compilation.v1',status='verified',
        best_certificate=best,candidate_scores=[score(c) for c in certificates],
        gauged_candidate_scores=[score(c) for c in gauged],
        source_affine_ports=23,source_zero_offset_ports=25,
        all_candidates_independently_integer_cube_verified=True,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    print(dict(status='verified',modulus=243,variables=best['variables'],metrics=best['metrics'],
        unit_pairs=best['verification']['unit_pairs'],candidates=len(certificates)))
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--portfolio',type=Path);a=p.parse_args();run(a.output,a.portfolio)
