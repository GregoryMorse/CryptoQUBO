"""Audit a solver-free finite mod729 circuit and a bounded coordinate gauge scan."""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import (
    _unit729_unverified_record,_unit729_coupled_unverified_record,encode_unit729,
    _unit729_precision21_unverified_record,encode_unit729_precision21,collective_ternary_precision_cell)
from sat_qubo.shared_inverse_leaf import complement_shared_leaf,metrics,verify_shared_leaf,residues
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def finite_gauge_selection(leaf,source_audit):
    """Low-weight gauges plus ALL source zero words; not an exhaustive claim."""
    n=leaf['variables'];words={0,*source_audit['all_zero_words']}
    for weight in(1,2,3):
        words.update(sum(1<<i for i in ports)for ports in combinations(range(n),weight))
    words=np.asarray(sorted(words),dtype=np.int64)
    constant,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n)
    A=np.zeros((n,n),dtype=np.int64);linear=np.asarray(linear,dtype=np.int64)
    for(i,j),c in pairs.items():A[i,j]=A[j,i]=c
    bits=(words[:,None]>>np.arange(n))&1;neighbors=bits@A
    constants=constant+bits@linear+np.sum(bits*neighbors,axis=1)//2
    singles=np.abs(linear+neighbors);coupler_cap=max(map(abs,pairs.values()))
    caps=np.maximum(np.maximum(singles.max(axis=1),coupler_cap),constants)
    nnz=np.count_nonzero(singles,axis=1)+sum(bool(c)for c in pairs.values())+(constants!=0)
    l1=singles.sum(axis=1)+sum(map(abs,pairs.values()))+constants
    order=np.lexsort((words,l1,nnz,caps));index=int(order[0]);gauge=int(words[index])
    candidate=complement_shared_leaf(leaf,gauge);m=metrics(candidate)
    if(m['maxQ'],m['nnz'],m['L1'])!=(int(caps[index]),int(nnz[index]),int(l1[index])):
        raise ValueError('batched finite gauge ranking differs from exact substitution')
    return candidate,dict(masks_tested=len(words),selected_complement_gauge_word=gauge,
        invariant_coupler_cap=coupler_cap,exhaustive_all_gauge_optimality_NOT_claimed=True)


def run(output,technology='separate',precision_source=None):
    if output.exists():raise ValueError('fresh immutable constructive729 audit required')
    began=time.monotonic()
    if technology=='collective':
        if precision_source is None:raise ValueError('verified source precision cell report required')
        import json
        from scripts.polish_collective_ternary_precision_cell import validate
        r=json.loads(precision_source.read_bytes());cell=validate(r['candidate'],r['candidate']['coefficients'])
        compiled=collective_ternary_precision_cell()
        if tuple(compiled['coefficients'])!=tuple(cell['coefficients']):
            raise ValueError('finite technology cell differs from the verified source point')
        raw=_unit729_precision21_unverified_record(compiled)
    else:raw=(_unit729_unverified_record if technology=='separate'else _unit729_coupled_unverified_record)()
    source_audit=verify_shared_leaf(raw)
    leaf,gauge=finite_gauge_selection(raw,source_audit)
    vector=verify_shared_leaf(leaf);scalar=gray_audit(leaf,maximum_variables=22)
    if(vector['all_zero_words']!=scalar['all_zero_words']or vector['unit_pairs']!=scalar['unit_pairs']
            or vector['invalid_semantic_gap']!=scalar['minimum_invalid_energy']):
        raise ValueError('independent scalar/vector complete-cube oracles disagree')
    if vector['unit_pairs']!=486 or len(vector['all_zero_words'])!=648:
        raise ValueError('finite729 circuit zero relation has the wrong cardinality')
    zeros=set(vector['all_zero_words']);witnesses=set()
    for value in range(729):
        if value%3==0:continue
        bits=(encode_unit729_precision21(value,compiled,gauge_word=gauge['selected_complement_gauge_word'])
            if technology=='collective'else encode_unit729(value,gauge_word=gauge['selected_complement_gauge_word']))
        word=sum(b<<i for i,b in enumerate(bits));witnesses.add(word)
        if word not in zeros or residues(leaf,bits)!=(value,pow(value,-1,729)):
            raise ValueError('constructive finite729 witness failed independent modular inverse oracle')
    if len(witnesses)!=486:raise ValueError('constructive finite729 coverage incomplete')
    leaf.update(verification=vector,metrics=metrics(leaf),
        construction_module='sat_qubo.ternary_unit_chart.'+{
            'separate':'midpoint_unit729_leaf','coupled':'coupled_unit729_leaf','collective':'precision_unit729_leaf'}[technology],
        witness_encoder='sat_qubo.ternary_unit_chart.'+('encode_unit729_precision21'if technology=='collective'else'encode_unit729'),
        inverse_series_and_witnesses_are_finite_solver_free=True,
        global_minimality_proved=False,global_coefficient_minimality_proved=False)
    atomic_json(output,dict(status='independently_verified_constructive_finite_unit729_circuit',
        candidate=leaf,technology=technology,raw_metrics=metrics(raw),best_metrics=metrics(leaf),gauge_search=gauge,
        scalar=scalar,vector=vector,constructive_witnesses_verified=486,
        coefficient_solver_used=False,production_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,adapter_costs_included=False,
        seconds=time.monotonic()-began))
    print('VERIFIED unit729',leaf['variables'],metrics(leaf),'gauge',gauge,'seconds',time.monotonic()-began,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--technology',choices=('separate','coupled','collective'),default='separate')
    p.add_argument('--precision-source',type=Path)
    a=p.parse_args();run(a.output,a.technology,a.precision_source)
