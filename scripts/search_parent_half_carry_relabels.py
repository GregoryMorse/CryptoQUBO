#!/usr/bin/env python3
"""Relabel a half-modulus carry by XOR with one raw coordinate.

For H=m/2, H*(z XOR a) == H*(z+a) mod m. Add H to the raw
decoder weight and XOR a into the selected carry without adding variables.
Combined with a raw parity chart this can turn differences of overlapping
majorities into ordinary majority cells. Small-width probes gate any expansion.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_parent_raw_parity_charts import frame,candidate as base_candidate,semantic_case,sets_to_try,GRAMMAR
from scripts.search_parent_sum_coordinate_lifts import run
from scripts.polish_streaming_fixed_leaf import atomic_json


def candidate(f,mask):
    point=base_candidate(f,mask)
    if point is None:return None
    (left,right),selection,_,_=point;base=f['baseline'];p=base['p'];m=base['modulus'];k=f['parent']['s']
    bit=f['half_carry_raw_bit']
    if bit not in range(p):raise ValueError('finite low raw coordinate required')
    if left[-1]!=m//2 or right[-1]:raise AssertionError('last state must remain a left-only half-modulus carry')
    left=list(left);left[bit]=(left[bit]+m//2)%m;left=tuple(left)
    trigger=(np.arange(len(selection))>>bit)&1
    selection=selection^(trigger<<k)
    words=np.arange(len(selection),dtype=np.uint64)+(selection.astype(np.uint64)<<p)
    zeros=f['lookup'][words]
    if np.any(zeros<0):raise AssertionError('remaining domain constrained the new carry')
    x=(1+base['raw_bits'][f['rows']]@np.asarray(left[:p])+
        base['state_bits'][f['codes']]@np.asarray(left[p+3:]))%m
    y=(1+base['raw_bits'][f['rows']]@np.asarray(right[:p])+
        base['state_bits'][f['codes']]@np.asarray(right[p+3:]))%m
    rhs=(x*y%m!=1).astype(float)
    if np.any(rhs[zeros]):raise AssertionError('half-carry coordinate relabeling changed semantics')
    return (left,right),selection,zeros,rhs


def grammar_for(bit):
    def configured_frame(parent,audit,chart):
        f=frame(parent,audit,chart);f['half_carry_raw_bit']=bit
        return f
    return dict(GRAMMAR,frame=configured_frame,candidate=candidate,
        format='cryptoqubo.parent-half-carry-relabel.v1',
        construction='raw_parity_chart_with_half_modulus_carry_xor',
        scope=f'one raw parity chart, high carry XOR raw bit{bit}, all parent state high-weight lifts; numerical negatives not general UNSAT')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--parent-r',type=int,default=9)
    p.add_argument('--carry-bit',type=int,required=True);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args();report=run(a.output,a.parent_r,'raw_parity',a.seconds,grammar_for(a.carry_bit))
    report['half_carry_raw_xor_bit']=a.carry_bit
    for leaf in report['certificates']:leaf['half_carry_raw_xor_bit']=a.carry_bit
    atomic_json(a.output,report)
