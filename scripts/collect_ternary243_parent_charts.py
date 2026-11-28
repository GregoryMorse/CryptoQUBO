#!/usr/bin/env python3
"""Collect verified equal-width parent ZERO CHARTS, not duplicate coefficients.

These are research branches, not primary-catalog replacements. Feasibility
and lookahead precede norm polishing; exact4096-state audit plus copy/decoder
composition verifies the243 unit relation without a dense23-variable model.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER
from scripts.compile_ternary243_merged_leaf import verify_full_cell,compile_leaf
from scripts.search_ternary_any_energy_faces import search
from scripts.polish_streaming_fixed_leaf import atomic_json


def parent_record(q,decoder,source):
    q=tuple(map(int,q));decoder=tuple(map(int,decoder))
    audit,_valid=verify_full_cell(q,decoder)
    leaf=compile_leaf(q,decoder)
    signature=dict(decoder=decoder,raw_zero_words=audit['raw_zero_words'])
    ident=hashlib.sha256(json.dumps(signature,sort_keys=True).encode()).hexdigest()[:24]
    return dict(id=ident,source=source,coefficients=q,decoder_coefficients=decoder,
        variables=23,auxiliary_bits=0,cell_variables=12,
        cell_verification=audit,max_abs_coefficient=leaf['max_abs_coefficient'],
        nonzero_coefficients=leaf['nonzero_coefficients'],coefficient_l1=leaf['coefficient_l1'],
        left_offset=leaf['left_offset'],left_basis=leaf['left_basis'],
        right_offset=leaf['right_offset'],right_basis=leaf['right_basis'],
        verification=dict(exact_entire_cell_assignments=4096,semantic243_unit_pairs=162,
            nonnegative_copy_plus_cell_decomposition=True,full23_variable_cube_streamed=False),
        global_variable_minimality_proved=False,uniform_linear_recurrence_proved=False)


def collect(limit=12,seconds=45,start_seed=0):
    if not 2<=limit<=24 or not 0<seconds<=90:
        raise ValueError('finite parent portfolio required')
    began=time.monotonic();parents={};attempts=[]

    def accept(q,decoder,source):
        record=parent_record(q,decoder,source);ident=record['id']
        if ident in parents:
            score=lambda r:(r['max_abs_coefficient'],r['nonzero_coefficients'],r['coefficient_l1'])
            if score(record)<score(parents[ident]):
                parents[ident]=record
            return False
        parents[ident]=record;return True

    accept(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER,'published incumbent')
    previous=ROOT/'research_results/compact_campaign_20261001/round184/new243_certificate.json'
    if previous.exists():
        old=json.loads(previous.read_text())
        accept(old['merged_cell_coefficients'],old['decoder_coefficients'],'round184 independently full-cube verified alternative')
    for offset in range(128):
        if len(parents)>=limit or seconds-(time.monotonic()-began)<=3:
            break
        seed=start_seed+offset
        result=search('243',min(4,seconds-(time.monotonic()-began)),seed,1,8)
        fresh=False
        if result['status']=='sat':
            cert=result['certificates'][0]
            try:
                fresh=accept(cert['coefficients'],cert['decoder_coefficients'],dict(method='unbounded coefficient-first ANY LP',seed=seed))
            except ValueError:
                attempts.append(dict(seed=seed,status='finite_parent_integer_height_guard'))
                continue
        attempts.append(dict(seed=seed,status=result['status'],new_zero_chart=fresh,
            seconds=result['seconds'],LPs=sum(len(c['iterations']) for c in result['charts'])))
    return dict(format='cryptoqubo.ternary243-parent-zero-chart-portfolio.v1',status='verified_portfolio',
        parents=list(parents.values()),attempts=attempts,seconds=time.monotonic()-began,
        distinct_parent_charts=len(parents),deduplication='decoder plus exact accepted zero words, not coefficient hash',
        primary_catalog_mutated=False,uniform_linear_recurrence_proved=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=12)
    parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--start-seed',type=int,default=0)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=collect(args.limit,args.seconds,args.start_seed);atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds','distinct_parent_charts')})
