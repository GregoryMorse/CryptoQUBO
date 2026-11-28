#!/usr/bin/env python3
"""Lookahead729 feasibility of distinct verified243 parent zero charts."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.ternary_parent_chart_lift import ParentChartLift
from scripts.search_ternary_any_energy_faces import search
from scripts.polish_streaming_fixed_leaf import atomic_json


def probe(source,seconds=60,outputs=2,offset=0,stride=1,per_parent=5):
    if not 0<seconds<=90 or outputs not in (2,3) or stride<1 or not 0<=offset<stride or not 3<=per_parent<=20:
        raise ValueError('finite compact parent lookahead required')
    began=time.monotonic();portfolio=json.loads(source.read_text())
    report=dict(format='cryptoqubo.ternary729-parent-portfolio-lookahead.v1',status='unknown',
        source=str(source),outputs=outputs,variables=27+outputs,parents=[],certificates=[],
        scope='Distinct independently verified243 zero charts, unbounded coefficient-first ANY162 semantics; local plateaus/timeouts are UNKNOWN',
        uniform_linear_recurrence_proved=False,global_infeasibility_proved=False)
    for index in range(offset,len(portfolio['parents']),stride):
        remaining=seconds-(time.monotonic()-began)
        if remaining<=3:
            break
        record=portfolio['parents'][index]
        cell=ParentChartLift(record['coefficients'],record['decoder_coefficients'],outputs)
        if cell.parent_chart_id!=record['id']:
            raise AssertionError('parent signature mismatch')
        result=search(f'729-parent-{record["id"]}',min(per_parent,remaining),index+101,24,3,technology=cell.technology())
        report['parents'].append(dict(parent_index=index,parent_id=record['id'],prefix_rows=len(cell.inputs),
            parent_maxQ=record['max_abs_coefficient'],status=result['status'],seconds=result['seconds'],
            best_numerical_covered_groups=result['best_covered_groups'],
            decoder_charts=len(result['charts']),LPs=sum(len(c['iterations']) for c in result['charts']),
            face_result=result))
        if result['status']=='sat':
            report.update(status='sat',certificates=result['certificates'],seconds=time.monotonic()-began)
            return report
    report['seconds']=time.monotonic()-began
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--outputs',type=int,default=2)
    parser.add_argument('--offset',type=int,default=0)
    parser.add_argument('--stride',type=int,default=1)
    parser.add_argument('--per-parent',type=float,default=5)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=probe(args.source,args.seconds,args.outputs,args.offset,args.stride,args.per_parent)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds')})
