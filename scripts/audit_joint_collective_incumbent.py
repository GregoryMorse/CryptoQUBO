"""Audit ALL native aliases of a partial joint incumbent, not just its window.

A positive selected-energy objective need not mean the polynomial lacks other
zero witnesses outside the search window. Scan the complete cube and count
actual unit-prefix coverage before deciding what the point does or does not do.
Numerical and integer results are kept separate; no automatic publication.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_promoted_carry_core import assembled_score,copy_objective_shift
from scripts.polish_projected_six_star_core import export_audited_core


def prefix_coverage(case,words):
    expected=set(range(1,case['modulus']//8,2));witnesses={}
    for word in words:
        y=(case['right_offset']+sum(c*(word>>i&1) for i,c in enumerate(case['right_weights'])))%case['modulus']
        label=y%(case['modulus']//8);witnesses.setdefault(label,int(word))
    return dict(covered=len(set(witnesses)&expected),expected=len(expected),
        missing=sorted(expected-set(witnesses)),selected=sorted(witnesses.values()))


def run(source,face_proof,master,output,*,seconds=60):
    if not 10<=seconds<=90:raise ValueError('finite exhaustive residual audit required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen face')
    records=data['records'];report=dict(format='cryptoqubo.joint-incumbent-whole-cube-audit.v1',status='auditing',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_compiler_NOT_claimed=True,integer_points=[])
    def save():report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    if not records or 'numeric_incumbent' not in records[-1]:
        report['status']='no_saved_incumbent';save();return report
    case=dict(face['core_decoder']);point=np.asarray(records[-1]['numeric_incumbent']['coefficients'],dtype=float)
    m=json.loads(master.read_text());mask=(1<<case['width'])-1
    fixed=sorted(set(face['zero_face']['selected_zero_words'])-{w for a in m['representatives'] for w in (a,mask^a)})
    _,Z=features(fixed,case['width']);case['selected']=tuple(fixed)
    checker=HalfCubeOracle(case);bad,numeric=checker.scan(point,deadline=deadline)
    report.update(numeric_complete_cube_audit=numeric,numeric_bad_words=bad,status='numeric_whole_cube_'+numeric['status']);save()
    if bad is None:return report
    shift=copy_objective_shift(case)
    for index,candidate in enumerate(common_denominator_candidates(point,Z,maximum=512,denominator_limit=32)):
        if index>=4 or deadline-time.monotonic()<1:break
        row=dict(coefficients=candidate,assembled_score=assembled_score(candidate,shift),status='pending_integer_audit')
        report['integer_points'].append(row);save()
        failed,audit=checker.scan(candidate,exact=True,deadline=deadline)
        row.update(status=audit['status'],audit=audit,bad_words=failed);save()
        if failed is None:break
        if failed:continue
        coverage=prefix_coverage(case,audit['all_zero_words']);row['coverage']=coverage;save()
        if coverage['missing']:continue
        full_case=dict(case,selected=tuple(coverage['selected']));leaf,physical=export_audited_core(full_case,candidate,audit)
        report.update(status='verified_full_alias_QUBO_recovered',shared_leaf=leaf,disjoint_leaf=physical,
            publication_independent_replay_STILL_REQUIRED=True);save();return report
    save();print(dict(status=report['status'],integer_points=len(report['integer_points']),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','master','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);a=p.parse_args();run(a.source,a.face_proof,a.master,a.output,seconds=a.seconds)
