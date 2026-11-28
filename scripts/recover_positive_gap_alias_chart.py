"""Exactly recover a numerically positive-gap chart WITHOUT catalog promotion.

Unit invalid gap is only a normalization. An LP point with global invalid
gap>0 can be scaled. First reconstruct its full near-zero rational kernel,
then independently audit integral candidates over the entire Boolean cube.
Large-coefficient research feasibility proofs are never useful catalog gains.
"""
from fractions import Fraction
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.diagnose_quadratic_zero_face import modular_pivots
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score
from scripts.probe_collective_alias_chart import check_prefix_chart
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.audit_joint_collective_incumbent import prefix_coverage


def rational_kernel_candidate(point,zero_words,width,grid):
    import sympy as sp
    basis_words=[]
    for start in range(0,len(zero_words),128):
        combined=basis_words+list(zero_words[start:start+128]);_,Z=features(combined,width)
        pivots=modular_pivots(Z.T);basis_words=[combined[i] for i in pivots]
    _,B=features(basis_words,width);R,pivots=sp.Matrix(B.astype(np.int64).tolist()).rref()
    free=tuple(i for i in range(len(point)) if i not in pivots)
    if not free:raise ValueError('near-zero equations leave no nonzero quadratic')
    denominator=math.lcm(*(int(v.q) for v in R))
    if denominator.bit_length()>128:raise ValueError('finite rational projection height exceeded')
    raw=[[int(v*denominator) for v in R.row(i)] for i in range(R.rows)]
    free_values=[int(round(float(point[i])*grid)) for i in free];answer=[0]*len(point)
    for i,value in zip(free,free_values):answer[i]=denominator*value
    for row,i in zip(raw,pivots):answer[i]=-sum(row[j]*value for j,value in zip(free,free_values))
    divisor=math.gcd(*answer)
    if not divisor:raise ValueError('rational projection vanished')
    answer=tuple(v//divisor for v in answer)
    if sum(map(abs,answer))>=1<<59:raise ValueError('finite exact energy height guard exceeded')
    for start in range(0,len(zero_words),512):
        _,Z=features(zero_words[start:start+512],width)
        if np.any(Z.astype(np.int64)@np.asarray(answer,dtype=np.int64)):raise ValueError('projected numerator lost a near-zero equation')
    return answer,dict(exact_zero_rank=len(pivots),free_coordinates=len(free),grid=grid,rref_denominator=denominator)


def run(source,face_proof,output,*,seconds=60):
    if not 10<=seconds<=100:raise ValueError('finite positive-gap research recovery required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen face')
    base=dict(face['core_decoder']);point=data['records'][-1]['last_relaxed_coefficients'];chosen=data['records'][-1]['chosen_words']
    mask=(1<<base['width'])-1;primal=json.loads((ROOT/'research_results/compact_campaign_20261001/round653/escape_primal.json').read_text())
    chart=tuple(sorted(set(primal['retained_zero_words'])|{w for a in chosen for w in (a,mask^a)}));check_prefix_chart(base,chart)
    checker=HalfCubeOracle(base);bad,audit=checker.scan(point,deadline=deadline,collect_near_zeros=True)
    rows=[];report=dict(format='cryptoqubo.positive-gap-alias-chart-recovery.v1',status='numeric_gap_only',numeric_audit=audit,
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_face_sha256=data['source_face_sha256'],
        selected_zero_words=chart,candidates=rows,public_catalog_mutated=False,
        large_coefficient_research_proof_NOT_a_catalog_improvement=True)
    def save():report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    if bad is None or audit['minimum_energy']<-1e-7 or not audit['minimum_invalid_energy']>1e-7:
        report['status']='no_globally_positive_numeric_gap';save();return report
    near=sorted(set(audit['numeric_near_zero_words'])|set(chart));shift=copy_objective_shift(base)
    report['numeric_scaled_maxQ']=float(np.max(np.abs(np.asarray(point)/audit['minimum_invalid_energy']+shift)));save()
    for grid in (16,256,4096,65536,1048576):
        if deadline-time.monotonic()<3:break
        try:candidate,projection=rational_kernel_candidate(point,near,base['width'],grid)
        except ValueError as exc:rows.append(dict(grid=grid,status='projection_guard_or_inconsistent_near_zeros',error=str(exc)));save();continue
        row=dict(coefficients=candidate,projection=projection,status='pending_exact_cube',score=assembled_score(candidate,shift));rows.append(row);save()
        bad,exact=checker.scan(candidate,exact=True,deadline=deadline);row.update(status=exact['status'],audit=exact);save()
        if bad is None:break
        if bad or exact['status']!='verified':continue
        coverage=prefix_coverage(base,exact['all_zero_words']);row['coverage']=coverage
        if coverage['missing']:save();continue
        leaf,physical=export_audited_core(dict(base,selected=chart),candidate,exact)
        report.update(status='exact_research_feasible_chart_NOT_catalog_quality',best_core_coefficients=candidate,
            shared_leaf=leaf,disjoint_leaf=physical,actual_integer_invalid_gap=exact['minimum_invalid_energy'],
            normalized_integer_COPY_maxQ_over_gap=physical['max_abs_coefficient']/exact['minimum_invalid_energy'],
            independent_reverse_replay_STILL_REQUIRED=True);save();break
    save();print(dict(status=report['status'],numeric_gap=audit['minimum_invalid_energy'],
        candidates=len(rows),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);a=p.parse_args();run(a.source,a.face_proof,a.output,seconds=a.seconds)
