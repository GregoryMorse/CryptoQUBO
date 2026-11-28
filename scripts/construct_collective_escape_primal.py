"""Solver-free sound partial primal for the exact8192 common release mode.

Find the smallest nonnegative INTEGER lambda for which lambda*Eold+D has
valid energies>=0 and invalid energies>=16 on the COMPLETE native cube.
Dividing by16 gives common released-old energy1 and invalid gap>=1.
This is a partial primal, not a modular leaf until all unit prefixes return.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.verify_positive_zero_face_release import verify
from scripts.verify_scalar_zero_face_exclusion import integer_energy
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.audit_joint_collective_incumbent import prefix_coverage


def minimum_multiplier_arrays(energy,direction,bounds,margin):
    e=np.asarray(energy,dtype=np.int64);d=np.asarray(direction,dtype=np.int64);h=np.asarray(bounds,dtype=np.int64)
    if e.shape!=d.shape or e.shape!=h.shape or margin<1 or np.any(e<h) or np.any((h!=0)&(h!=1)):
        raise ValueError('aligned sound integer source energies and binary bounds required')
    if np.any((e==0)&(d<margin*h)):raise ValueError('direction is negative at a source zero')
    positive=e>0;requirements=np.zeros(e.shape,dtype=np.int64)
    requirements[positive]=-np.floor_divide(d[positive]-margin*h[positive],e[positive])
    index=int(np.argmax(requirements));return max(0,int(requirements.flat[index])),index


def half_terms(checker,q):
    n=checker.a+checker.b;a=checker.a;left={};right={};cross=np.zeros((a,checker.b),dtype=np.int64)
    for (i,j),value in zip(combinations(range(n),2),q[n:-1]):
        if j<a:left[i,j]=value
        elif i>=a:right[i-a,j-a]=value
        else:cross[i,j-a]=value
    ql=np.asarray([*q[:a],*(left.get(ij,0) for ij in combinations(range(a),2)),q[-1]],dtype=np.int64)
    qr=np.asarray([*q[a:n],*(right.get(ij,0) for ij in combinations(range(checker.b),2)),0],dtype=np.int64)
    return checker.lf@ql,checker.rf@qr,checker.lb@cross


def minimum_cube_multiplier(case,old,direction,*,margin=16,deadline=None):
    if any(type(v) is not int for v in (*old,*direction)) or max(sum(map(abs,old)),sum(map(abs,direction)))>=1<<45:
        raise ValueError('safe exact coefficient-height guard required')
    checker=HalfCubeOracle(case);el,er,ec=half_terms(checker,old);dl,dr,dc=half_terms(checker,direction)
    multiplier=0;binding=None;visited=0;m=case['modulus']
    for start in range(0,len(checker.rb),checker.batch):
        if deadline is not None and time.monotonic()>=deadline:raise TimeoutError('exact domination pass incomplete')
        stop=min(start+checker.batch,len(checker.rb));bits=checker.rb[start:stop]
        E=el[:,None]+er[None,start:stop]+ec@bits.T;D=dl[:,None]+dr[None,start:stop]+dc@bits.T
        x=(case['left_offset']+checker.lL[:,None]+checker.rL[None,start:stop])%m
        y=(case['right_offset']+checker.lR[:,None]+checker.rR[None,start:stop])%m;h=(x*y%m!=1).astype(np.int64)
        needed,index=minimum_multiplier_arrays(E,D,h,margin)
        if needed>multiplier:
            i,j=np.unravel_index(index,E.shape);word=int(i)+((start+int(j))<<checker.a)
            binding=dict(word=word,old_energy=int(E[i,j]),direction_energy=int(D[i,j]),invalid_bound=int(h[i,j]))
            multiplier=needed
        visited+=E.size
    return dict(multiplier=multiplier,binding_word=binding,assignments=visited,invalid_numerator_margin=margin,
        minimum_NONNEGATIVE_INTEGER_multiplier_for_THIS_line=True)


def run(source,face_proof,direction_path,mode_proof,output,*,seconds=60):
    if not 10<=seconds<=90:raise ValueError('finite exact partial-primal construction required')
    started=time.monotonic();deadline=started+seconds;source_data=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    direction=json.loads(direction_path.read_text());mode=json.loads(mode_proof.read_text());verify(direction,face)
    if face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different frozen source')
    case=audited_active_core(source_data['shared_leaf'],deadline=deadline);old=tuple(case['seed'])
    delta=tuple(direction['native_quadratic_direction']['coefficients']);released=mode['released_words'];margin=16
    _,F=features(released,case['width'])
    if list(map(int,F.astype(np.int64)@np.asarray(delta,dtype=np.int64)))!=[margin]*16:
        raise ValueError('different common release direction')
    trace=minimum_cube_multiplier(case,old,delta,margin=margin,deadline=deadline);factor=trace['multiplier']
    if factor>4096:raise ValueError('unhelpful domination multiplier exceeds finite guard')
    numerator=tuple(factor*a+b for a,b in zip(old,delta));report=dict(format='cryptoqubo.exact-partial-escape-primal.v1',
        status='pending_exact_cube_audit',source_face_sha256=hashlib.sha256(face_proof.read_bytes()).hexdigest(),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source=source.as_posix(),direction=direction_path.as_posix(),
        numerator_coefficients=numerator,denominator=margin,domination=trace,
        complete_leaf_NOT_claimed=True,public_catalog_mutated=False)
    atomic_json(output,report);bad,audit=HalfCubeOracle(case).scan(numerator,exact=True,deadline=deadline)
    if bad is None or bad or audit['status']!='verified' or audit['minimum_invalid_energy']<margin:
        raise ValueError('complete integer source/direction domination audit failed or expired')
    kept=sorted(set(case['selected'])-set(released));_,K=features(kept,case['width'])
    if np.any(K.astype(np.int64)@np.asarray(numerator,dtype=np.int64)):
        raise ValueError('a retained zero was lost')
    if [integer_energy(numerator,w,case['width']) for w in released]!=[margin]*16:raise ValueError('release normalization failed')
    witness=trace['binding_word']
    if factor and (witness is None or (factor-1)*witness['old_energy']+witness['direction_energy']>=margin*witness['invalid_bound']):
        raise ValueError('integer multiplier minimality witness failed')
    shift=copy_objective_shift(case);peak=max(abs(a+margin*int(b)) for a,b in zip(numerator,shift))
    report.update(status='verified_partial_escape_primal_NOT_complete_leaf',exact_numerator_cube_audit=audit,
        retained_zero_words=kept,released_words=released,normalized_released_energy=[1,1],
        normalized_assembled_maxQ=[peak,margin],actual_prefix_coverage=prefix_coverage(case,audit['all_zero_words']),
        seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(status=report['status'],factor=factor,normalized_maxQ=peak/margin,
        prefix_coverage=report['actual_prefix_coverage']['covered'],seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','mode-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);a=p.parse_args();run(a.source,a.face_proof,a.direction,a.mode_proof,a.output,seconds=a.seconds)
