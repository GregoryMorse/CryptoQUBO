"""Try a solver-free scalar pivot of the actual8192 collective zero face.

Enumerate only left-only aliases for the affected signed-binary prefixes.
The first valid-alias crossings must coincide to restore all lost fibers on
this ONE line. A candidate still needs a complete exact Boolean-cube audit.
Failure of the line is not failure of the collective face or other radices.
"""
from fractions import Fraction
from math import gcd
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.verify_positive_zero_face_release import verify


def right_prefix_axes(case):
    n=case['width'];m=case['modulus'];H=m//8
    axes=tuple(i for i,w in enumerate(case['right_weights']) if w)
    if not H or len(axes)>12:raise ValueError('bounded dyadic prefix decoder required')
    labels=[(case['right_offset']+sum(case['right_weights'][i]*(w>>j&1) for j,i in enumerate(axes)))%H
        for w in range(1<<len(axes))]
    if len(set(labels))!=len(labels) or set(labels)!=set(range(1,H,2)):
        raise ValueError('right active digits do not encode each odd prefix exactly once')
    if any(not a and not b for a,b in zip(case['left_weights'],case['right_weights'])):
        raise ValueError('an uncounted semantic auxiliary coordinate is forbidden')
    return axes


def fiber_aliases(case,representative,*,variable_axes=None):
    n=case['width'];m=case['modulus'];axes=tuple(i for i,w in enumerate(case['right_weights']) if not w) if variable_axes is None else tuple(variable_axes)
    if (len(set(axes))!=len(axes) or any(type(i) is not int or not 0<=i<n or case['right_weights'][i] for i in axes)):
        raise ValueError('distinct existing left-only variable axes required')
    if not 1<=n<=25 or len(axes)>18 or type(representative) is not int or not 0<=representative<1<<n:
        raise ValueError('bounded exact left-only fiber enumeration required')
    mask=sum(1<<i for i in axes);fixed=representative&(((1<<n)-1)^mask)
    digits=np.arange(1<<len(axes),dtype=np.uint64);words=np.full(len(digits),fixed,dtype=np.uint64)
    for j,i in enumerate(axes):words|=((digits>>j)&1)<<i
    x=np.full(len(words),case['left_offset'],dtype=np.int64)
    for i,c in enumerate(case['left_weights']):
        if c:x+=c*((words>>i)&1).astype(np.int64)
    y=(case['right_offset']+sum(c*(fixed>>i&1) for i,c in enumerate(case['right_weights'])))%m
    return words[((x%m)*y)%m==1],y


def first_crossing(energies,direction,words):
    if len(energies)!=len(direction) or len(energies)!=len(words):raise ValueError('aligned exact fiber arrays required')
    best=None;witness=None;count=0
    for e,d,w in zip(energies,direction,words):
        if int(e)!=e or int(d)!=d or e<0:raise ValueError('exact nonnegative source fiber energies required')
        if d>=0:continue
        count+=1;ratio=Fraction(int(e),-int(d))
        if best is None or ratio<best or ratio==best and int(w)<witness:best=ratio;witness=int(w)
    return best,witness,count


def integer_line_point(old,direction,crossing):
    if len(old)!=len(direction) or crossing<=0 or any(type(v) is not int for v in (*old,*direction)):
        raise ValueError('exact integer vectors and a positive rational crossing required')
    q=tuple(crossing.denominator*a+crossing.numerator*b for a,b in zip(old,direction));divisor=gcd(*q)
    if not divisor:raise ValueError('scalar pivot produced a zero polynomial')
    return tuple(v//divisor for v in q)


def run(source,face_proof,direction_path,output,*,seconds=90):
    if not 5<=seconds<=120:raise ValueError('finite exact line-pivot budget required')
    started=time.monotonic();deadline=started+seconds
    saved=json.loads(source.read_text());proof=json.loads(face_proof.read_text());direction=json.loads(direction_path.read_text())
    checked=verify(direction,proof)
    if proof['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different frozen dyadic source')
    base=audited_active_core(saved['shared_leaf'],deadline=deadline)
    if (tuple(base['selected'])!=tuple(proof['zero_face']['selected_zero_words']) or base['width']!=25
            or base['active_source_axes']!=tuple(range(25))):raise ValueError('different complete source zero chart')
    right_prefix_axes(base);n=base['width'];mask=(1<<n)-1
    q=tuple(base['seed']);d=tuple(direction['native_quadratic_direction']['coefficients'])
    if len(q)!=len(d) or max(sum(map(abs,q)),sum(map(abs,d)))>=1<<50:raise ValueError('safe exact energy-height guard reached')
    affected=tuple(w for a in direction['released_antipodal_pair_words'] for w in (a,mask^a))
    records=[];report=dict(format='cryptoqubo.positive-zero-face-scalar-pivot.v1',source=source.as_posix(),
        face_proof=face_proof.as_posix(),direction_source=direction_path.as_posix(),
        status='enumerating_affected_fibers',records=records,old_chart_direction_check=checked,
        physical_ports=42,auxiliaries=0,public_catalog_mutated=False,
        failure_is_ONLY_this_scalar_line_NOT_general_face_or_leaf_infeasibility=True)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();crossings=[]
    for representative in affected:
        if time.monotonic()+.1>=deadline:report['status']='deadline';save();return report
        aliases,y=fiber_aliases(base,representative);best=None;witness=None;negative=0
        for start in range(0,len(aliases),4096):
            words=aliases[start:start+4096];_,F=features(words,n);F=F.astype(np.int64)
            ratio,word,count=first_crossing(F@np.asarray(q,dtype=np.int64),F@np.asarray(d,dtype=np.int64),words)
            negative+=count
            if ratio is not None and (best is None or ratio<best or ratio==best and word<witness):best=ratio;witness=word
        records.append(dict(original_word=representative,y=y,prefix=y%(base['modulus']//8),
            valid_aliases=len(aliases),negative_direction_aliases=negative,
            first_crossing=None if best is None else [best.numerator,best.denominator],new_word=witness))
        crossings.append(best);save()
    if any(v is None for v in crossings):report['status']='no_forward_alias_in_some_affected_fibers';save();return report
    if min(crossings)!=max(crossings):report['status']='first_alias_crossings_do_not_coincide';save();return report
    crossing=crossings[0]
    if crossing<=0:report['status']='source_zero_moves_negative_immediately';save();return report
    candidate=integer_line_point(q,d,crossing)
    if max(map(abs,candidate))>10000:report['status']='unhelpful_coefficient_height';save();return report
    report.update(status='pending_complete_integer_cube_audit',crossing=[crossing.numerator,crossing.denominator],
        candidate_core_coefficients=candidate);save()
    bad,audit=HalfCubeOracle(base).scan(candidate,exact=True,deadline=deadline);report['candidate_core_audit']=audit
    if bad is None:report['status']='candidate_audit_deadline';save();return report
    if bad or audit['status']!='verified':report['status']='scalar_candidate_failed_complete_cube';save();return report
    from scripts.polish_projected_six_star_core import export_audited_core
    from sat_qubo.shared_inverse_leaf import metrics
    leaf,physical=export_audited_core(base,candidate,audit);L=physical['left_basis'];R=physical['right_basis']
    mm=metrics(dict(variables=len(L)+len(R),coefficients=physical['coefficients'],
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    report.update(status='verified_finite_scalar_pivot',shared_leaf=leaf,disjoint_leaf=physical,metrics=mm,
        source_cell=saved['normalized_source_cell'],best_core_coefficients=candidate,
        uniform_compiler_NOT_claimed=True);save();print(dict(status=report['status'],**mm),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--direction',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.output,seconds=a.seconds)
