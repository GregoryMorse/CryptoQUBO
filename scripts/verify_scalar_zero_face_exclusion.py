"""Exact exclusion of ONE retained-zero scalar line, not other QUBO charts.

One valid alias becomes negative above t=A. A complete independent scalar
enumeration proves that another affected fiber has no zero for0<t<=A.
An old zero with D>0 excludes t<0. Constant shifts or other kernel directions
are outside this fixed retained-zero line and are NOT excluded.
"""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_streaming_fixed_leaf import atomic_json


def integer_energy(q,word,n):
    bits=tuple(word>>i&1 for i in range(n))
    return q[-1]+sum(c*x for c,x in zip(q[:n],bits))+sum(c*bits[i]*bits[j] for c,(i,j) in zip(q[n:-1],combinations(range(n),2)))


def positive_on_open_interval(e,d,bound):
    if e<0 or bound<=0:return False
    if d>0:return True
    if not d:return e>0
    return bound.denominator*e+bound.numerator*d>0


def run(source,face_proof,direction,crossings,output):
    saved=json.loads(source.read_text());face=json.loads(face_proof.read_text());d=json.loads(direction.read_text());trace=json.loads(crossings.read_text())
    if face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different source polynomial')
    base=audited_active_core(saved['shared_leaf']);n=base['width'];m=base['modulus'];H=m//8
    if tuple(base['selected'])!=tuple(face['zero_face']['selected_zero_words']):raise ValueError('source zero chart mismatch')
    q=tuple(base['seed']);delta=tuple(d['native_quadratic_direction']['coefficients'])
    rows=[r for r in trace['records'] if r['first_crossing'] is not None]
    upper=min(rows,key=lambda r:Fraction(*r['first_crossing']));missing=max(rows,key=lambda r:Fraction(*r['first_crossing']))
    word=upper['new_word'];e=integer_energy(q,word,n);dd=integer_energy(delta,word,n)
    def residues(w):return tuple((base[side+'_offset']+sum(c*(w>>i&1) for i,c in enumerate(base[side+'_weights'])))%m for side in ('left','right'))
    x,y=residues(word)
    if x*y%m!=1 or e<0 or dd>=0:raise ValueError('upper-bound witness is not a descending valid alias')
    bound=Fraction(e,-dd)
    if bound<=0:raise ValueError('positive scalar bound required')
    right=tuple(i for i,w in enumerate(base['right_weights']) if w)
    prefixes=[(base['right_offset']+sum(base['right_weights'][i]*(z>>j&1) for j,i in enumerate(right)))%H for z in range(1<<len(right))]
    if len(set(prefixes))!=len(prefixes) or set(prefixes)!=set(range(1,H,2)):raise ValueError('canonical right-prefix decoder is not bijective')
    axes=tuple(i for i,w in enumerate(base['right_weights']) if not w)
    if len(axes)>18:raise ValueError('finite complete scalar fiber bound exceeded')
    fixed=missing['original_word']&~sum(1<<i for i in axes);constant=base['left_offset']+sum(c*(fixed>>i&1) for i,c in enumerate(base['left_weights']))
    yy=residues(fixed)[1];count=0;minimum=None;minimum_scaled=None
    for z in range(1<<len(axes)):
        w=fixed;xx=constant
        for j,i in enumerate(axes):
            if z>>j&1:w|=1<<i;xx+=base['left_weights'][i]
        if (xx%m)*yy%m!=1:continue
        count+=1;ee=integer_energy(q,w,n);change=integer_energy(delta,w,n)
        if not positive_on_open_interval(ee,change,bound):raise ValueError('a valid alias can reach zero before the alleged obstruction')
        value=bound.denominator*ee+bound.numerator*change
        minimum_scaled=value if minimum_scaled is None else min(minimum_scaled,value)
        if change<0:
            r=Fraction(ee,-change);minimum=r if minimum is None else min(minimum,r)
    old=missing['original_word'];old_e=integer_energy(q,old,n);old_d=integer_energy(delta,old,n)
    if not count or old_e or old_d<=0:raise ValueError('negative-t retained-zero witness failed')
    result=dict(format='cryptoqubo.exact-retained-zero-scalar-line-exclusion.v1',status='exactly_excluded_ONLY_this_normalized_retained_zero_line',
        upper_bound=dict(word=word,old_energy=e,direction_energy=dd,t=[bound.numerator,bound.denominator]),
        missing_prefix=yy%H,complete_left_assignments=1<<len(axes),valid_aliases_checked=count,
        first_missing_fiber_crossing=None if minimum is None else [minimum.numerator,minimum.denominator],
        strictly_positive_scaled_energy_at_upper_bound=minimum_scaled,
        negative_t_witness=dict(word=old,old_energy=old_e,direction_energy=old_d),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        constant_shifts_other_kernel_directions_and_other_alias_charts_NOT_excluded=True)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--direction',type=Path,required=True)
    p.add_argument('--crossings',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.crossings,a.output)
