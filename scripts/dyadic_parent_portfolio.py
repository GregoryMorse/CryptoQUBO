"""Verified equal-size parent portfolio, with exact lift-safe gauge pruning.

Canonicalize signed binary input literals and the four non-input coordinates,
including exchange of the two equal-weight newest outputs. Prune only when
the complete polynomial AND both affine decoders coincide after these exact
Boolean relabelings. Check on ALL decoded-valid representatives that the
next modular carry changes by an affine Boolean phase. This is a finite
family audit, not a proof that its parents or child variable counts are optimal.
"""
from __future__ import annotations
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,binary_unit_decoder_ports,restrict_coefficients,verify_shared_leaf,metrics
from scripts.derive_dyadic_contextual_gate_lift import run as derive
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.probe_dyadic_joint_orbit_lift import geometry
from scripts.probe_dyadic_one_state_chart_lift import run as scan
from scripts.polish_streaming_fixed_leaf import atomic_json


def descriptor(leaf,aliases):
    n=leaf['variables'];m=leaf['modulus']
    result=[tuple(restrict_coefficients(leaf['coefficients'],aliases,n))]
    for side in ('left','right'):
        offset=int(leaf[side+'_offset']);weights=[0]*n
        for i,(j,b,s) in enumerate(aliases):
            offset+=int(leaf[side+'_weights'][i])*b
            weights[j]+=int(leaf[side+'_weights'][i])*s
        result.extend((offset%m,tuple(w%m for w in weights)))
    return tuple(result)


def canonical_description(leaf):
    if leaf['modulus']!=512 or leaf['variables']!=12:raise ValueError('finite512/12-bit family required')
    ports=binary_unit_decoder_ports(leaf,'right')
    negative=sum(1<<i for j,i,minus in ports if minus)
    pure=tuple(i for i,w in enumerate(leaf['right_weights']) if not w)
    if pure!=(7,8,9,10):raise ValueError('unexpected four non-input coordinates')
    if (leaf['left_weights'][9],leaf['right_weights'][9])!=(leaf['left_weights'][10],leaf['right_weights'][10]):
        raise ValueError('new-output exchange is not decoder-preserving')
    best=None
    for flips in itertools.product((0,1),repeat=len(pure)):
        mask=negative|sum(b<<i for i,b in zip(pure,flips))
        for exchange in (False,True):
            aliases=tuple((10 if exchange and i==9 else 9 if exchange and i==10 else i,
                           (mask>>i)&1,1-2*((mask>>i)&1)) for i in range(12))
            key=descriptor(leaf,aliases)
            if best is None or key<best[0]:best=(key,aliases)
    return best


def canonical_leaf(leaf,key):
    return dict(modulus=512,target=1,variables=12,auxiliary_bits=0,
        coefficients=key[0],left_offset=key[1],left_weights=key[2],right_offset=key[3],right_weights=key[4])


def verify_lift_safe_equivalence(leaf,key,aliases):
    """Exact carry-phase closure on the full semantic domain, not old zeros."""
    canonical=canonical_leaf(leaf,key);audit=verify_shared_leaf(canonical)
    source=geometry(leaf,0);target=geometry(canonical,0)
    old_words=np.zeros(len(target['words']),dtype=np.uint64)
    for i,(j,b,s) in enumerate(aliases):
        old_words|=((((target['words'] >> np.uint64(j)) & 1) ^ np.uint64(b)) << np.uint64(i))
    locations=np.searchsorted(source['words'],old_words)
    if np.any(locations>=len(source['words'])) or not np.array_equal(source['words'][locations],old_words):
        raise AssertionError('canonical map is not a full semantic bijection')
    if len(np.unique(old_words))!=len(source['words']):raise AssertionError('canonical semantic map is not onto')
    carry_difference=_column((source['carry'][locations]^target['carry']).astype(np.int8))
    span=BinarySpan(tuple(_column(target['phase_matrix'][:,i]) for i in range(13)))
    remainder,mask=span.reduce(carry_difference)
    if remainder:raise AssertionError('old gauge does not preserve the complete affine child-lift family')
    phase=tuple((mask>>i)&1 for i in range(13))
    if not np.array_equal((target['phase_matrix'].astype(np.int64) @ np.asarray(phase))%2,
                          source['carry'][locations]^target['carry']):
        raise AssertionError('exported affine carry-equivalence witness is invalid')
    return dict(full_semantic_words=len(target['words']),full_semantic_bijection_verified=True,
        canonical_unit_pairs=audit['unit_pairs'],affine_child_carry_difference_phase=phase,
        coefficientwise_polynomial_and_decoders_equal=True)


def build(output):
    raw=output.with_name(output.stem+'_raw.json');best=output.with_name(output.stem+'_best.json')
    derive(compile_shared_inverse_leaf(256),best,seconds=120,portfolio_output=raw)
    data=json.loads(raw.read_text())
    if not data['all_matching_pairs_scored']:raise ValueError('complete finite parent family required')
    classes={};keys={};entries=[]
    for item in data['entries']:
        leaf=item['certificate'];verify_shared_leaf(leaf);key,aliases=canonical_description(leaf)
        proof=verify_lift_safe_equivalence(leaf,key,aliases)
        identifier=hashlib.sha256(json.dumps(key,separators=(',',':')).encode()).hexdigest()[:20]
        if identifier in keys and keys[identifier]!=key:raise AssertionError('truncated ID collision')
        keys[identifier]=key
        row=dict(item,canonical_class_id=identifier,canonical_aliases=aliases,canonical_equivalence=proof)
        entries.append(row);classes.setdefault(identifier,[]).append(row)
    representatives=[]
    rank=lambda item:(metrics(item['certificate'])['maxQ'],metrics(item['certificate'])['nnz'],metrics(item['certificate'])['L1'],item['id'])
    for identifier,items in sorted(classes.items()):
        selected=min(items,key=rank)
        representatives.append(dict(class_id=identifier,raw_realizations=len(items),representative_id=selected['id'],certificate=selected['certificate']))
    report=dict(format='cryptoqubo.lift-safe-parent-portfolio.v1',modulus=512,physical_variables=12,
        raw_realizations=len(entries),distinct_lift_safe_gauge_classes=len(classes),
        entries=entries,representatives=representatives,all_matching_pairs_scored=True,
        all_source_cubes_and_decoder_interfaces_verified=True,all_child_affine_phase_equivalences_verified=True,
        public_catalog_mutated=False,global_minimality_proved=False,uniform_linear_recurrence_proved=False,
        scope='fixed256-parent two-cell AND2/Maj3 family; exact old gauge and repeated-output exchange only')
    atomic_json(output,report)
    # This is a generated data companion, not a hand-maintained prose file.
    lines=[f"512 parent portfolio: {len(entries)} physical realizations; {len(classes)} exactly lift-equivalent gauge classes; all12physical bits, aux0.",
           'Scope: finite two-cell family from the current256 parent; not all possible radices or a global minimum proof.']
    for row in representatives:
        leaf=row['certificate'];mm=metrics(leaf)
        lines.append(f"class={row['class_id']} members={row['raw_realizations']} id={row['representative_id']} vars=12 maxQ={mm['maxQ']} nnz={mm['nnz']} L1={mm['L1']} Loff={leaf['left_offset']} L={tuple(leaf['left_weights'])} Roff={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    output.with_suffix('.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(dict(raw_realizations=len(entries),distinct_lift_safe_classes=len(classes),portfolio=str(output)),flush=True)
    return report


def scan_entry(portfolio,index,output,seconds=110):
    data=json.loads(portfolio.read_text())
    if data['format']!='cryptoqubo.lift-safe-parent-portfolio.v1':raise ValueError('verified portfolio required')
    row=data['representatives'][index];leaf=row['certificate']
    verify_shared_leaf(leaf)
    report=scan(leaf,output,seconds=seconds,maximum_phases=4096)
    report.update(parent_portfolio_class_id=row['class_id'],parent_portfolio_representative_id=row['representative_id'],
        raw_parent_realizations_covered_by_exact_gauge_equivalence=row['raw_realizations'],
        parent_portfolio_sha256=hashlib.sha256(portfolio.read_bytes()).hexdigest(),
        mathematical_scope_is_finite_parent_family=True)
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path,required=True);parser.add_argument('--build',action='store_true')
    parser.add_argument('--index',type=int);parser.add_argument('--output',type=Path);parser.add_argument('--seconds',type=float,default=110)
    args=parser.parse_args()
    if args.build:build(args.portfolio)
    elif args.index is None or args.output is None:parser.error('scan requires --index and --output')
    else:scan_entry(args.portfolio,args.index,args.output,args.seconds)
