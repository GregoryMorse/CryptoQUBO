#!/usr/bin/env python3
"""Free one/two state coordinates around a revalidated affine product chart.

Full residue interfaces admit a Boolean gauge taking both affine offsets to
zero, without adding coordinates. A partial real point is ONLY a priority
seed; independent exact integer certification still gates every SAT result.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import side_residues,atomic_json
from scripts.search_lifted_square_energy_descent import state_table,search
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def complement_coefficients(coefficients,width,mask):
    """Exact polynomial substitution x_i=b_i+(1-2b_i)z_i; aux-free order."""
    if len(coefficients) != width*(width+1)//2+1 or not 0 <= mask < 1 << width:
        raise ValueError('coefficient count or complement mask mismatch')
    fixed = tuple(mask >> i & 1 for i in range(width))
    signs = tuple(1-2*value for value in fixed)
    singles = list(coefficients[:width])
    constant = coefficients[-1]+sum(value*bit for value,bit in zip(singles,fixed))
    pairs = []
    cursor = width
    for first in range(width):
        for second in range(first+1,width):
            value = coefficients[cursor]
            cursor += 1
            constant += value*fixed[first]*fixed[second]
            singles[first] += value*fixed[second]
            singles[second] += value*fixed[first]
            pairs.append(value*signs[first]*signs[second])
    return tuple(value*sign for value,sign in zip(singles,signs))+tuple(pairs)+(constant,)


def zero_interface_gauge(p,left,right,lo,ro,coefficients):
    """Enumerate ONLY words representing zero, not arbitrary gauge masks."""
    sides = [np.flatnonzero((side_residues(basis,p)+offset) % p == 0)
             for basis,offset in ((left,lo),(right,ro))]
    if not all(len(words) for words in sides):
        raise ValueError('unit-only affine interfaces may not admit a zero-offset gauge')
    width = len(left)+len(right)
    if width > 16:
        raise ValueError('zero-interface gauge probe is limited to sixteen coordinates')
    choices = []
    for first in sides[0]:
        for second in sides[1]:
            mask = int(first) | int(second) << len(left)
            q = complement_coefficients(coefficients,width,mask)
            choices.append(((max(map(abs,q)),sum(map(abs,q)),mask),q))
    score,q = min(choices,key=lambda item:item[0])
    mask = score[-1]
    bases = tuple(tuple((-value if mask >> (start+i) & 1 else value) % p or p
                        for i,value in enumerate(basis))
                  for start,basis in ((0,left),(len(left),right)))
    return bases[0],bases[1],q,mask


def source_point(payload):
    if payload.get('status') == 'sat':
        source = min(certificate_records(payload),key=lambda c:c['max_abs_coefficient'])
        if source.get('auxiliary_bits',0) or source.get('mode','product') != 'product':
            raise ValueError('aux-free product source required')
        if source.get('left_offset',0) or source.get('right_offset',0):
            verify_affine_leaf(source)
        else:
            verified_streaming_entry(source)
        return (source['modulus'],source['target'],source['left_basis'],source['right_basis'],
                source.get('left_offset',0),source.get('right_offset',0),source['coefficients'])
    if payload.get('mode') != 'product':
        raise ValueError('partial source must explicitly name product mode')
    candidates = [(row,row.get('best_lift_point')) for row in payload.get('records',())]
    candidates = [(row,point) for row,point in candidates if point]
    row,point = min(candidates,key=lambda item:-item[1]['approximately_zero_fibers'])
    if point.get('auxiliary_bits',0):
        raise ValueError('the retained source must be aux-free')
    return (payload['modulus'],1,row['input_basis'],row['output_basis'],
            row.get('left_offset',0),row.get('right_offset',0),point['continuous_coefficients'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--auxiliary-bits',type=int,choices=(0,1,2),default=1)
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--zero-field',action='store_true',help='restricted zero-Ising-field family in original/state cache order')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.max_seconds <= 0 or not np.isfinite(args.max_seconds) or args.threads < 1:
        parser.error('finite positive budgets required')
    p,target,left,right,lo,ro,q = source_point(json.loads(args.input.read_text()))
    bits,original_matrix,margins,groups = state_table(p,left,right,0,'product',target,
        left_offset=lo,right_offset=ro)
    values = np.asarray(q,dtype=float)
    if (values.shape != (original_matrix.shape[1],) or not np.all(np.isfinite(values))
        or np.max(np.abs(values)) > 10**6 or np.any(original_matrix @ values < margins-1e-7)):
        raise ValueError('source point failed independent full-cube real separation')
    left,right,gauged,mask = zero_interface_gauge(p,left,right,lo,ro,q)
    original = len(left)+len(right)
    bits,matrix,margins,groups = state_table(p,left,right,args.auxiliary_bits,'product',target)
    seed_energy = np.asarray(gauged[:-1]) @ matrix[:,:len(gauged)-1].T+gauged[-1]
    if np.any(seed_energy < margins-1e-7):
        raise AssertionError('zero-offset gauge or state padding changed source feasibility')
    padded = [*gauged[:-1],*([0]*(matrix.shape[1]-len(gauged))),gauged[-1]]
    from scripts.probe_balanced_prime_power_leaves import zero_field_equalities
    extra = zero_field_equalities(original+args.auxiliary_bits,original) if args.zero_field else None
    report = dict(format='cryptoqubo.compact-square-probe.v1',mode='product',modulus=p,target=target,
        source=str(args.input),status='running',exhaustive=False,
        scope='zero-offset Boolean gauge plus one/two free state coordinates; partial inputs are priorities only',
        source_affine_offsets=[lo,ro],source_complement_mask=mask,records=[],certificates=[],
        zero_field_restricted=args.zero_field)
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=args.auxiliary_bits)
    report['records'].append(record)
    def update(point,history,certificates):
        record.update(best_lift_point=point,history=history,iterations=len(history))
        report['certificates'] = certificates
        atomic_json(args.output,report)
    diagnostic,certificates = search(p,left,right,args.auxiliary_bits,matrix,margins,groups,
        seed_energy,timeout=args.max_seconds,threads=args.threads,seed=args.seed,
        integer_seconds=8,update=update,mode='product',target=target,seed_coefficients=padded,
        extra_equalities=extra)
    record.update(diagnostic)
    report.update(status=diagnostic['status'],certificates=certificates)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
