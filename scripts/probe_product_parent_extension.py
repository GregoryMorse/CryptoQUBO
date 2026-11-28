#!/usr/bin/env python3
"""Same-width positive-radix parent extensions, feasibility before polishing.

Only an independently verified catalog parent supplies Boolean priorities.
Its coefficients are never treated as a separator at the new modulus. Both
interfaces must cover ALL residues. Dense features are explicitly capped at
twenty variables and stored as bytes, not a full floating-point cube.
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
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.search_lifted_square_energy_descent import state_table,search
from scripts.probe_balanced_prime_power_leaves import zero_field_equalities


def extend_last_port(parent_basis,parent_modulus,modulus):
    if modulus <= parent_modulus or sum(parent_basis) != parent_modulus:
        raise ValueError('a positive, zero-sum parent radix and larger modulus are required')
    if not parent_basis or any(weight <= 0 for weight in parent_basis):
        raise ValueError('positive nonempty parent radix required')
    child = (*parent_basis[:-1],parent_basis[-1]+modulus-parent_modulus)
    if set(map(int,side_residues(child,modulus))) != set(range(modulus)):
        raise ValueError('same-width extension misses residues; no separator solve is justified')
    return child


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent_modulus',type=int)
    parser.add_argument('modulus',type=int)
    parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--zero-field',action='store_true')
    parser.add_argument('--separation-batch',type=int,choices=(256,1024,2048,4096),default=None)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.modulus > 128 or not np.isfinite(args.max_seconds) or args.max_seconds <= 0 or args.threads < 1:
        parser.error('modulus <=128 and finite positive resource budgets required')
    entry = load_modular_cache(args.cache)[(args.parent_modulus,1,False)]
    if entry[7]:
        raise ValueError('this parent lane is aux-free')
    source = dict(status='sat',mode='product',modulus=args.parent_modulus,target=1,
        left_basis=entry[2],right_basis=entry[3],auxiliary_bits=0,coefficients=entry[6])
    verified_streaming_entry(source)
    left = extend_last_port(source['left_basis'],args.parent_modulus,args.modulus)
    right = extend_last_port(source['right_basis'],args.parent_modulus,args.modulus)
    if len(left)+len(right) > 20:
        raise ValueError('explicit twenty-variable dense limit exceeded')
    batch = args.separation_batch or (256 if len(left)+len(right) > 18 else 1024)
    bits,matrix,margins,groups = state_table(args.modulus,left,right,0,'product',1,
        maximum_total_variables=20)
    seed_energy = matrix @ np.asarray(source['coefficients'],dtype=np.int64)
    report = dict(format='cryptoqubo.compact-square-probe.v1',mode='product',modulus=args.modulus,
        target=1,parent_modulus=args.parent_modulus,parent_priority_only=True,
        status='running',exhaustive=False,certificates=[],records=[],
        zero_field_restricted=args.zero_field,maximum_total_variables=20,
        feature_dtype=str(matrix.dtype),feature_bytes=int(matrix.nbytes),
        separation_batch=batch,
        scope='one coverage-verified same-width parent extension; separator re-solved at child')
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=0)
    report['records'].append(record)
    def update(point,history,certificates):
        record.update(best_lift_point=point,history=history,iterations=len(history))
        report['certificates'] = certificates
        atomic_json(args.output,report)
    extra = zero_field_equalities(len(left)+len(right)) if args.zero_field else None
    diagnostic,certificates = search(args.modulus,left,right,0,matrix,margins,groups,seed_energy,
        timeout=args.max_seconds,threads=args.threads,seed=args.seed,integer_seconds=8,
        update=update,mode='product',target=1,extra_equalities=extra,separation_batch=batch)
    record.update(diagnostic)
    report.update(status=diagnostic['status'],certificates=certificates)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
