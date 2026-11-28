#!/usr/bin/env python3
"""Balanced digit radix probes; a radix compiler, not a separator theorem.

Each odd-base digit uses a minimum-width exact interval cover, centered by
sign changes. Radix sums vanish and Boolean complement implements negation.
Base-three inverse constraints at widths one/two have explicit maxQ2 formulas;
Widths three/four also have explicit eleven-/nineteen-cell formulas.
Higher widths use feasibility-first LP descent, optionally at zero Ising field.
Only fully verified integer separators become certificates.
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

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_lifted_square_energy_descent import state_table,search,verified_leaf_candidate,inherited_state_energies
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry


def balanced_digit_weights(base):
    if base < 3 or base % 2 == 0:
        raise ValueError('balanced digits require an odd base at least three')
    remaining = base-1
    positive = []
    digit = 1
    while remaining:
        weight = min(digit,remaining)
        positive.append(weight)
        remaining -= weight
        digit <<= 1
    center = (base-1)//2
    mask = next(word for word in range(1 << len(positive))
        if sum(weight for bit,weight in enumerate(positive) if word >> bit & 1) == center)
    return tuple(-weight if mask >> bit & 1 else weight for bit,weight in enumerate(positive))


def balanced_prime_power_basis(base,exponent):
    if exponent < 1:
        raise ValueError('positive exponent required')
    p = base**exponent
    weights = balanced_digit_weights(base)
    return tuple(weight*base**digit % p for digit in range(exponent) for weight in weights)


def balanced_interval_extension(base,exponent,modulus):
    """Exact full interval cover from a balanced parent and two/three ports.

    A parent covers q consecutive integers centered at zero. For 2q<=n<=4q,
    adding -q and n-2q yields four overlapping/adjacent translates whose union
    is exactly n consecutive integers. For q<=n<2q it instead covers 4q-n
    consecutive integers, still enough for every residue. If 4q<n<=6q,
    a third port d=n-4q fills the gap between the two pairs of blocks. The
    resulting consecutive interval contains 2n-4q integers, at least n.
    This proves decoder coverage only, NOT quadratic separability.
    """
    q = base**exponent
    if exponent < 1 or not q <= modulus <= 6*q:
        raise ValueError('interval extension requires a positive parent width and q <= n <= 6q')
    weights = balanced_digit_weights(base)
    prefix = tuple(weight*base**digit % modulus for digit in range(exponent) for weight in weights)
    ports = ((-q) % modulus,(modulus-2*q) % modulus)
    if modulus > 4*q:
        ports += (modulus-4*q,)
    return prefix+ports


def negation_offset(basis,modulus):
    """The affine offset making all-bit complement decode -x at odd n."""
    if modulus < 3 or modulus % 2 == 0:
        raise ValueError('negation centering requires an odd modulus >=3')
    return (-sum(basis)*pow(2,-1,modulus)) % modulus


def zero_field_equalities(width,original=None):
    """2*q_i + sum_{j != i} q_ij = 0 in original/state cache order."""
    original = width if original is None else original
    if not 0 <= original <= width:
        raise ValueError('original width must lie between zero and total width')
    auxiliary = width-original
    rows = np.zeros((width,width*(width+1)//2+1),dtype=np.int8)
    rows[np.arange(original),np.arange(original)] = 2
    column = original
    for first in range(original):
        for second in range(first+1,original):
            rows[first,column] = rows[second,column] = 1
            column += 1
    for state in range(auxiliary):
        for bit in range(original):
            rows[bit,column] = rows[original+state,column] = 1
            column += 1
    for state in range(auxiliary):
        rows[original+state,column] = 2
        column += 1
    for first in range(auxiliary):
        for second in range(first+1,auxiliary):
            rows[original+first,column] = rows[original+second,column] = 1
            column += 1
    assert column == rows.shape[1]-1
    return rows


def squared_linear_sum(width,terms):
    q = np.zeros(width*(width+1)//2+1,dtype=np.int64)
    for weights,constant in terms:
        weights = np.asarray(weights,dtype=np.int64)
        if len(weights) != width:
            raise ValueError('linear form width mismatch')
        q[:width] += weights*weights+2*constant*weights
        column = width
        for first in range(width):
            for second in range(first+1,width):
                q[column] += 2*weights[first]*weights[second]
                column += 1
        q[-1] += constant*constant
    return tuple(map(int,q))


def ternary_inverse_base_case(exponent):
    if exponent not in (1,2,3,4):
        raise ValueError('the direct inverse formulas are verified only at widths one through four')
    side = 2*exponent
    width = 2*side
    if exponent == 4:
        # Finite solver-free reconstruction of the round89 cell-synthesis
        # certificate. Seven-input midpoint cells are essential to THIS
        # alphabet at these radices; this does not assert an all-width lift.
        from scripts.synthesize_grouped_relation_cells import coefficients_for_cell
        cells = (
            ('copy',(0,1),(0,0)),
            ('maj',(1,8,9,0),(0,0,1,0)),
            ('maj',(3,10,11,2),(0,1,0,0)),
            ('nae3',(3,10,11),(0,1,0)),
            ('nae3',(4,5,12),(0,0,1)),
            ('nae3',(4,10,11),(0,1,1)),
            ('mid5',(0,2,3,6,14),(0,0,0,1,0)),
            ('mid5',(0,4,5,10,13),(0,1,1,0,1)),
            ('mid5',(0,4,5,11,12),(0,1,1,0,0)),
            ('mid5',(0,4,10,11,13),(0,1,0,0,1)),
            ('mid5',(2,6,7,10,15),(0,1,1,0,1)),
            ('mid5',(3,6,7,12,15),(0,1,1,1,1)),
            ('mid5',(4,10,11,12,13),(0,1,1,1,0)),
            ('mid7',(0,2,3,4,5,6,14),(0,1,1,1,1,0,1)),
            ('mid7',(0,2,4,6,7,10,15),(0,0,1,1,1,0,1)),
            ('mid7',(2,3,6,10,11,13,14),(0,0,1,1,1,0,0)),
            ('mid7',(2,5,6,7,11,12,15),(0,0,1,1,1,1,1)),
            ('mid7',(2,6,7,10,12,13,15),(0,1,1,0,1,1,1)),
            ('mid7',(3,4,5,6,7,12,15),(0,0,0,1,1,1,1)),
        )
        q = tuple(map(int,np.sum([coefficients_for_cell(width,*cell) for cell in cells],axis=0)))
        basis = balanced_prime_power_basis(3,4)
        certificate = verified_leaf_candidate(81,basis,basis,q,0,
            'nineteen explicit nonnegative copy/majority/NAE3/midpoint5/midpoint7 cells; finite modulo81 base case',
            'product',1)
        if certificate is None:
            raise AssertionError('nineteen-cell ternary base case failed complete integer audit')
        certificate.update(primitive_cell_count=len(cells),coefficient_solver_used=False,
            structural_solver_used=False,uniform_recurrence_proved=False,
            discovery_source='round89/inverse81_midpoint7_native_sat.json',
            cell_terms=[dict(kind=kind,indices=indices,flips=flips) for kind,indices,flips in cells])
        return certificate
    if exponent == 3:
        # Integer copy/NAE3/midpoint5 cells, not a fitted coefficient vector.
        # Their intersection has exactly one representative per unit inverse
        # pair modulo 27. The full-cube oracle below proves this finite base
        # case; no extrapolation of these coordinate indices is assumed.
        from scripts.probe_popcount_cell_decomposition import cell_coefficients
        cells = (
            ((0,1),(0,0)),
            ((0,1,6),(0,1,1)),
            ((0,1,7),(0,1,0)),
            ((0,2,3,5,10),(0,1,1,0,0)),
            ((1,2,4,8,11),(0,1,1,1,0)),
            ((0,3,5,8,10),(0,0,1,1,1)),
            ((2,3,5,9,10),(0,1,1,1,1)),
            ((1,2,4,5,8),(0,1,1,1,1)),
            ((3,4,9,10,11),(0,0,0,1,1)),
            ((0,10,11),(0,1,1)),
            ((2,4,9),(0,0,1)),
        )
        q = tuple(map(int,np.sum([cell_coefficients(width,indices,flips)
                                 for indices,flips in cells],axis=0)))
        basis = balanced_prime_power_basis(3,3)
        certificate = verified_leaf_candidate(27,basis,basis,q,0,
            'eleven explicit nonnegative copy/NAE3/midpoint5 cells; finite modulo27 base case',
            'product',1)
        if certificate is None:
            raise AssertionError('eleven-cell ternary base case failed complete integer audit')
        certificate['primitive_cell_count'] = len(cells)
        certificate['cell_terms'] = [dict(kind={2:'copy',3:'nae3',5:'mid5'}[len(indices)],
                                        indices=indices,flips=flips) for indices,flips in cells]
        certificate['uniform_recurrence_proved'] = False
        return certificate
    def linear(indices):
        result = np.zeros(width,dtype=np.int64)
        for index,value in indices:
            result[index] += value
        return result
    terms = [(linear([(0,1),(1,1)]),-1),
             (linear([(side,1),(side+1,1)]),-1),
             (linear([(0,1),(side,-1)]),0)]
    if exponent == 2:
        terms.append((linear([(2,-1),(3,1),(side+2,-1),(side+3,1)]),0))
    basis = balanced_prime_power_basis(3,exponent)
    q = squared_linear_sum(width,terms)
    certificate = verified_leaf_candidate(3**exponent,basis,basis,q,0,
        'direct balanced ternary unit/sign and second-digit sum constraints','product',1)
    if certificate is None:
        raise AssertionError('direct ternary base case failed complete integer audit')
    return certificate


def parent_seed(bits,p,basis,mode,path):
    """Use a verified smaller balanced leaf as priorities, never as a proof."""
    source = min(certificate_records(json.loads(path.read_text(encoding='utf-8'))),
        key=lambda record:record['max_abs_coefficient'])
    verified_streaming_entry(source)
    old_p = int(source['modulus'])
    old_left,old_right = tuple(source['left_basis']),tuple(source['right_basis'])
    if (source.get('mode','product') != mode or source.get('auxiliary_bits',0)
        or old_p >= p or p % old_p or len(old_left) != len(old_right)
        or len(old_left) > len(basis) or (mode == 'product' and source['target'] % old_p != 1)
        or tuple(weight % old_p for weight in basis[:len(old_left)]) != old_left
        or old_left != old_right):
        raise ValueError('parent must be a smaller verified aux-free balanced leaf of the same relation')
    return inherited_state_energies(bits,source,len(basis),2*len(basis))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base',type=int,choices=(3,5,7,11,13,17,19,23,29,31))
    parser.add_argument('exponent',type=int)
    parser.add_argument('--mode',choices=('product','square'),default='product')
    parser.add_argument('--zero-field',action='store_true',help='a restricted symmetric lane, not a universal assumption')
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--dense-variable-limit',type=int,choices=(18,20),default=18,
                        help='explicit opt-in for byte-stored twenty-coordinate dense probes')
    parser.add_argument('--separation-batch',type=int,choices=(256,1024,2048,4096),default=256)
    parser.add_argument('--parent',type=Path,help='verified smaller balanced leaf; inherited energies are only witness priorities')
    parser.add_argument('--interval-modulus',type=int,
                        help='replace the highest digit by a two/three-port exact interval extension at this modulus')
    parser.add_argument('--right-base',type=int,choices=(3,5,7,11,13,17,19,23,29,31),
                        help='different balanced parent for the right interval decoder')
    parser.add_argument('--right-exponent',type=int,
                        help='right PARENT exponent (left parent exponent is positional exponent minus one)')
    parser.add_argument('--center-interval',action='store_true',
                        help='retain the separate affine offsets making Boolean complement decode negation')
    parser.add_argument('--chart-template',type=Path,
                        help='verified Boolean coefficient priorities fitting the ports, not an arithmetic transfer theorem')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.exponent < 1 or args.max_seconds <= 0 or args.threads < 1 or not np.isfinite(args.max_seconds):
        parser.error('finite positive budgets and exponent required')
    if args.parent is not None and args.chart_template is not None:
        parser.error('choose only one parent/template priority source')
    mixed = args.right_base is not None or args.right_exponent is not None
    if mixed and (args.right_base is None or args.right_exponent is None
                  or args.right_exponent < 1 or args.interval_modulus is None
                  or args.mode != 'product' or args.parent is not None):
        parser.error('mixed parents require both right options, a positive right parent exponent, interval product mode and no strict parent')
    p = args.interval_modulus if args.interval_modulus is not None else args.base**args.exponent
    basis = (balanced_interval_extension(args.base,args.exponent-1,p)
             if args.interval_modulus is not None else balanced_prime_power_basis(args.base,args.exponent))
    right = balanced_interval_extension(args.right_base,args.right_exponent,p) if mixed else basis
    original = len(basis)+len(right)
    if args.center_interval and (args.interval_modulus is None or p % 2 == 0 or args.mode != 'product'):
        parser.error('affine centering requires an odd interval modulus and the product relation')
    offset = negation_offset(basis,p) if args.center_interval else 0
    right_offset = negation_offset(right,p) if args.center_interval else 0
    if p > 128 or original > (16 if args.dense_variable_limit == 18 else 20):
        parser.error('dense probe exceeds modulus <=128 or its explicit coordinate limit')
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,mode=args.mode,
        base=args.base,exponent=args.exponent,zero_field_restricted=args.zero_field,
        right_parent_base=args.right_base,right_parent_exponent=args.right_exponent,
        maximum_total_variables=args.dense_variable_limit,separation_batch=args.separation_batch,
        scope='one constructible balanced radix family; higher-width separators still solver-searched',
        exhaustive=False,status='running',records=[],certificates=[])
    if args.base == 3 and args.exponent <= 4 and args.mode == 'product' and args.interval_modulus is None:
        report.update(status='sat',certificates=[ternary_inverse_base_case(args.exponent)])
        atomic_json(args.output,report)
        return
    bits,matrix,margins,groups = state_table(p,basis,right,0,args.mode,1,
        left_offset=offset,right_offset=right_offset,maximum_total_variables=args.dense_variable_limit)
    report.update(feature_dtype=str(matrix.dtype),feature_bytes=int(matrix.nbytes))
    if args.chart_template is not None:
        source = min(certificate_records(json.loads(args.chart_template.read_text())),
            key=lambda record:record['max_abs_coefficient'])
        if source.get('left_offset',0) or source.get('right_offset',0):
            from scripts.verify_affine_streaming_leaf import verify_affine_leaf
            verify_affine_leaf(source)
        else:
            verified_streaming_entry(source)
        if (source.get('mode','product') != args.mode or source.get('auxiliary_bits',0)
            or len(source['left_basis']) > len(basis) or len(source['right_basis']) > len(right)):
            raise ValueError('Boolean priorities require a verified relation template fitting the ports')
        seed_energy = inherited_state_energies(bits,source,len(basis),original)
        report['chart_template'] = str(args.chart_template)
    elif args.parent is not None:
        seed_energy = parent_seed(bits,p,basis,args.mode,args.parent)
        report['parent'] = str(args.parent)
    elif args.base == 3 and args.mode == 'product':
        seed_energy = inherited_state_energies(bits,ternary_inverse_base_case(2),len(basis),original)
    else:
        seed_energy = np.ones(len(bits))
    record = dict(input_basis=basis,output_basis=right,left_offset=offset,right_offset=right_offset)
    report['records'].append(record)
    def update(point,history,certificates):
        record.update(best_lift_point=point,history=history,iterations=len(history))
        report['certificates'] = certificates
        atomic_json(args.output,report)
    extra = zero_field_equalities(original) if args.zero_field else None
    diagnostic,certificates = search(p,basis,right,0,matrix,margins,groups,seed_energy,
        timeout=args.max_seconds,iterations=600,threads=args.threads,seed=args.seed,integer_seconds=8,
        update=update,mode=args.mode,target=1,extra_equalities=extra,left_offset=offset,right_offset=right_offset,
        separation_batch=args.separation_batch)
    record.update(diagnostic)
    report.update(status=diagnostic['status'],certificates=certificates)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
