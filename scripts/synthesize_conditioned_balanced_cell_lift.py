#!/usr/bin/env python3
"""Search a verified balanced inverse leaf's exact zero fiber, not its cube.

The nonnegative inherited cells exclude every assignment outside that fiber.
All higher-digit completions of EVERY inherited raw zero are retained. New
cells are selected only after proving coverage of every target inverse pair.
The final polynomial still receives an independent exhaustive integer audit.
An inherited-chart/alphabet obstruction is not global QUBO infeasibility.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_balanced_prime_power_leaves import balanced_prime_power_basis
from scripts.promote_streaming_leaf import certificate_records,verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues
from scripts.synthesize_grouped_relation_cells import (
    variable_masks,packed_mask,allowed_cell_mask,coefficients_for_cell,cell_specs,
    pin_universal_cells,sat_grouped_cell_cover,certify_cell_cover)


def lift_parent_zero_words(zero_words,old_side,new_side):
    """Exact Cartesian lift; no arbitrary fixed representatives or truncation."""
    extra = new_side-old_side
    if not 1 <= extra <= 4 or 2*new_side > 20:
        raise ValueError('conditioned lift requires one to four new ports per side and <=20 coordinates')
    zero_words = tuple(map(int,zero_words))
    if (not zero_words or len(set(zero_words)) != len(zero_words)
        or any(not 0 <= word < 1 << (2*old_side) for word in zero_words)
        or len(zero_words)*(1 << (2*extra)) > 262144):
        raise ValueError('invalid inherited zero set or conditioned-domain safety cap exceeded')
    old_mask = (1 << old_side)-1
    result = []
    for word in zero_words:
        prefix = (word & old_mask) | ((word >> old_side) << new_side)
        for new_left in range(1 << extra):
            for new_right in range(1 << extra):
                result.append(prefix | (new_left << old_side) | (new_right << (new_side+old_side)))
    result.sort()
    if len(set(result)) != len(result):
        raise AssertionError('Cartesian parent-zero mapping was not injective')
    return np.asarray(result,dtype=np.uint64)


def lift_parent_quadratic(coefficients,old_side,new_side):
    old_width,new_width = 2*old_side,2*new_side
    if len(coefficients) != old_width*(old_width+1)//2+1 or old_side >= new_side:
        raise ValueError('parent polynomial does not fit the extended interface')
    mapping = list(range(old_side))+list(range(new_side,new_side+old_side))
    lookup = {(i,j):column for column,(i,j) in enumerate(
        ((i,j) for i in range(new_width) for j in range(i+1,new_width)),start=new_width)}
    q = [0]*(new_width*(new_width+1)//2+1)
    q[-1] = int(coefficients[-1])
    for i in range(old_width):
        q[mapping[i]] = int(coefficients[i])
    column = old_width
    for i in range(old_width):
        for j in range(i+1,old_width):
            q[lookup[mapping[i],mapping[j]]] = int(coefficients[column])
            column += 1
    return tuple(q)


def prepare_conditioned_lift(payload,base,exponent,drop_parent_cells=(),allow_quadratic_parent=False):
    if base < 3 or base % 2 == 0 or exponent < 2:
        raise ValueError('conditioned odd-base lift requires base>=3 and exponent>=2')
    source = min(certificate_records(payload),key=lambda row:row['max_abs_coefficient'])
    _key,_entry,audit = verified_streaming_entry(source)
    parent_exponent,parent_power = 0,1
    while parent_power < int(source['modulus']):
        parent_exponent += 1
        parent_power *= base
    if not 1 <= parent_exponent < exponent or parent_power != source['modulus']:
        raise ValueError('source must be an earlier exact odd-base prime-power parent')
    old,new = balanced_prime_power_basis(base,parent_exponent),balanced_prime_power_basis(base,exponent)
    p = base**exponent
    if (source.get('mode','product') != 'product' or source['target'] != 1
        or source['modulus'] != base**parent_exponent
        or tuple(source['left_basis']) != old or tuple(source['right_basis']) != old
        or source.get('auxiliary_bits',0) or (not source.get('cell_terms') and not allow_quadratic_parent)
        or not 2 <= p <= 1024 or 2*len(new) > 20):
        raise ValueError('verified aux-free balanced unit parent with cells, modulus<=1024 and <=20 coordinates required')
    source_terms = source.get('cell_terms',[])
    if source_terms:
        rebuilt = np.sum([coefficients_for_cell(2*len(old),term['kind'],term['indices'],term['flips'])
                          for term in source_terms],axis=0)
        if not np.array_equal(rebuilt,np.asarray(source['coefficients'])):
            raise ValueError('parent cell decomposition does not reconstruct the exact certified polynomial')
    dropped = tuple(map(int,drop_parent_cells))
    if (len(dropped) > 2 or len(set(dropped)) != len(dropped)
        or any(not 0 <= index < len(source_terms) for index in dropped)):
        raise ValueError('only one or two distinct existing parent cells can be freed')
    retained = [term for index,term in enumerate(source_terms) if index not in dropped]
    terms = [(term['kind'],tuple(index if index < len(old) else index-len(old)+len(new)
              for index in term['indices']),tuple(term['flips'])) for term in retained]
    zero_words = audit['all_zero_words']
    if dropped:
        if 2*len(old) > 16:
            raise ValueError('collective parent-cell relaxation currently requires <=16 parent coordinates')
        old_words = np.arange(1 << (2*len(old)),dtype=np.uint64)
        old_masks = variable_masks(2*len(old),old_words)
        old_universe = (1 << len(old_words))-1
        retained_zeros = old_universe
        for term in retained:
            retained_zeros &= allowed_cell_mask(term['kind'],term['indices'],term['flips'],old_masks,old_universe)
        zero_words = []
        while retained_zeros:
            bit = retained_zeros & -retained_zeros
            zero_words.append(bit.bit_length()-1)
            retained_zeros ^= bit
        if not set(audit['all_zero_words']) <= set(zero_words):
            raise AssertionError('relaxing parent cells lost a previously certified zero')
    words = lift_parent_zero_words(zero_words,len(old),len(new))
    width = 2*len(new)
    full_masks = variable_masks(width,words)
    universe = (1 << len(words))-1
    if any(allowed_cell_mask(*term,full_masks,universe) != universe for term in terms):
        raise AssertionError('mapped conditioned domain does not satisfy every inherited cell')
    parent_q = (tuple(map(int,sum((coefficients_for_cell(width,*term) for term in terms),
                                start=np.zeros(width*(width+1)//2+1,dtype=np.int64))))
                if source_terms else lift_parent_quadratic(source['coefficients'],len(old),len(new)))
    values = side_residues(new,p)
    if set(map(int,values)) != set(range(p)):
        raise AssertionError('balanced target radix lost a residue')
    x = values[(words & ((1 << len(new))-1)).astype(np.int64)]
    y = values[(words >> len(new)).astype(np.int64)]
    valid = x*y % p == 1
    groups = defaultdict(list)
    for compact,row in enumerate(np.flatnonzero(valid)):
        groups[int(x[row]),int(y[row])].append(compact)
    expected = {(x,pow(x,-1,p)) for x in range(p) if math.gcd(x,p) == 1}
    missing = sorted(expected-set(groups))
    metadata = dict(parent_modulus=source['modulus'],parent_zero_states=len(audit['all_zero_words']),
        target_modulus=p,parent_exponent=parent_exponent,target_exponent=exponent,
        variables=width,full_cube_assignments=1 << width,
        conditioned_assignments=len(words),raw_valid_conditioned_words=int(valid.sum()),
        required_semantics=len(expected),covered_semantics=len(groups),missing_semantics=missing,
        inherited_parent_cell_count=len(terms),dropped_parent_cell_indices=dropped,
        relaxed_parent_zero_states=len(zero_words),
        inherited_parent_coefficients=parent_q,
        quadratic_parent_without_cell_decomposition=not bool(source_terms),
        whole_parent_zero_set_retained=True,conditioned_row_indices_are_not_boolean_word_labels=True)
    return p,new,terms,words,valid,full_masks,groups,metadata


def synthesize_conditioned_lift(payload,base,exponent,seconds=90,midpoint7=False,full_adder=False):
    started = time.monotonic()
    deadline = started+seconds
    p,basis,terms,words,valid,full_masks,groups,metadata = prepare_conditioned_lift(payload,base,exponent)
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='unknown',mode='product',
        modulus=p,target=1,auxiliary_bits=0,certificates=[],records=[],exhaustive=False,
        scope='fixed balanced radix, verified inherited zero chart and enumerated nonnegative cells only',
        conditioned_parent_domain=metadata,uniform_recurrence_proved=False)
    if metadata['missing_semantics']:
        report.update(status='restricted_parent_chart_lost_semantics',seconds=time.monotonic()-started)
        return report
    width = 2*len(basis)
    valid_words = words[valid]
    compact_masks = variable_masks(width,valid_words)
    universe = (1 << len(words))-1
    compact_universe = (1 << len(valid_words))-1
    valid_cube = packed_mask(valid)
    group_masks = sorted((sum(1 << index for index in group) for group in groups.values()),key=int.bit_count)
    cells = [(kind,indices,flips,compact_universe,universe) for kind,indices,flips in terms]
    seen = {universe}
    invalid = universe & ~valid_cube
    build_deadline = min(deadline,started+seconds*.6)
    completed = True
    examined = 0
    for kind,indices,flips in cell_specs(width,full_adder,midpoint7):
        if time.monotonic() >= build_deadline:
            completed = False
            break
        examined += 1
        compact = allowed_cell_mask(kind,indices,flips,compact_masks,compact_universe)
        if any(not (group & compact) for group in group_masks):
            continue
        full = allowed_cell_mask(kind,indices,flips,full_masks,universe)
        if full in seen or not (invalid & ~full):
            continue
        seen.add(full)
        cells.append((kind,indices,flips,compact,full))
    report.update(alphabet_specs_examined=examined,alphabet_enumeration_complete=completed,
                  group_compatible_cells=len(cells),build_seconds=time.monotonic()-started)
    cells,locked,initial_full,quotient = pin_universal_cells(cells,len(terms),universe,
        compact_universe,valid_cube,64)
    report['universal_cell_quotient'] = quotient
    common = initial_full
    for cell in cells:
        common &= cell[4]
    obstruction = common & ~valid_cube
    report['invalid_words_no_enumerated_cell_can_exclude'] = obstruction.bit_count()
    if obstruction:
        row = (obstruction & -obstruction).bit_length()-1
        report.update(status='restricted_cell_alphabet_obstruction' if completed else 'unknown',
            stop_reason='inherited_chart_and_enumerated_cells_cannot_exclude_a_word',
            obstruction_conditioned_row=row,obstruction_boolean_word=int(words[row]),
            seconds=time.monotonic()-started)
        return report
    chosen,structural = sat_grouped_cell_cover(cells,locked,initial_full,compact_universe,
        valid_cube,group_masks,len(words),deadline,64,tuple(range(locked)))
    report['structural_cell_cover'] = structural
    if chosen is not None:
        # Outside the conditioned domain at least one inherited cell is
        # positive. Inside it native SAT excluded every invalid zero. Still
        # audit the complete independent integer polynomial before SAT.
        certificate = certify_cell_cover(p,1,basis,basis,0,0,cells,chosen,structural_solver=True)
        certificate.update(conditioned_parent_modulus=metadata['parent_modulus'],
            whole_parent_zero_set_retained=True,full_cube_independent_integer_audit=True)
        report.update(status='sat',certificates=[certificate])
    report['seconds'] = time.monotonic()-started
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent',type=Path,required=True)
    parser.add_argument('--base',type=int,default=3)
    parser.add_argument('--exponent',type=int,default=5)
    parser.add_argument('--max-seconds',type=float,default=90)
    parser.add_argument('--midpoint7-cells',action='store_true')
    parser.add_argument('--full-adder-cells',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if not np.isfinite(args.max_seconds) or args.max_seconds <= 0:
        parser.error('positive finite wall budget required')
    report = synthesize_conditioned_lift(json.loads(args.parent.read_text()),args.base,args.exponent,
        args.max_seconds,args.midpoint7_cells,args.full_adder_cells)
    report['source'] = str(args.parent)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
