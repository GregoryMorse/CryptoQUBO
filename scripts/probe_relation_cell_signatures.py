#!/usr/bin/env python3
"""Measure lossless valid-word signature saturation before allocating cube masks.

Cells with identical acceptance on the full valid-word domain may all be
conjoined whenever that signature is activated. This preserves uncosted
cell-cover feasibility, NOT primitive-cell count or coefficient objectives.
This probe stores compact signatures only, never one full-cube bitmap per cell.
"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.synthesize_grouped_relation_cells import (
    variable_masks,allowed_cell_mask,cell_specs,catalog_source)
from scripts.probe_affine_product_state_lift import source_point
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues


def saturated_groups(cells,initial_compact,initial_full):
    """Return exact signature macros and their original members.

    Any feasible original cover activates signatures S. Activating ALL cells
    in S cannot remove another valid word (their valid masks are identical)
    and can only remove more invalid words. Conversely expand a macro cover
    into its original members. Thus feasibility is equivalent without a
    primitive count/coefficient cap. No selected macro is a new QUBO variable.
    """
    grouped = {}
    for index,cell in enumerate(cells):
        signature = int(cell[3]) & initial_compact
        if signature not in grouped:
            grouped[signature] = [int(initial_full),[]]
        grouped[signature][0] &= int(cell[4])
        grouped[signature][1].append(index)
    macros = [('signature',(),(),signature,full)
              for signature,(full,_members) in grouped.items()]
    members = [indices for _full,indices in grouped.values()]
    return macros,members


def census(payload,seconds=30,midpoint7=False):
    started = time.monotonic()
    mode = payload.get('mode','product')
    if mode not in ('product','square'):
        raise ValueError('product or square relation required')
    if payload.get('status') == 'radix_only':
        p,target,left,right = payload['modulus'],payload['target'],payload['left_basis'],payload['right_basis']
        lo,ro = payload.get('left_offset',0),payload.get('right_offset',0)
    elif mode == 'product':
        p,target,left,right,lo,ro,_priority = source_point(payload)
    else:
        raise ValueError('square source must explicitly discard old auxiliaries and coefficients')
    width = len(left)+len(right)
    if not 2 <= p <= 128 or width > 16 or not 0 < seconds <= 60:
        raise ValueError('finite census requires <=16 coordinates, modulus<=128 and <=60 seconds')
    a,b = (side_residues(left,p)+lo)%p,(side_residues(right,p)+ro)%p
    output = {x*x%p for x in range(p)} if mode == 'square' else set(range(p))
    if set(map(int,a)) != set(range(p)) or not output <= set(map(int,b)):
        raise ValueError('complete decoder interfaces required')
    words = np.arange(1 << width,dtype=np.uint64)
    x,y = a[(words & ((1 << len(left))-1)).astype(np.int64)],b[(words >> len(left)).astype(np.int64)]
    valid = x*x%p == y if mode == 'square' else x*y%p == target%p
    valid_words = words[valid]
    groups = defaultdict(int)
    for compact,row in enumerate(np.flatnonzero(valid)):
        groups[int(x[row]),int(y[row])] |= 1 << compact
    group_masks = sorted(groups.values(),key=int.bit_count)
    masks = variable_masks(width,valid_words)
    universe = (1 << len(valid_words))-1
    signatures = Counter()
    accepted = examined = 0
    complete = True
    for kind,indices,flips in cell_specs(width,midpoint7=midpoint7):
        if time.monotonic()-started >= seconds or len(signatures) >= 262144:
            complete = False
            break
        examined += 1
        compact = allowed_cell_mask(kind,indices,flips,masks,universe)
        if all(group & compact for group in group_masks):
            signatures[compact] += 1
            accepted += 1
    return dict(format='cryptoqubo.cell-signature-census.v1',status='complete' if complete else 'partial',
        mode=mode,modulus=p,target=target,variables=width,left_basis=left,right_basis=right,
        left_offset=int(lo),right_offset=int(ro),semantic_groups=len(groups),raw_valid_words=len(valid_words),
        alphabet_enumeration_complete=complete,alphabet_specs_examined=examined,
        group_compatible_specs=accepted,exact_valid_word_signatures=len(signatures),
        signature_multiplicity_histogram=sorted(Counter(signatures.values()).items()),
        maximum_signature_multiplicity=max(signatures.values(),default=0),
        saturated_choices_fit_existing_native_cell_cap=len(signatures) <= 32768,
        full_cube_bitmaps_per_primitive_allocated=False,
        feasibility_equivalence_excludes_cell_count_and_coefficient_objectives=True,
        seconds=time.monotonic()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input',type=Path)
    source.add_argument('--catalog-modulus',type=int)
    parser.add_argument('--square',action='store_true')
    parser.add_argument('--midpoint7-cells',action='store_true')
    parser.add_argument('--max-seconds',type=float,default=30)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    payload = (json.loads(args.input.read_text()) if args.input else
               catalog_source(args.catalog_modulus,mode='square' if args.square else 'product'))
    report = census(payload,args.max_seconds,args.midpoint7_cells)
    report['source'] = str(args.input) if args.input else f'catalog:{args.catalog_modulus}'
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
