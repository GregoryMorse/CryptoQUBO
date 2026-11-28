#!/usr/bin/env python3
"""Reconstruct and independently integer-check saved729 search contradictions."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_ternary729_joint_lift_cell import conditional_geometry, decoder_table
from scripts.search_ternary_context_product_cell import verify_conditional_farkas
from scripts.search_ternary_merged_weighted_cell import verify_moment_identity
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit(paths):
    records = []
    for path in paths:
        source = json.loads(path.read_text())
        if source['format']=='cryptoqubo.ternary729-released-precision.v1':
            from scripts.search_ternary729_released_precision_cell import conditional_geometry as released_geometry,decoder_table as released_decoder
            _bits, matrix, _groups = released_geometry()
            decode=released_decoder
        else:
            _bits, matrix, _groups = conditional_geometry(source['outputs'])
            decode=decoder_table
        cuts = source.get('geometry_cuts', [])
        for cut in cuts:
            if not verify_moment_identity(cut, matrix):
                raise AssertionError(f'{path}: invalid zero-propagation identity')
        verified = 0
        for trial in source.get('trials', []):
            proof = trial.get('exact_row_contradiction')
            if proof is None:
                continue
            _bits, actual, valid, groups = decode(trial['decoder_labels'], source['outputs'])
            selected = trial['selected_rows']
            if not all(valid[selected]) or any(not set(selected).intersection(group) for group in groups):
                raise AssertionError(f'{path}: invalid saved master choice')
            if not verify_conditional_farkas(proof, actual, (~valid).astype(int), selected):
                raise AssertionError(f'{path}: invalid exact infeasibility ray')
            verified += 1
        records.append(dict(source=str(path), status=source['status'],
                            exact_geometry_identities_verified=len(cuts),
                            exact_LP_contradictions_verified=verified))
    return dict(status='verified', independent_integer_reconstruction=True,
                records=records, no_new_leaf_or_global_infeasibility_claim=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, action='append', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.source)
    atomic_json(args.output, result)
    print(result)
