"""Adapt a reconstructed, audited composed-lift report to the publication schema.

Preserves the immutable original report; this is an explicit schema adapter,
not a substitute for the publisher's fresh scalar/vector native audits.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.orient_composed_dyadic_lift import replay
from scripts.polish_streaming_fixed_leaf import atomic_json


def prepare(source, output):
    if output.exists():
        raise ValueError('fresh immutable publication adapter artifact required')
    report = json.loads(source.read_bytes())
    if report['status'] != 'composed_lift_orientation_independently_verified':
        raise ValueError('terminal audited composed-lift orientation required')
    replay(report)
    for row in report['records']:
        point = row['candidate']; scalar = row['independent_scalar_audit']; vector = point['verification']
        if (scalar['assignments'] != 1 << point['variables']
                or vector['complete_cube_assignments'] != scalar['assignments']
                or scalar['all_zero_words'] != vector['all_zero_words']
                or scalar['unit_pairs'] != vector['unit_pairs']):
            raise ValueError('matching complete native audit receipts required')
    result = copy.deepcopy(report)
    result.update(status='finite_composed_lift_orientation_independently_verified',
        original_terminal_status=report['status'], immutable_source_report=source.as_posix(),
        publication_schema_adapter_only=True)
    atomic_json(output, result)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); prepare(a.source, a.output)
