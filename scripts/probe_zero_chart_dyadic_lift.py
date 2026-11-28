"""Bounded solver-free carry quotient scout using current audited parents."""
from pathlib import Path
import argparse
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import recognize
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent', type=int, required=True)
    p.add_argument('--parent-record', type=Path)
    p.add_argument('--cap', type=int)
    p.add_argument('--seconds', type=float, default=40)
    p.add_argument('--maximum-cells', type=int, choices=(0, 1, 2, 3, 4), default=3)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing zero-chart controls required')
    if a.output.exists():
        raise ValueError('fresh immutable zero-chart lift report required')
    if a.parent_record is None:
        source = compile_shared_inverse_leaf(a.parent, coefficient_cap=a.cap)
    else:
        import json
        saved = json.loads(a.parent_record.read_bytes())
        source = saved.get('candidate')
        if source is None and saved.get('records'):
            source = saved['records'][0].get('candidate')
        if source is None or source['modulus'] != a.parent or a.cap is not None:
            raise ValueError('explicit immutable matching parent record required; no implicit cap selection')
        # recognize/chart independently audits the full native parent cube;
        # report metadata is not substituted for that check.
    report = recognize(source, seconds=a.seconds, maximum_cells=a.maximum_cells)
    report.update(source_parent=source, public_catalog_mutated=False)
    atomic_json(a.output, report)
    candidate = report['candidate']
    print('ZERO_CHART_LIFT', a.parent, report['status'], report['direct_cell_cosets'],
        'triples', report['triples_tested'], 'candidate', candidate['metrics'] if candidate else None, flush=True)
