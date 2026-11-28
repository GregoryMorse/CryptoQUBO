"""Reproducible finite nonlinear-module census on a verified dyadic leaf."""
from pathlib import Path
import argparse, hashlib, json, sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from compiler.dyadic_extension_census import census
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def compute(parent):
    checked = verify_shared_leaf(parent)
    bits = (np.asarray(checked['all_zero_words'], dtype=np.int64)[:, None] >> np.arange(parent['variables'])) & 1
    return census(bits, parent['modulus'])


def replay(report, source_loader=None):
    ref = report['source']
    raw = source_loader(ref['path']) if source_loader else (ROOT / ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest() != ref['sha256']:
        raise ValueError('module census source changed')
    parent = json.loads(raw)['source_parent']
    if inverse_leaf_fingerprint(parent) != report['source_fingerprint'] or compute(parent) != report['census']:
        raise ValueError('nonlinear module census changed')
    return dict(report['census']['statistics'], exact_finite_module_census_replayed=True,
                positive_leaf_or_uniform_family_NOT_claimed=True)


def run(source, output):
    if output.exists(): raise ValueError('fresh module census output required')
    raw = source.read_bytes(); parent = json.loads(raw)['source_parent']
    report = dict(format='cryptoqubo.dyadic-gate-extension-census.v1',
        status='complete_finite_gate_module_census', source=dict(path=source.as_posix(), sha256=hashlib.sha256(raw).hexdigest()),
        source_fingerprint=inverse_leaf_fingerprint(parent), census=compute(parent), public_catalog_mutated=False)
    report['independent_replay'] = replay(report); atomic_json(output, report)
    print('MODULE_CENSUS', report['independent_replay'], flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output)
