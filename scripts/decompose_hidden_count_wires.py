"""Test whether recent non-library counts hide three affine Boolean wires."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare
from compiler.boolean_count_decomposition import decompose
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output, polished=False):
    expected = ('3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462' if polished else
                'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4')
    if output.exists() or sha(SHARED_CATALOG) != expected:
        raise ValueError('fresh reviewed count-wire decomposition required')
    started = time.monotonic()
    payload = json.loads(SHARED_CATALOG.read_bytes())
    trace_source = ROOT/'research_results/compact_campaign_20261001/round2056/trace.json'
    traces = None if polished else json.loads(trace_source.read_bytes())
    report = dict(status='hidden_count_wire_decomposition_running', source_catalog_sha256=sha(SHARED_CATALOG),
        trace_source_sha256=None if polished else sha(trace_source), cases=[], catalog_mutated=False,
        polished_labels=polished,
        uniform_linear_compiler_proved=False)
    for modulus in ((32768,) if polished else (16384, 32768)):
        child = next(p for p in payload['entries'] if p['modulus'] == modulus)
        parent = child['affine_port_lift']['parent']
        words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
        B = ((words[:, None] >> np.arange(parent['variables'], dtype=np.uint64)) & 1).astype(np.int64)
        problem = prepare(B)
        traced = None if polished else next(p for p in traces['cases'] if p['modulus'] == modulus)
        indices = (list(range(len(child['affine_port_lift']['forms']))) if polished else
                   [p['index'] for p in traced['count_decompositions'] if p['decomposition'] is None])
        if modulus == 32768 and not polished:
            indices = [2, *indices]  # a known three-wire control on this SAME care
        for index in indices:
            form = child['affine_port_lift']['forms'][index]
            result = decompose(problem, form, seconds=8)
            lines = result.pop('proof_lines', None)
            if lines is not None:
                path = output.with_name(output.stem+'.'+str(modulus)+'.count'+str(index)+'.drup')
                path.write_text('\n'.join(lines)+'\n')
                result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
            report['cases'].append(dict(modulus=modulus, index=index, source_form=form, result=result))
            atomic_json(output, report)
            print('HIDDEN_COUNT_WIRES', modulus, index, result['status'], result['seconds'], flush=True)
    report.update(status='finite_hidden_count_wire_decomposition_finished', seconds=time.monotonic()-started)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--polished', action='store_true')
    args = p.parse_args()
    run(args.output, args.polished)
