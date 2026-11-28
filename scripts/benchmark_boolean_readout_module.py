"""Source-bound exact reference comparison and construction-time measurement."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import verify
from compiler.count_state_retirement import trial
from compiler.boolean_readout_module import BooleanReadoutModule
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output):
    if output.exists():
        raise ValueError('fresh immutable readout benchmark required')
    parent = json.loads(source.read_bytes())['records'][0]['candidate']; verify(parent)
    axis = parent['affine_count_dag']['gates'][0]['carry_axes'][0]
    context = trial(parent, {axis: 0}, return_context=True)['_context']
    m = parent['modulus']; module = context['module']; target = context['target']
    began = time.perf_counter()
    for _ in range(5):
        actual = BooleanReadoutModule(context['words'], module.variables, m)
    fast = (time.perf_counter() - began) / 5
    began = time.perf_counter()
    reference = compile_full_rank_power_two_quotient(module.matrix.tolist(), m)
    old = time.perf_counter() - began
    expected = np.zeros(module.count, dtype=np.int64)
    expected[list(reference.free_rows)] = reference.syndrome(target)
    if actual.coefficients(target) != reference.coefficients(target) or not np.array_equal(actual.residual(target), expected):
        raise ValueError('real8192 exact reference module mismatch')
    receipt = dict(status='source_bound_exact_readout_reference_agreement', modulus=m,
        rows=module.count, columns=module.variables + 1, target_intervention=[axis, 0],
        old_constructor_seconds=old, fast_constructor_seconds=fast, constructor_ratio=old / fast,
        full_integer_residual_and_coefficients_identical=True, all_columns_preserved=True)
    atomic_json(output, receipt); print('READOUT_BENCHMARK', receipt, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output)
