"""Resolve four-readout form of the fixed count not decomposable into three."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.boolean_count_decomposition import decompose, subset_cnf
from compiler.integer_count_range import prepare
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_affine_root_enumeration import replay_rup


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('fresh reviewed four-wire source required')
    source = ROOT/'research_results/compact_campaign_20261001/round2058/decompositions.json'
    saved = json.loads(source.read_bytes())
    if saved['source_catalog_sha256'] != sha(SHARED_CATALOG):
        raise ValueError('three-readout certificate belongs to another catalog')
    old = next(r for r in saved['cases'] if (r['modulus'], r['index']) == (32768, 1))
    child = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 32768)
    if old['source_form'] != child['affine_port_lift']['forms'][1]:
        raise ValueError('fixed count form differs from its three-readout certificate')
    parent = child['affine_port_lift']['parent']
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    B = ((words[:, None] >> np.arange(parent['variables'], dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    old_proof = source.with_name(old['result']['proof_file'])
    if sha(old_proof) != old['result']['proof_sha256']:
        raise ValueError('source-scoped three-readout exclusion proof changed')
    clauses, variables = subset_cnf(problem, old['source_form'], old['result']['encoded_row_indices_in_order'])
    checked = replay_rup(clauses, old_proof.read_text().splitlines(), variables)
    result = decompose(problem, old['source_form'], seconds=15, readouts=4)
    lines = result.pop('proof_lines', None)
    if lines is not None:
        path = output.with_suffix('.drup')
        path.write_text('\n'.join(lines)+'\n')
        result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    atomic_json(output, dict(modulus=32768, count_index=1, source_catalog_sha256=sha(SHARED_CATALOG),
        three_readout_subset_RUP_freshly_rebuilt=checked, four_readout_result=result,
        minimum_four_for_THIS_fixed_count_proved=result['forms'] is not None,
        catalog_mutated=False, uniform_linear_compiler_proved=False))
    print('FOUR_WIRE_COUNT_CASE', result['status'], result['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
