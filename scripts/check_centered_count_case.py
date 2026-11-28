"""Use complement symmetry to select the next centered counter family."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare
from compiler.boolean_count_decomposition import decompose, subset_cnf
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_affine_root_enumeration import replay_rup


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('fresh reviewed centered counter case required')
    source = ROOT/'research_results/compact_campaign_20261001/round2058/decompositions.json'
    saved = json.loads(source.read_bytes())
    old = next(r for r in saved['cases'] if (r['modulus'], r['index']) == (32768, 1))
    child = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 32768)
    parent = child['affine_port_lift']['parent']
    form = child['affine_port_lift']['forms'][1]
    if saved['source_catalog_sha256'] != sha(SHARED_CATALOG) or old['source_form'] != form:
        raise ValueError('source3-readout exclusion differs from the current fixed count')
    proof = verify_shared_leaf_certificate(parent)
    words = proof['all_zero_words']
    n = parent['variables']
    word_set = set(words)
    closed = all(word ^ ((1 << n)-1) in word_set for word in words)
    if not closed or 2*form[0]+sum(form[1:]) != 3:
        raise ValueError('complement symmetry or exact count centering fails')
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    path = source.with_name(old['result']['proof_file'])
    if sha(path) != old['result']['proof_sha256']:
        raise ValueError('source3-readout proof changed')
    clauses, variables = subset_cnf(problem, form, old['result']['encoded_row_indices_in_order'])
    checked = replay_rup(clauses, path.read_text().splitlines(), variables)
    result = decompose(problem, form, readouts=5, shift=1, seconds=15)
    lines = result.pop('proof_lines', None)
    if lines is not None:
        path = output.with_suffix('.drup')
        path.write_text('\n'.join(lines)+'\n')
        result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    atomic_json(output, dict(modulus=32768, count_index=1, source_catalog_sha256=sha(SHARED_CATALOG),
        complete_parent_rows=len(words), care_complement_closed=True, twice_count_center=3,
        three_readout_exclusion_rebuilt=checked,
        symmetry_argument='Every nonconstant affine Boolean readout on a complement-closed care has mean1/2. S has mean3/2. An unshifted Boolean sum can therefore have only3 nonconstant terms,or1 plus constant1;both would pad to the excluded3-readout case.',
        unshifted_sum_of_any_number_affine_Boolean_readouts_excluded_for_THIS_S=True,
        centered_five_readout_result=result,
        minimum_centered_odd_fanin_five_for_THIS_S=result['forms'] is not None,
        warning='Theorem concerns this fixed integer-affine S and this parent,not all representations of its Boolean output or all QUBOs.',
        catalog_mutated=False, uniform_linear_compiler_proved=False))
    print('CENTERED_FIVE_COUNT', result['status'], result['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
