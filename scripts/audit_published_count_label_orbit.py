"""Rebuild label shears and transfer the invariant one-root exclusion."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_label_orbit import transition
from compiler.count_retirement_geometry import prepare
from compiler.integer_count_range import prepare as prepare_range
from compiler.boolean_count_decomposition import subset_cnf
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate, inverse_leaf_fingerprint
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import replay_rup


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462':
        raise ValueError('fresh reviewed published Q7 label-orbit audit required')
    archive = ROOT/'research_results/compact_campaign_20261001/round2066/catalog_before_conditional_count_gain/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(archive) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('immutable Q11 source archive changed')
    old = next(p for p in json.loads(archive.read_bytes())['entries'] if p['modulus'] == 32768)['affine_port_lift']
    new = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 32768)['affine_port_lift']
    parent = new['parent']
    if inverse_leaf_fingerprint(parent) != inverse_leaf_fingerprint(old['parent']):
        raise ValueError('label comparison has different raw parents')
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    transitions = [transition(B, a, b) for a, b in zip(old['forms'], new['forms'])]
    if len(old['forms']) != len(new['forms']) or len(transitions) != 7:
        raise ValueError('exact seven-state orbit required')
    delta = [sum(t['R_coefficients'][i] for t in transitions) & 1 for i in range(n+1)]
    if [a ^ b for a, b in zip(old['phase'], delta)] != new['phase']:
        raise ValueError('integer state shear does not reproduce the actual carry phase')
    old_g, new_g = prepare(B, old['forms']), prepare(B, new['forms'])
    if old_g['quadratic'] != new_g['quadratic'] or old_g['old'] != new_g['old']:
        raise ValueError('same-mask label change altered a claimed invariant quotient')
    clauses, variables = geometry_master(new_g['quadratic'], new_g['old'], n)
    source = ROOT/'research_results/compact_campaign_20261001/round2052/retirement.json'
    proof = json.loads(source.read_bytes())['records'][0]['passes'][0]
    path = source.with_name(proof['proof_file'])
    if sha(path) != proof['proof_sha256']:
        raise ValueError('old one-root exclusion certificate changed')
    checked = replay_rup(clauses, path.read_text().splitlines(), variables)
    decomposition_source = ROOT/'research_results/compact_campaign_20261001/round2068/decompositions.json'
    decomposition = json.loads(decomposition_source.read_bytes())
    if decomposition['source_catalog_sha256'] != sha(SHARED_CATALOG):
        raise ValueError('new-label structural audit refers to another catalog')
    range_problem = prepare_range(B)
    structural = []
    for row in decomposition['cases']:
        index, result = row['index'], row['result']
        if row['source_form'] != new['forms'][index]:
            raise ValueError('fixed-form structural audit mismatches the current label')
        if result['forms'] is not None:
            if (sum(map(np.asarray, result['forms'])).tolist() != new['forms'][index]
                    or any(np.any((range_problem['A']@np.asarray(f) != 0) &
                                  (range_problem['A']@np.asarray(f) != 1)) for f in result['forms'])):
                raise ValueError('new-label Boolean readout decomposition failed full-care replay')
            structural.append(dict(index=index, three_readouts_replayed=True))
        elif result['status'] == 'exact_THIS_three_affine_Boolean_decomposition_excluded':
            path = decomposition_source.with_name(result['proof_file'])
            if sha(path) != result['proof_sha256']:
                raise ValueError('new-label fixed-form exclusion proof changed')
            cnf, bound = subset_cnf(range_problem, new['forms'][index], result['encoded_row_indices_in_order'])
            proof_checked = replay_rup(cnf, path.read_text().splitlines(), bound)
            structural.append(dict(index=index, THIS_fixed_sum_three_readouts_excluded=proof_checked))
        else:
            structural.append(dict(index=index, unresolved_status=result['status']))
    atomic_json(output, dict(status='published_Q7_integer_count_label_orbit_and_geometry_transfer_verified',
        source_catalog_sha256=sha(SHARED_CATALOG), parent_fingerprint=inverse_leaf_fingerprint(parent),
        transitions=transitions, actual_new_carry_phase_reconstructed=True,
        fixed_parent_one_count_retirement_exclusion_transferred_by_fresh_RUP=checked,
        one_count_exclusion_scope='THIS35-port parent and7 output quotient classes;NOT general42-variable leaves.',
        old_fixed_S_Boolean_decomposition_exclusions_NOT_transferred=True,
        actual_new_label_structural_receipts_replayed=structural,
        catalog_mutated=False, uniform_linear_compiler_proved=False))
    print('LABEL_ORBIT_AND_INVARIANT_RUP_TRANSFER_VERIFIED', len(transitions), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
