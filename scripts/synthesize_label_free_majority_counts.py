"""Try majority readouts without prematurely fixing their integer count label."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.parity_majority_labels import synthesize, subset_cnf
from compiler.integer_count_range import prepare, verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, shared_leaf_rank, metrics)


def run(output):
    expected = '1856cbdca2cdaaf5b27324844490971a95474e66f4326c5d06958b4ab53467d0'
    if output.exists() or sha(SHARED_CATALOG) != expected:
        raise ValueError('fresh exact post-label-batch catalog required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(32768)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, carry = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    A = problem['A']
    affine = BinarySpan(((1 << len(B))-1, *columns))
    old_wires_path = ROOT/'research_results/compact_campaign_20261001/round2076/cosets.json'
    old_wires = json.loads(old_wires_path.read_bytes())
    if old_wires['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('prior Boolean-wire bank belongs to a different arithmetic chart')
    wire_masks = {int(row['mask']) for row in old_wires['wires']}
    report = dict(status='label_free_majority_counts_running', source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf), parent_fingerprint=inverse_leaf_fingerprint(parent),
        previous_wire_bank_sha256=sha(old_wires_path), complete_parent_rows=len(B),
        parent_variables=n, integer_labels_chosen_jointly=True, coefficient_cap_imposed=False,
        prior_wire_masks=len(wire_masks), new_wires=[], cases=[], candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    best = leaf
    for index, old in enumerate(payload['forms']):
        for constant_parity in (old[0] & 1, 1-(old[0] & 1)):
            parity = [constant_parity, *[v & 1 for v in old[1:]]]
            result = synthesize(problem, parity, seconds=4)
            case = dict(count_index=index, constant_parity=constant_parity, result=result)
            if result['forms'] is not None:
                new = result['count_form']
                if not verify(problem, tuple(v & 1 for v in old[1:]), new):
                    raise ValueError('joint majority count failed independent full-care parity/range replay')
                for form in result['forms']:
                    mask = sum((v & 1) << j for j, v in enumerate(form[1:]))
                    if mask and mask not in wire_masks:
                        wire_masks.add(mask)
                        report['new_wires'].append(dict(mask=mask, form=form, count_index=index,
                            constant_parity=constant_parity))
                forms = copy.deepcopy(payload['forms'])
                forms[index] = new
                point, gauge, rank = scored_candidate(parent, words, A, affine, carry, forms)
                if rank < shared_leaf_rank(best):
                    point = gauged_lift(point, gauge)
                    point['verification'] = verify_shared_leaf_certificate(point)
                    point['metrics'] = metrics(point)
                    if point['verification']['unit_pairs'] != 16384 or point['verification']['invalid_semantic_gap'] != 1:
                        raise ValueError('new label polynomial failed whole typed arithmetic replay')
                    best = point
                    report['candidate'] = point
                case['single_replacement_rank'] = list(rank)
            elif result['status'] == 'exact_THIS_parity_affine_Boolean_readouts_excluded':
                cnf, variables = subset_cnf(problem, parity, result['encoded_row_indices_in_order'])
                if len(cnf) != result['CNF_clauses'] or variables != result['CNF_variables']:
                    raise ValueError('label-free majority exclusion CNF is not independently reconstructible')
                case['fresh_RUP_replay'] = replay_rup(cnf, result['proof_lines'], variables)
            report['cases'].append(case)
            atomic_json(output, report)
            print('LABEL_FREE_MAJORITY', index, constant_parity, result['status'],
                  'new_wires', len(report['new_wires']), flush=True)
    report.update(status='finite_label_free_majority_count_synthesis_finished',
        total_wire_masks=len(wire_masks), seconds=time.monotonic()-started,
        physical_variable_reduction_found=False)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
