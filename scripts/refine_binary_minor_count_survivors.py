"""Revisit actual geometric survivors with a strong binary-minor LP/SAT.

BDD variables are solver encoding variables, NOT physical QUBO auxiliaries.
Only the recovered integer-affine count forms would enter a new leaf.
"""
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
from compiler.binary_minor_count_range import solve
from compiler.integer_count_range import prepare, verify
from compiler.affine_count_circuit import literal
from scripts.probe_lazy_count_band import count_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, verify_shared_leaf_certificate, inverse_leaf_fingerprint


def run(output, seconds=80):
    if output.exists() or not 10 <= seconds <= 120:
        raise ValueError('fresh bounded binary-minor survivor replay required')
    source = ROOT/'research_results/compact_campaign_20261001/round2012/roots.json'
    saved = json.loads(source.read_bytes())
    if saved['source_sha256'] != sha(SHARED_CATALOG) or saved['source_modulus'] != 16384:
        raise ValueError('survivor catalog source changed')
    published = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 16384)
    payload = published['affine_port_lift']
    parent, cells = payload['parent'], payload['cells']
    if inverse_leaf_fingerprint(parent) != saved['source_parent_fingerprint']:
        raise ValueError('geometric survivors use a different parent frame')
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    if problem['denominator'] != 1:
        raise ValueError('actual survivor chart is not unimodular')
    counts = count_columns(cells, B)
    affine = BinarySpan(((1 << len(B))-1, *(bit_column(B[:, i]) for i in range(n))))
    known = {}
    for cell in cells:
        form = np.zeros(n+1, dtype=np.int64)
        for j, p in enumerate(cell['inputs']):
            p = literal(p, cell['phase'] >> j & 1)
            form[0] += p['constant']
            for i, v in p['terms']:
                form[i+1] += v
        mask = sum((int(v) & 1) << i for i, v in enumerate(form[1:]))
        actual = tuple(map(int, form))
        if not verify(problem, tuple(mask >> i & 1 for i in range(n)), actual):
            raise ValueError('known count changed')
        known[mask] = dict(status='existing_exact_count_form', form=list(actual))
    needed = sorted({m for seed in saved['geometry_seeds'] for m in seed['parity_masks'] if m not in known},
                    key=lambda m: (m.bit_count(), m))
    report = dict(status='binary_minor_survivor_replay_running',
        geometry_source_sha256=sha(source), parent_fingerprint=inverse_leaf_fingerprint(parent),
        modulus=16384, parent_variables=n, complete_care_rows=len(B),
        required_unknown_masks=needed, records=[], winner=None,
        Boolean_minor_and_BDD_variables_NOT_physical_QUBO_auxiliaries=True,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    start = time.monotonic()
    for mask in needed:
        left = seconds-(time.monotonic()-start)
        if left < .2:
            break
        result = solve(problem, tuple(mask >> i & 1 for i in range(n)), seconds=min(7, left))
        proof = result.pop('proof_lines', None)
        if proof is not None:
            path = output.with_name(output.stem+'.mask'+str(mask)+'.drup')
            path.write_text('\n'.join(proof)+'\n')
            result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        known[mask] = result
        report['records'].append(dict(parity_mask=mask, result=result))
        for seed in saved['geometry_seeds']:
            masks = seed['parity_masks']
            if not all(m in known and known[m]['form'] is not None for m in masks):
                continue
            forms = [known[m]['form'] for m in masks]
            selected = seed['selected']
            parity = np.zeros(len(B), dtype=np.int64)
            for form in forms:
                parity ^= (problem['A']@np.asarray(form, dtype=np.int64))//2
            remainder, phase = affine.reduce(bit_column(parity ^ (sum(counts[i] for i in selected) % 2)))
            if remainder:
                raise ValueError('integer forms do not replay the complete carry identity')
            report['winner'] = dict(integer_forms=forms, selected=selected,
                affine_phase=[phase >> i & 1 for i in range(n+1)],
                original_high_lift_phase=payload['phase'],
                predicted_variables=n+len(cells)-len(selected)+len(forms)+1,
                requires_typed_whole_leaf_compilation=True)
            break
        atomic_json(output, report)
        if report['winner'] is not None:
            break
    report.update(status='finite_binary_minor_survivor_replay_finished', seconds=time.monotonic()-start,
                  every_required_mask_processed=len(report['records']) == len(needed))
    atomic_json(output, report)
    print('BINARY_MINOR_SURVIVORS', report['winner'], 'masks', len(report['records']), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=80)
    args = p.parse_args()
    run(args.output, args.seconds)
