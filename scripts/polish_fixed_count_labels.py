"""Optimize finite dyadic lift labels,not physical width or count parities.

The geometry fixes odd coefficient masks,not their integer0..3 labels.
Enumerate alternative binary-minor labels and rebuild the SAME-size leaf;
the affine carry phase and both readouts are recomputed independently.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare, verify
from compiler.lazy_binary_minor_range import solve
from compiler.binary_minor_count_range import binary_problem
from compiler.zero_chart_dyadic_lift import chart
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, verify_shared_leaf_certificate, shared_leaf_rank, metrics)


def run(output, modulus, seconds, current_catalog=False):
    expected_catalog = ('3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462' if current_catalog else
                        'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4')
    if current_catalog and modulus != 16384:
        raise ValueError('fresh current-catalog mode is reviewed only for the unchanged16384 source')
    if (output.exists() or modulus not in (16384, 32768) or not 20 <= seconds <= 160
            or sha(SHARED_CATALOG) != expected_catalog):
        raise ValueError('fresh bounded reviewed count-label portfolio required')
    started = time.monotonic()
    source = compile_shared_inverse_leaf(modulus)
    payload = source['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, carry = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    problem = prepare(B)
    forms = copy.deepcopy(payload['forms'])
    data, exclusions = [], []
    for form in forms:
        canonical = [3-form[0], *[-v for v in form[1:]]] if form[0] % 2 else form
        parity = tuple(v & 1 for v in form[1:])
        if not verify(problem, parity, canonical):
            raise ValueError('initial canonical label lost full-care count range')
        info = binary_problem(problem, parity)
        minor = (A@np.asarray(canonical, dtype=np.int64))[problem['minor_rows']]
        bits = (minor-info['minor_low'])//2
        if np.any(minor-info['minor_low'] != 2*bits) or np.any((bits != 0) & (bits != 1)):
            raise ValueError('source label is not an exact Boolean-minor word')
        data.append(parity)
        exclusions.append([tuple(map(int, bits))])
    baseline_rank = shared_leaf_rank(source)
    best_rank, best_point = baseline_rank, source
    report = dict(status='fixed_count_label_portfolio_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(source),
        physical_variables=source['variables'], parent_variables=n, care_rows=len(B),
        fixed_count_masks=[sum(v << i for i, v in enumerate(p)) for p in data],
        source_rank=list(baseline_rank), records=[], improvements=[], candidate=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    search_started = time.monotonic()
    pools = [[] for _ in forms]
    order = sorted(range(len(forms)), key=lambda i: (-sum(map(abs, forms[i][1:])), i))
    for pass_number in range(2):
        for index in order:
            if time.monotonic()-search_started >= seconds:
                break
            best_axis = None
            candidates = []
            if pass_number == 0:
                for attempt in range(10):
                    left = seconds-(time.monotonic()-search_started)
                    if left < .2:
                        break
                    result = solve(problem, data[index], seconds=min(2, left),
                                   excluded_minor_words=exclusions[index])
                    lines = result.pop('proof_lines', None)
                    if lines is not None:
                        path = output.with_name(output.stem+'.axis'+str(index)+'.remaining.drup')
                        path.write_text('\n'.join(lines)+'\n')
                        result.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
                    record = dict(pass_number=pass_number, count_index=index, attempt=attempt,
                                  excluded_labels=[list(w) for w in exclusions[index]], result=result)
                    report['records'].append(record)
                    if result['form'] is None:
                        break
                    word = tuple(result['minor_high_bits'])
                    if word in exclusions[index] or not verify(problem, data[index], result['form']):
                        raise ValueError('label enumeration repeated or failed full-care integer replay')
                    exclusions[index].append(word)
                    pools[index].append(result['form'])
                    candidates.append(result['form'])
                    atomic_json(output, report)
            else:
                candidates = pools[index]
            for replacement in candidates:
                if time.monotonic()-search_started >= seconds:
                    break
                trial_forms = copy.deepcopy(forms)
                trial_forms[index] = replacement
                point, gauge, rank = scored_candidate(parent, words, A, affine, carry, trial_forms)
                if rank < best_rank and (best_axis is None or rank < best_axis[0]):
                    best_axis = (rank, point, gauge, replacement)
            if best_axis is not None:
                best_rank, point, gauge, replacement = best_axis
                forms[index] = replacement
                best_point = gauged_lift(point, gauge)
                report['improvements'].append(dict(pass_number=pass_number, index=index,
                    rank=list(best_rank), form=replacement, gauge=gauge))
                print('COUNT_LABEL_GAIN', modulus, index, best_rank, flush=True)
            atomic_json(output, report)
    if best_rank < baseline_rank:
        best_point['verification'] = verify_shared_leaf_certificate(best_point)
        best_point['metrics'] = metrics(best_point)
        if (shared_leaf_rank(best_point) != best_rank or best_point['variables'] != source['variables']
                or best_point['verification']['unit_pairs'] != modulus//2):
            raise ValueError('optimized label portfolio failed whole typed arithmetic replay')
        report['candidate'] = best_point
    report.update(status='finite_fixed_count_label_portfolio_finished', best_rank=list(best_rank),
                  seconds=time.monotonic()-started, search_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('COUNT_LABEL_PORTFOLIO_DONE', modulus, best_rank, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--modulus', type=int, default=32768)
    p.add_argument('--seconds', type=float, default=120)
    p.add_argument('--current-catalog', action='store_true')
    args = p.parse_args()
    run(args.output, args.modulus, args.seconds, args.current_catalog)
