"""Test previously learned, untested twelve-input Boolean-affine charts.

This consumes the exact saved supports,not another cold L1 dictionary run.
Full primitive-cube positivity is an explicit stronger restriction.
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
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditional_scalar_charts import solve_graph
from scripts.search_all_retained_count import published_teacher_forms
from compiler.integer_safe_boolean_cells import extend_on_affine_forms, verify_integer_safe_substitution


def run(source, carry, roots, charts, output, *, seconds=40):
    import gurobipy as gp
    started = time.monotonic()
    if output.exists() or not 1 <= seconds <= 90:
        raise ValueError('fresh bounded saved-chart probe required')
    with np.load(source, allow_pickle=False) as data:
        A = data['A']; old = data['old']; teacher = data['teacher_forms']
        meta = json.loads(str(data['metadata']))
    bank = json.loads(roots.read_text()); saved = json.loads(charts.read_text())
    if (saved['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256'] != hashlib.sha256(carry.read_bytes()).hexdigest()
            or saved['root_bank_sha256'] != hashlib.sha256(roots.read_bytes()).hexdigest()
            or bank['source_problem_sha256'] != meta['problem_sha256']
            or not np.array_equal(published_teacher_forms(json.loads(carry.read_text()), A.shape[1]), teacher)
            or not np.array_equal(A @ teacher.T // 2, old)):
        raise ValueError('actual care, teacher, root dictionary, or chart binding changed')
    dictionary = [np.r_[1, np.zeros(A.shape[1]-1, dtype=np.int64)]]
    for row in bank['root_coefficients']:
        row = np.asarray(row, dtype=np.int64); values = A @ row
        if np.any((values != 0) & (values != 1)):
            raise ValueError('root is not Boolean on this actual care')
        if np.any(values != values[0]):
            dictionary.append(row)
    D = np.asarray(dictionary).T; V = A @ D
    result = dict(format='cryptoqubo.saved-twelve-input-charts.v1',
                  status='saved_chart_portfolio_unfinished_NOT_infeasibility',
                  source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
                  root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
                  chart_portfolio_sha256=hashlib.sha256(charts.read_bytes()).hexdigest(),
                  public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False,
                  queries=[])
    seen = set(); deadline = started + seconds; exhausted = True
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for query in saved['queries']:
            if query.get('input_count') != 12:
                continue
            if time.monotonic() >= deadline:
                exhausted = False
                break
            pair = query['pair']; mask = query['phase_mask']; axes = query['dictionary_indices']
            signature = (tuple(pair), mask, tuple(axes))
            if signature in seen:
                continue
            seen.add(signature)
            phi = np.asarray([mask >> j & 1 for j in range(A.shape[1])], dtype=np.int64)
            target = np.bitwise_xor.reduce(old[:, pair], axis=1) ^ (A @ phi % 2)
            separator = np.zeros(V.shape[1], dtype=np.int64)
            for i, c in query['exact_separator_coefficients']:
                separator[i] = c
            if (len(set(axes)) != 12 or 0 in axes
                    or not np.all((V @ separator) * (1 - 2 * target) >= 1)):
                raise ValueError('saved sparse separator failed exact replay')
            record = solve_graph(env, V[:, axes], target,
                                 min(10, max(.01, deadline-time.monotonic())), whole_cube=True)
            record.update(pair=pair, phase_mask=mask, dictionary_indices=axes)
            result['queries'].append(record)
            if record.get('coefficients'):
                forms = [(int(dictionary[i][0]), tuple(map(int, dictionary[i][1:])) + (0,)) for i in axes]
                forms.append((0, (0,) * (A.shape[1]-1) + (1,)))
                compiled, weights = extend_on_affine_forms(tuple(record['coefficients']), forms)
                record.update(input_forms=[dictionary[i].tolist() for i in axes],
                              native_coefficients=list(compiled), domain_weights=list(weights),
                              scalar_substitution_audit=verify_integer_safe_substitution(
                                  tuple(record['coefficients']), forms, compiled, weights))
                result['status'] = 'integer_safe_dictionary_chart_REQUIRES_native_compilation'
                break
            atomic_json(output, result)
    if exhausted and 'REQUIRES' not in result['status']:
        result['status'] = 'submitted_twelve_input_chart_portfolio_complete_NOT_general_infeasibility'
    result['seconds'] = time.monotonic() - started
    atomic_json(output, result)
    print(result['status'], 'queries', len(result['queries']), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'carry', 'roots', 'charts', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=40)
    args = parser.parse_args()
    run(args.source, args.carry, args.roots, args.charts, args.output, seconds=args.seconds)
