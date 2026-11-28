"""Joint one-hot label selection with exact additive whole-QUBO costs."""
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
from compiler.count_label_choice import prepare as prepare_cost, assemble
from compiler.integer_count_range import prepare, verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.certified_cell_gauge import gauged_lift
from scripts.transfer_next_count_templates import scored_candidate
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics, shared_leaf_rank)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != '3eb6a6d32e68259d9b78fe456e6d78712c0d0e68d4fbe021c5db5a7ac5632462':
        raise ValueError('fresh reviewed Q7 joint-choice source required')
    started = time.monotonic()
    source_path = ROOT/'research_results/compact_campaign_20261001/round2064/labels.json'
    if sha(source_path) != '370f5f2afec90c4ae0b4edbaeebeda928c32758a047fe7f5b97eeb41e4e96cda':
        raise ValueError('reviewed finite label pool changed')
    archive = ROOT/'research_results/compact_campaign_20261001/round2066/catalog_before_conditional_count_gain/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(archive) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
        raise ValueError('old source labels changed')
    leaf = compile_shared_inverse_leaf(32768)
    payload = leaf['affine_port_lift']
    if payload.get('post_transforms'):
        raise ValueError('this cost scout requires the reviewed simple complement source')
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, columns, carry = chart(parent)
    words = np.asarray(words, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine = BinarySpan(((1 << len(B))-1, *columns))
    problem = prepare(B)
    if parent['auxiliary_bits']:
        raise ValueError('this fixed-width source family requires no hidden parent auxiliaries')
    original = next(p for p in json.loads(archive.read_bytes())['entries'] if p['modulus'] == 32768)
    if inverse_leaf_fingerprint(original['affine_port_lift']['parent']) != inverse_leaf_fingerprint(parent):
        raise ValueError('label pool belongs to a different raw parent')
    pools = [[f] for f in original['affine_port_lift']['forms']]
    saved = json.loads(source_path.read_bytes())
    for row in saved['records']:
        if row['result']['form'] is not None:
            pools[row['count_index']].append(row['result']['form'])
    for j, form in enumerate(payload['forms']):
        pools[j].append(form)
        pools[j] = [list(f) for f in dict.fromkeys(map(tuple, pools[j]))]
        parity = tuple(v & 1 for v in form[1:])
        if any(not verify(problem, parity, f) for f in pools[j]):
            raise ValueError('pooled label failed independent actual-parent range/parity replay')
    # This fixed family cannot acquire the equal-L/R tie-break:the right
    # decoder has strictly more zero weights,even at the maximum left count.
    if sum(w == 0 for w in parent['left_weights']) >= sum(w == 0 for w in parent['right_weights'])+len(pools):
        raise ValueError('equal-radix tie-break is not certified fixed in this family')
    anchor = payload.get('coordinate_complement', 0) & ((1 << n)-1)
    if anchor not in set(map(int, words)):
        raise ValueError('published parent gauge is not in the complete parent zero chart')
    cost = prepare_cost(parent, pools, anchor)
    warm = [pool.index(form) for pool, form in zip(pools, payload['forms'])]
    current = assemble(cost, warm)
    if (current['gauge'] != payload.get('coordinate_complement', 0)
            or current['coefficients'] != list(leaf['coefficients'])):
        raise ValueError('additive one-hot costs do not reconstruct the actual published Q7 polynomial')
    base, F = cost['base'], cost['matrix']
    active = np.flatnonzero((base != 0) | np.any(F != 0, axis=1))
    report = dict(status='joint_count_label_choice_running', source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf), parent_fingerprint=inverse_leaf_fingerprint(parent),
        finite_label_pool_sha256=sha(source_path), pool_sizes=list(map(len, pools)),
        complete_parent_rows=len(B), one_hot_choices=F.shape[1], active_coefficients=len(active),
        fixed_parent_zero_anchor=anchor, published_polynomial_exactly_reconstructed=True,
        equal_radix_tiebreak_fixed_non_equal=True, candidate=None, catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    import gurobipy as gp
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model('joint_finite_count_labels', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.TimeLimit = 25
            model.Params.SoftMemLimit = .7
            y = model.addMVar(F.shape[1], vtype=gp.GRB.BINARY)
            cap = model.addVar(lb=0, ub=7, vtype=gp.GRB.INTEGER)
            nz = model.addMVar(len(active), vtype=gp.GRB.BINARY)
            absolute = model.addMVar(len(active), lb=0, ub=7)
            for group in cost['groups']:
                model.addConstr(y[group].sum() == 1)
            q = base[active]+F[active]@y
            model.addConstr(q <= cap)
            model.addConstr(q >= -cap)
            model.addConstr(q <= 7*nz)
            model.addConstr(q >= -7*nz)
            model.addConstr(absolute >= q)
            model.addConstr(absolute >= -q)
            model.setObjectiveN(cap, index=0, priority=3, abstol=0, reltol=0)
            model.setObjectiveN(nz.sum(), index=1, priority=2, abstol=0, reltol=0)
            model.setObjectiveN(absolute.sum(), index=2, priority=1, abstol=0, reltol=0)
            start = np.zeros(F.shape[1])
            start[current['selected_global_columns']] = 1
            y.Start = start
            cap.Start = 7
            nz.Start = np.asarray(current['coefficients'])[active] != 0
            absolute.Start = np.abs(np.asarray(current['coefficients'])[active])
            model.optimize()
            report.update(solver_status=int(model.Status), solutions=int(model.SolCount),
                          solver_seconds=float(model.Runtime), global_coefficient_optimality_proved=False)
            if model.SolCount:
                values = np.rint(y.X).astype(np.int64)
                if np.max(np.abs(y.X-values)) > 1e-5 or np.any((values != 0) & (values != 1)):
                    raise ValueError('one-hot incumbent is not an exact Boolean vector')
                selection = []
                for group in cost['groups']:
                    chosen = [j for j, column in enumerate(group) if values[column]]
                    if len(chosen) != 1:
                        raise ValueError('one-hot incumbent selects an invalid label count')
                    selection.append(chosen[0])
                chosen = assemble(cost, selection)
                q = np.asarray(chosen['coefficients'])
                score = [int(np.max(np.abs(q))), int(np.count_nonzero(q)), int(np.sum(np.abs(q)))]
                if score[0] > round(cap.X) or score[0] > 7:
                    raise ValueError('integer-replayed one-hot polynomial exceeds the claimed cap')
                report.update(selected_options=selection, exact_fixed_anchor_score=score,
                              selected_forms=chosen['forms'])
                point, gauge, rank = scored_candidate(parent, words, A, affine, carry, chosen['forms'])
                point = gauged_lift(point, gauge)
                if shared_leaf_rank(point) != rank:
                    raise ValueError('independent reconstructed rank differs from zero-gauge score')
                if shared_leaf_rank(point) < shared_leaf_rank(leaf):
                    point['verification'] = verify_shared_leaf_certificate(point)
                    point['metrics'] = metrics(point)
                    if point['verification']['unit_pairs'] != 16384 or point['verification']['invalid_semantic_gap'] != 1:
                        raise ValueError('joint-label winner failed whole typed arithmetic/gap replay')
                    report['candidate'] = point
                report['best_replayed_rank'] = list(rank)
    report.update(status='finite_joint_count_label_choice_finished', seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('JOINT_COUNT_LABEL_CHOICE', report.get('exact_fixed_anchor_score'),
          report.get('best_replayed_rank'), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
