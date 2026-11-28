"""Resynthesize a finite inverse leaf on an explicitly restricted graph.

Source coefficients may change, unlike the fixed-body linear-guard test.
All counted ports and arithmetic decoders stay unchanged. Unbounded real
feasibility precedes norm minimization and integer recovery. A restricted
numeric negative is never a global nonexistence result. No catalog writes.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.search_offset_routed_inverse_leaf import offset_geometry, wrap_offset
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle, rows
from scripts.search_copy_routing_linear_guard import template
from scripts.resume_offset_routed_integer import bounded_integer_point
from scripts.polish_streaming_fixed_leaf import atomic_json, score


def square_body_edges(edges, variables, offsets):
    """One graph square; counted offset stars are not intermediate vertices."""
    result = set(edges)
    neighbors = {i: set() for i in range(variables) if i not in offsets}
    for i, j in edges:
        if i not in offsets and j not in offsets:
            neighbors[i].add(j)
            neighbors[j].add(i)
    for adjacent in neighbors.values():
        result.update(combinations(sorted(adjacent), 2))
    return result


def support_columns(case, kind, *, frontier=False):
    """Keep all unary terms, source edges, offset stars, and optional routes.

    The two-hop closure excludes offset ports: their stars would otherwise
    turn the square of the graph into a clique, silently removing the test.
    Every template contains the exact unbounded-feasible source polynomial.
    """
    if kind not in ('source', 'routed', 'two-hop', 'source-two-hop', 'full'):
        raise ValueError('explicit finite graph family required')
    n = case['width']
    maximum_width=32 if frontier and case.get('state_split') else 30 if frontier else 26
    if n > maximum_width or len(case['seed']) != n*(n+1)//2+1:
        raise ValueError('finite existing half-cube geometry required')
    offsets = set(case['offset_one_ports'])
    if len(offsets) != 2 or offsets != {n-2, n-1}:
        raise ValueError('two final counted offset ports required')
    pairs = tuple(combinations(range(n), 2))
    edges = {ij for ij, value in zip(pairs, case['seed'][n:-1]) if value}
    if kind=='full':edges=set(pairs)
    edges.update(ij for ij in pairs if offsets.intersection(ij))
    if kind in ('routed', 'two-hop'):
        for port in ('extra', 'right'):
            base, _, _ = template(case, port)
            edges.update(ij for ij, value in zip(pairs, base[n:-1]) if value)
    if kind in ('two-hop', 'source-two-hop'):
        edges = square_body_edges(edges, n, offsets)
    selected = (*range(n), *(n+i for i, ij in enumerate(pairs) if ij in edges), len(case['seed'])-1)
    if len(set(selected)) != len(selected) or any(v and i not in selected for i, v in enumerate(case['seed'])):
        raise AssertionError('graph restriction lost the exact feasible source')
    return tuple(selected)


def expand_point(values, columns, full_width):
    if len(values) != len(columns) or len(set(columns)) != len(columns):
        raise ValueError('one coefficient for each distinct graph column required')
    if any(type(i) is not int or not 0 <= i < full_width for i in columns):
        raise ValueError('bounded graph column indices required')
    result = np.zeros(full_width, dtype=np.asarray(values).dtype)
    result[list(columns)] = values
    return result


def run(output, kind='routed', seconds=140, checkpoint=None):
    import gurobipy as gp
    if not 1 <= seconds <= 180:
        raise ValueError('finite 180-second experiment required')
    start = time.monotonic()
    deadline = start+seconds
    case = offset_geometry(2048, extra_coordinates='first')
    oracle = HalfCubeOracle(case)
    columns = support_columns(case, kind)
    _, zeroF, _ = rows(case, case['selected'])
    master = set(case['selected'])
    master.update(w ^ (1 << i) for w in case['selected'] for i in range(case['width']))
    if checkpoint is not None:
        persisted = json.loads(checkpoint.read_text())
        if (persisted.get('modulus') != case['modulus'] or
            tuple(persisted.get('seed_core_coefficients', ())) != tuple(case['seed'])):
            raise ValueError('same exact counted geometry required for learned cuts')
        master.update(map(int, persisted['master_words']))
    if len(master) > 20000 or any(w < 0 or w >= 1 << case['width'] for w in master):
        raise ValueError('finite exact cut-word guard exceeded')
    bad, audit = oracle.scan(case['seed'], exact=True)
    if bad:
        raise AssertionError('unbounded-feasible source failed independent integer replay')
    bestq = tuple(case['seed'])
    best = wrap_offset(case, bestq, audit)
    baseline = score(best['coefficients'])
    stages = []
    reason = 'deadline'
    relaxed = None
    radius_value = None

    def save():
        report = dict(format='cryptoqubo.offset-routed-inverse-leaf.v1', modulus=2048,
            status='verified_Q2' if score(best['coefficients'])[0] <= 2 else 'no_new_Q2_certificate',
            stop_reason=reason, seed_source=case['source'], extra_coordinates='first',
            seed_core_coefficients=case['seed'], best_core_coefficients=bestq,
            core_variables=case['width'], actual_disjoint_variables=best['existing_variables'],
            baseline_score=baseline, best_score=score(best['coefficients']), best_certificate=best,
            graph_family=kind, graph_columns=columns, free_coefficients=len(columns),
            full_quadratic_coefficients=len(case['seed']), master_words=sorted(master),
            numeric_coefficients=tuple(map(float, relaxed)) if relaxed is not None else None,
            numeric_radius=radius_value, stages=stages, seconds=time.monotonic()-start,
            all_offsets_counted=True, exact_UNSAT_proved=False, public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,
            scope='Fixed arithmetic chart and retained complete unit witnesses; restricted interaction support only.')
        atomic_json(output, report)
        return report

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model('restricted_graph_free_source_coefficients', env=env) as model:
            model.Params.Threads = 1
            model.Params.SoftMemLimit = .75
            model.Params.Method = 1
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            w = model.addMVar(len(columns), lb=-gp.GRB.INFINITY)
            w.Start = np.asarray(case['seed'])[list(columns)]

            def add_words(words):
                _, F, bounds = rows(case, words)
                model.addMConstr(F[:, columns].astype(float), w, gp.GRB.GREATER_EQUAL, bounds.astype(float))

            add_words(sorted(master))
            model.addMConstr(zeroF[:, columns].astype(float), w, gp.GRB.EQUAL, np.zeros(len(zeroF)))
            model.setObjective(0)
            model.Params.TimeLimit = 3
            model.optimize()
            stages.append(dict(stage='unbounded_feasibility_first', numeric_status=int(model.Status),
                source_complete_integer_audit=audit))
            if model.Status == gp.GRB.INFEASIBLE:
                raise AssertionError('restricted support rejected its exact feasible seed')
            radius = model.addVar(lb=0)
            model.addConstr(w <= radius)
            model.addConstr(w >= -radius)
            model.setObjective(radius, gp.GRB.MINIMIZE)
            while time.monotonic() < deadline:
                model.Params.TimeLimit = min(4., max(.01, deadline-time.monotonic()))
                model.optimize()
                stage = dict(stage='real_graph_norm', numeric_status=int(model.Status), master_rows=len(master))
                stages.append(stage)
                if not model.SolCount:
                    reason = 'restricted_numeric_solver_unresolved'
                    break
                relaxed = expand_point(w.X, columns, len(case['seed']))
                radius_value = float(radius.X)
                stage['numeric_radius'] = radius_value
                bad, audit = oracle.scan(relaxed, deadline=deadline)
                if bad is None:
                    reason = 'oracle_deadline'
                    break
                if bad:
                    novel = sorted(set(bad)-master)
                    if not novel:
                        reason = 'numeric_repeat'
                        break
                    master.update(novel)
                    if len(master) > 20000:
                        reason = 'finite_master_guard'
                        break
                    add_words(novel)
                    continue
                stage['complete_numeric_cube'] = audit
                reason = 'restricted_real_point_above2_not_exact_UNSAT'
                save()
                if radius_value > 2+1e-7:
                    break
                hint = relaxed[list(columns)]
                while time.monotonic() < deadline:
                    _, F, bounds = rows(case, sorted(master))
                    point, integer_stage = bounded_integer_point(F[:, columns], bounds, zeroF[:, columns], hint,
                        'gurobi-nearest', min(25., max(.01, deadline-time.monotonic())))
                    stages.append(dict(stage='nearest_integer_on_supported_LP_face', **integer_stage))
                    if point is None:
                        reason = 'supported_integer_recovery_unresolved'
                        break
                    q = expand_point(point, columns, len(case['seed'])).astype(np.int64)
                    if np.any(F.astype(np.int64)@q < bounds) or np.any(zeroF.astype(np.int64)@q):
                        raise AssertionError('integer candidate failed exact master replay')
                    bad, audit = oracle.scan(q, exact=True, deadline=deadline)
                    if bad is None:
                        reason = 'oracle_deadline'
                        break
                    if not bad:
                        candidate = wrap_offset(case, tuple(map(int, q)), audit)
                        if score(candidate['coefficients']) < score(best['coefficients']):
                            bestq, best = tuple(map(int, q)), candidate
                        reason = 'verified_supported_Q2'
                        break
                    novel = sorted(set(bad)-master)
                    if not novel:
                        raise AssertionError('integer oracle and supported master disagree')
                    master.update(novel)
                    if len(master) > 20000:
                        reason = 'finite_master_guard'
                        break
                    hint = point
                break
    report = save()
    print(dict(status=report['status'], reason=reason, graph=kind,
        free_coefficients=len(columns), numeric_radius=radius_value,
        best=report['best_score'], seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--graph', choices=('source', 'routed', 'two-hop'), default='routed')
    p.add_argument('--seconds', type=float, default=140)
    p.add_argument('--checkpoint', type=Path)
    a = p.parse_args()
    run(a.output, a.graph, a.seconds, a.checkpoint)
