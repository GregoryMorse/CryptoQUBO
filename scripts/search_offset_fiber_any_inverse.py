"""Release teacher zeros across COMPLETE arithmetic fibers, not a proxy.

Every inverse prefix must retain at least one zero-energy representative.
Gurobi selection variables exist ONLY during coefficient synthesis; they are
not bits in the emitted QUBO. All counted offset faces and all active binary
assignments are subsequently checked with exact integers. Finite widths only.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry, wrap_offset
from scripts.search_routed_copy_inverse_leaf import rows, HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import score, atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def arithmetic_fibers(case):
    """Enumerate every L code for each distinct low odd R prefix.

    No prime-field logs or Sidon requirement. Enumeration uses at most65536
    left codes and128 right codes, never a complete2^25 feature matrix.
    """
    old = case['unpinned_case']
    na = old['left_active']
    nr = old['width'] - na
    m = case['modulus']
    if m not in (1024, 2048) or na > 16 or nr > 7:
        raise ValueError('finite complete arithmetic-fiber guard exceeded')
    sums = np.asarray([old['left_offset']], dtype=np.int64)
    for weight in old['left_weights'][:na]:
        sums = np.concatenate((sums, (sums + weight) % m))
    by_value = {}
    for word, value in enumerate(sums):
        by_value.setdefault(int(value) % m, []).append(word)
    offset_mask = (1 << old['width']) | (1 << (old['width'] + 1))
    groups = []
    prefixes = set()
    for rword in range(1 << nr):
        right = (old['right_offset'] + sum(
            weight for j, weight in enumerate(old['right_weights'][na:])
            if rword >> j & 1)) % m
        if right % 2 != 1 or right % (m // 8) in prefixes:
            raise AssertionError('right codes do not give distinct odd prefixes')
        prefixes.add(right % (m // 8))
        group = tuple(lword | (rword << na) | offset_mask
                      for lword in by_value.get(pow(right, -1, m), ()))
        if not group:
            raise AssertionError('arithmetic fiber missing an inverse prefix')
        groups.append(group)
    if prefixes != set(range(1, m // 8, 2)):
        raise AssertionError('arithmetic fibers do not cover every odd prefix')
    pool = tuple(word for group in groups for word in group)
    if len(pool) > 8192 or len(set(pool)) != len(pool):
        raise ValueError('finite independent arithmetic pool required')
    if np.any(rows(case, pool)[2]):
        raise AssertionError('enumerated inverse fiber has an invalid word')
    return tuple(groups)


def selected_zeros(case, q, groups, requested=None):
    """Check exactly one true zero per complete group before composing.

    Reported representatives are independently revalidated during publication.
    If none are supplied, choose a deterministic zero from each group.
    """
    if len(q) != len(case['seed']) or any(int(v) != v for v in q):
        raise ValueError('integer quadratic vector of the actual width required')
    if sum(map(abs, map(int, q))) >= 2**60:
        raise ValueError('exact energy overflow guard')
    q = np.asarray(q, dtype=np.int64)
    if requested is not None:
        if any(int(w) != w for w in requested) or len(requested) != len(groups):
            raise ValueError('one exact representative per arithmetic group required')
        chosen = tuple(map(int, requested))
        if any(word not in group for word, group in zip(chosen, groups)):
            raise ValueError('selected representative is outside its true arithmetic fiber')
        _, F, bounds = rows(case, chosen)
        if np.any(bounds) or np.any(F.astype(np.int64) @ q):
            raise ValueError('arithmetic representatives must be true zero-energy words')
        return chosen
    chosen = []
    for group in groups:
        _, F, bounds = rows(case, group)
        zero = [word for word, energy, b in zip(group, F.astype(np.int64) @ q, bounds)
                if not b and energy == 0]
        if not zero:
            raise ValueError('one or more arithmetic groups has no zero')
        chosen.append(min(zero))
    return tuple(chosen)


def any_integer_point(F, bounds, poolF, groups, hint, seconds, objective='nearest', coefficient_cap=2,
                      fixed_zeroF=None):
    """Bounded integer coefficients plus one-of-each-fiber indicator clauses."""
    import gurobipy as gp
    F = np.asarray(F); bounds = np.asarray(bounds); poolF = np.asarray(poolF)
    hint = np.asarray(hint, dtype=float)
    fixed_zeroF=(np.empty((0,F.shape[1] if F.ndim==2 else 0),dtype=np.int8)
                 if fixed_zeroF is None else np.asarray(fixed_zeroF))
    if (F.ndim != 2 or poolF.ndim != 2 or bounds.ndim != 1 or hint.ndim != 1 or
        not 1 <= F.shape[1] <= 326 or poolF.shape[1] != F.shape[1] or
        len(F) > 20000 or len(poolF) > 8192 or len(F) != len(bounds) or
        len(hint) != F.shape[1] or not np.all(np.isfinite(hint)) or
        np.any((F != 0) & (F != 1)) or np.any((poolF != 0) & (poolF != 1)) or
        np.any((bounds != 0) & (bounds != 1)) or not 0 < seconds <= 45 or
        objective not in ('nearest', 'sparse') or type(coefficient_cap) is not int or not 2<=coefficient_cap<=32 or
        fixed_zeroF.ndim!=2 or fixed_zeroF.shape[1]!=F.shape[1] or len(fixed_zeroF)>1024 or
        np.any((fixed_zeroF!=0)&(fixed_zeroF!=1))):
        raise ValueError('finite exact coefficient-fiber model required')
    indices = tuple(tuple(g) for g in groups)
    if (not 1 <= len(indices) <= 128 or any(not g for g in indices) or
        any(type(i) is not int for group in indices for i in group) or
        sorted(i for group in indices for i in group) != list(range(len(poolF)))):
        raise ValueError('groups must partition the bounded row pool exactly')
    n = F.shape[1]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model('complete_fiber_ANY_integer', env=env) as model:
            model.Params.Threads = 1; model.Params.SoftMemLimit = 1
            model.Params.TimeLimit = seconds; model.Params.MIPFocus = 1
            model.Params.IntFeasTol = 1e-9; model.Params.FeasibilityTol = 1e-9
            cap=coefficient_cap
            q = model.addMVar(n, lb=-cap, ub=cap, vtype=gp.GRB.INTEGER)
            model.addMConstr(F.astype(float), q, gp.GRB.GREATER_EQUAL, bounds.astype(float))
            model.addMConstr(poolF.astype(float), q, gp.GRB.GREATER_EQUAL, np.zeros(len(poolF)))
            if len(fixed_zeroF):
                model.addMConstr(fixed_zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(fixed_zeroF)))
            selected = model.addMVar(len(poolF), vtype=gp.GRB.BINARY)
            for i, row in enumerate(poolF):
                model.addGenConstrIndicator(selected[i], True, row.astype(float) @ q, gp.GRB.EQUAL, 0.)
            for group in indices:
                model.addConstr(selected[list(group)].sum() >= 1)
            if objective == 'nearest':
                distance = model.addMVar(n, lb=0)
                model.addConstr(distance >= q - hint); model.addConstr(distance >= hint - q)
                model.setObjective(distance.sum(), gp.GRB.MINIMIZE)
            else:
                used = model.addMVar(n, vtype=gp.GRB.BINARY)
                absolute = model.addMVar(n, lb=0, ub=cap)
                model.addConstr(q <= cap * used); model.addConstr(q >= -cap * used)
                model.addConstr(absolute >= q); model.addConstr(absolute >= -q)
                model.setObjective((cap * n + 1) * used.sum() + absolute.sum(), gp.GRB.MINIMIZE)
            q.Start = np.clip(np.rint(hint), -cap, cap)
            # A valid warm hint is accepted directly; invalid starts only guide
            # the solve and can NEVER become certificates without full replay.
            if np.all(hint == np.rint(hint)) and np.max(np.abs(hint)) <= cap:
                energies = poolF.astype(np.int64) @ hint.astype(np.int64)
                selected.Start = (energies == 0).astype(float)
            model.optimize()
            point = tuple(map(int, np.rint(q.X))) if model.SolCount else None
            return point, dict(numeric_status=int(model.Status), solutions=int(model.SolCount),
                nodes=float(model.NodeCount), runtime=float(model.Runtime),
                coefficient_variables=n, arithmetic_selector_variables=len(poolF),
                emitted_QUBO_auxiliary_bits=0, exact_UNSAT_proved=False)


def run(modulus, output, seconds=120, checkpoint=None, warm_certificate=None, objective='nearest'):
    if not 1 <= seconds <= 150 or objective not in ('nearest', 'sparse'):
        raise ValueError('finite continuation budget and objective required')
    start = time.monotonic(); deadline = start + seconds
    source = None; data = None
    if checkpoint is not None:
        data = json.loads(checkpoint.read_text())
        if (data.get('format') != 'cryptoqubo.offset-routed-relaxation.v1' or
            data.get('integer_certificate') or data['modulus'] != modulus):
            raise ValueError('same-modulus explicit numerical checkpoint required')
        source = data['seed_source']; source['verification'] = verify_shared_leaf(source)
    case = offset_geometry(modulus, source)
    if data and (tuple(data['seed_core_coefficients']) != tuple(case['seed']) or
                 data['core_variables'] != case['width']):
        raise ValueError('immutable checkpoint geometry changed')
    groups = arithmetic_fibers(case)
    pool = tuple(word for group in groups for word in group)
    index_groups = []; cursor = 0
    for group in groups:
        index_groups.append(tuple(range(cursor, cursor + len(group)))); cursor += len(group)
    _, poolF, _ = rows(case, pool)
    master = set(pool) | set(case['selected'])
    master.update(w ^ (1 << i) for w in case['selected'] for i in range(case['width']))
    master.update(map(int, np.random.default_rng(399).choice(1 << case['width'], 512, replace=False)))
    if data:
        master.update(map(int, data['master_words']))
    if len(master) > 20000 or any(w < 0 or w >= 1 << case['width'] for w in master):
        raise ValueError('finite exact cut-word guard')
    oracle = HalfCubeOracle(case)
    bad, audit = oracle.scan(case['seed'], exact=True)
    if bad:
        raise AssertionError('feasibility-first seed failed exact full-cube audit')
    bestq = case['seed']; best_selected = selected_zeros(case, bestq, groups)
    best = wrap_offset(dict(case, selected=best_selected), bestq, audit)
    baseline = score(best['coefficients'])
    hint = data['numeric_coefficients'] if data else bestq
    if warm_certificate is not None:
        warm = json.loads(warm_certificate.read_text())
        if (warm.get('format') != 'cryptoqubo.offset-routed-inverse-leaf.v1' or
            warm['modulus'] != modulus or tuple(warm['seed_core_coefficients']) != tuple(case['seed'])):
            raise ValueError('same-geometry verified warm leaf required')
        point = warm['best_core_coefficients']
        selected = selected_zeros(case, point, groups)
        bad, audit = oracle.scan(point, exact=True)
        if bad:
            raise AssertionError('warm leaf failed independent arithmetic replay')
        best_case = dict(case, selected=selected)
        bestq = tuple(map(int, point)); best = wrap_offset(best_case, bestq, audit)
        best_selected = selected; hint = bestq
    stages = []; reason = 'deadline'
    while time.monotonic() < deadline:
        _, F, bounds = rows(case, sorted(master))
        point, stage = any_integer_point(F, bounds, poolF, index_groups, hint,
            min(40., max(.01, deadline - time.monotonic())), objective)
        stage.update(master_rows=len(master)); stages.append(stage)
        if point is None:
            reason = 'restricted_ANY_model_unresolved_or_negative_not_global_UNSAT'; break
        q = np.asarray(point, dtype=np.int64)
        if np.any(F.astype(np.int64) @ q < bounds) or np.any(poolF.astype(np.int64) @ q < 0):
            raise AssertionError('integer ANY master replay failed')
        selected = selected_zeros(case, point, groups)
        bad, audit = oracle.scan(point, exact=True, deadline=deadline)
        if bad is None:
            reason = 'oracle_deadline'; break
        if not bad:
            candidate = wrap_offset(dict(case, selected=selected), point, audit)
            if score(candidate['coefficients']) < score(best['coefficients']):
                bestq, best, best_selected = point, candidate, selected
            reason = 'verified_Q2'; break
        novel = set(bad) - master
        if not novel:
            raise AssertionError('exact ANY master/oracle discrepancy')
        master.update(novel); hint = point
        if len(master) > 20000:
            reason = 'finite_master_guard'; break
    report = dict(format='cryptoqubo.offset-fiber-any-inverse-leaf.v1', modulus=modulus,
        status='verified_Q2' if score(best['coefficients'])[0] <= 2 else 'no_new_Q2_certificate',
        stop_reason=reason, seed_source=case['source'], seed_core_coefficients=case['seed'],
        best_core_coefficients=bestq, selected_core_zero_words=best_selected,
        core_variables=case['width'], actual_disjoint_variables=best['existing_variables'],
        baseline_score=baseline, best_score=score(best['coefficients']), best_certificate=best,
        stages=stages, arithmetic_groups=len(groups), complete_arithmetic_pool=len(pool),
        representatives_per_group=sorted(set(map(len, groups))), original_teacher_zeros_required=False,
        master_rows=len(master), checkpoint_source=str(checkpoint), warm_certificate_source=str(warm_certificate),
        seconds=time.monotonic() - start, public_catalog_mutated=False, exact_UNSAT_proved=False,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    atomic_json(output, report)
    print(dict(modulus=modulus, status=report['status'], reason=reason, best=report['best_score'],
               groups=len(groups), pool=len(pool), seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, choices=(1024, 2048), required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=120)
    parser.add_argument('--checkpoint', type=Path)
    parser.add_argument('--warm-certificate', type=Path)
    parser.add_argument('--objective', choices=('nearest', 'sparse'), default='nearest')
    args = parser.parse_args()
    run(args.modulus, args.output, args.seconds, args.checkpoint, args.warm_certificate, args.objective)
