"""Select a minimum-cardinality count cover by assembled Q, then NNZ and L1.

The model chooses *relations*, not arbitrary QUBO coefficients. Every selected
P(f-2z) is already globally nonnegative and uniquely extends the full parent
care set. Both physical orientations are included. Counts sharing a Boolean
syndrome are deliberately NOT merged: their quadratic contributions differ.
The optimum is relative to the supplied finite count bank, not all QUBOs.
"""
import time
from itertools import combinations
import numpy as np
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.count_cell_mixed_cover import count_distances
from compiler.certified_cell_program import atom_polynomial
from compiler.affine_count_circuit import expression
from sat_qubo.modular_cache import _zero_auxiliary_terms


def prepare(B, target, forms, parent_coefficients):
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 1 <= B.shape[1] <= 40
            or np.any((B != 0) & (B != 1)) or type(target) is not int
            or not 0 <= target < 1 << len(B) or not 1 <= len(forms) <= 128):
        raise ValueError('bounded complete Boolean care and literal count bank required')
    n = B.shape[1]
    if (len(parent_coefficients) != 1+n*(n+1)//2
            or any(type(v) is not int or abs(v) >= 2**20 for v in parent_coefficients)):
        raise ValueError('bounded exact parent polynomial required')
    constant, linear, pairs = _zero_auxiliary_terms(parent_coefficients, n)
    keys = [(), *((i,) for i in range(n)), *combinations(range(n), 2)]
    polynomial = {(): constant, **{(i,): v for i, v in enumerate(linear)}, **pairs}
    # _zero_auxiliary_terms returns tuple pair keys, just like the positive IR.
    parent = [polynomial.get(k, 0) for k in keys]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    affine_columns = [(1 << len(B))-1, *map(pack, B.T)]
    affine = BinarySpan(tuple(affine_columns))
    if len(affine.basis) != n+1:
        raise ValueError('independent physical-affine source required')
    canonical = {}
    for raw in forms:
        if (len(raw) != n+1 or any(type(v) is not int for v in raw)
                or sum(map(abs, raw)) >= 2**20):
            raise ValueError('bounded exact count form required')
        f = min(tuple(raw), (3-raw[0], *[-v for v in raw[1:]]))
        values = A @ np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('count form outside0..3 on full care')
        column = pack(values//2)
        syndrome = affine.reduce(column)[0]
        if syndrome:
            canonical[f] = (column, syndrome)
    fs = sorted(canonical)
    if not fs:
        raise ValueError('nonzero count syndromes required')
    syndromes = [canonical[f][1] for f in fs]
    raw_space = BinarySpan(tuple(syndromes))
    r = len(raw_space.basis)
    if not 1 <= r <= 64:
        raise ValueError('bounded exact syndrome rank required')
    # Dense rank-r coordinates, not provenance masks with gaps in a redundant bank.
    space = BinarySpan(tuple(raw_space.basis[p][0] for p in sorted(raw_space.basis)))
    rem, target_code = space.reduce(affine.reduce(target)[0])
    if rem:
        return dict(status='target_outside_supplied_count_span', point=None)
    codes = [space.reduce(s)[1] for s in syndromes]
    generators = sorted(set(codes))
    if len(generators) > 64:
        raise ValueError('bounded distinct count generators required')
    if r > 18:
        from compiler.bounded_syndrome_cover import minimum_cover
        cover = minimum_cover(generators, target_code)
        if cover['word'] is None:
            raise ValueError('supplied bank has no cover within the eight-output composition guard')
        minimum, word = cover['minimum'], cover['word']
        cover_method = dict(backend='exact_weight4_meet_in_middle', half_states=cover['exact_half_states'])
    elif r >= 2:
        distances, words = count_distances(generators, r)
        minimum, word = int(distances[target_code]), int(words[target_code])
        cover_method = dict(backend='exact_full_syndrome_BFS')
    else:
        distances, words = np.arange(2), np.arange(2)
        minimum, word = int(distances[target_code]), int(words[target_code])
        cover_method = dict(backend='exact_rank_one')
    if not 1 <= minimum <= 8:
        raise ValueError('one to eight fresh count states required')
    variants = []
    for index, f in enumerate(fs):
        for flip in (0, 1):
            g = f if not flip else (3-f[0], *[-v for v in f[1:]])
            atom = dict(kind='integer_root', form=expression(g[0],
                [*[(i, a) for i, a in enumerate(g[1:]) if a], (n, -2)]))
            p = atom_polynomial(atom, n+1)
            fresh = [p.get((n,), 0), *[p.get((i, n), 0) for i in range(n)]]
            variants.append(dict(index=index, flip=flip, form=list(g), code=codes[index],
                old=[p.get(k, 0) for k in keys],
                fresh_max=max(map(abs, fresh)), fresh_nnz=sum(bool(v) for v in fresh),
                fresh_L1=sum(map(abs, fresh))))
    warm = [2*codes.index(generators[i]) for i in range(len(generators)) if word >> i & 1]
    result = dict(status='prepared_exact_minimum_count_selection', n=n, forms=[list(f) for f in fs],
        variants=variants, parent=parent, keys=keys, rank=r, target_code=target_code,
        minimum_count_states=minimum, minimum_count_method=cover_method, warm=warm, rows=len(B),
        affine_columns=affine_columns, target=target)
    replay(result, warm)
    return result


def replay(problem, selected):
    if (len(selected) != problem['minimum_count_states'] or len(set(selected)) != len(selected)
            or any(type(i) is not int or not 0 <= i < len(problem['variants']) for i in selected)
            or len({problem['variants'][i]['index'] for i in selected}) != len(selected)):
        raise ValueError('honest minimum distinct count selection required')
    syndrome = 0
    old = list(problem['parent'])
    signal = problem['target']
    for i in selected:
        v = problem['variants'][i]
        syndrome ^= v['code']
        old = [a+b for a, b in zip(old, v['old'])]
        # f is integer-affine, so its count-high truth must be reconstructed
        # from original physical columns, NOT from a GF2 surrogate for f.
        f = v['form']
        bits = np.asarray([[c >> row & 1 for c in problem['affine_columns']]
                           for row in range(problem['rows'])], dtype=np.int64)
        sums = bits @ np.asarray(f, dtype=np.int64)
        if np.any((sums < 0) | (sums > 3)):
            raise ValueError('selected oriented count left its full-care range')
        signal ^= pack(sums//2)
    if syndrome != problem['target_code']:
        raise ValueError('selected counts lost target syndrome')
    rem, phase = BinarySpan(tuple(problem['affine_columns'])).reduce(signal)
    if rem:
        raise ValueError('selected counts lost full original carry identity')
    chosen = [problem['variants'][i] for i in selected]
    metrics = dict(maxQ=max([*map(abs, old), *[v['fresh_max'] for v in chosen]]),
        nnz=sum(bool(v) for v in old)+sum(v['fresh_nnz'] for v in chosen),
        L1=sum(map(abs, old))+sum(v['fresh_L1'] for v in chosen))
    return dict(forms=[v['form'] for v in chosen], phase=[phase >> j & 1 for j in range(problem['n']+1)],
                selected=list(selected), metrics=metrics, full_care_identity_verified=True)


def solve(problem, environment, *, seconds=45):
    import gurobipy as gp
    if problem['status'] != 'prepared_exact_minimum_count_selection' or not .1 <= seconds <= 180:
        raise ValueError('prepared bounded exact count selection required')
    started = time.monotonic()
    model = gp.Model(env=environment)
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.Seed = 0
    model.Params.MIPGap = 0
    model.Params.TimeLimit = seconds
    variants, K = problem['variants'], problem['minimum_count_states']
    x = model.addVars(len(variants), vtype=gp.GRB.BINARY, name='relation')
    M = model.addVar(vtype=gp.GRB.INTEGER, lb=0, name='assembled_maxQ_including_offset')
    model.addConstr(gp.quicksum(x.values()) == K)
    for i in range(len(problem['forms'])):
        model.addConstr(x[2*i]+x[2*i+1] <= 1)
    for bit in range(problem['rank']):
        wrap = model.addVar(vtype=gp.GRB.INTEGER, lb=0, ub=K//2)
        model.addConstr(gp.quicksum(x[j] for j, v in enumerate(variants) if v['code'] >> bit & 1)
                        == (problem['target_code'] >> bit & 1)+2*wrap)
    old = [problem['parent'][i]+gp.quicksum(v['old'][i]*x[j] for j, v in enumerate(variants) if v['old'][i])
           for i in range(len(problem['keys']))]
    for value in old:
        model.addConstr(value <= M)
        model.addConstr(value >= -M)
    for j, v in enumerate(variants):
        model.addConstr(M >= v['fresh_max']*x[j])
        x[j].Start = int(j in problem['warm'])
    warm = replay(problem, problem['warm'])
    M.Start = warm['metrics']['maxQ']
    model.setObjective(M, gp.GRB.MINIMIZE)
    steps = []
    point = warm
    def optimize(name):
        nonlocal point
        remaining = seconds-(time.monotonic()-started)
        if remaining <= .01:
            return False
        model.Params.TimeLimit = remaining
        model.optimize()
        record = dict(objective=name, status=int(model.Status), solutions=int(model.SolCount),
            optimal=model.Status == gp.GRB.OPTIMAL,
            bound=float(model.ObjBound), nodes=float(model.NodeCount))
        if model.SolCount:
            selected = [j for j in range(len(variants)) if x[j].X > .5]
            point = replay(problem, selected)
            record['metrics'] = point['metrics']
            record['objective_value'] = float(model.ObjVal)
        steps.append(record)
        return model.Status == gp.GRB.OPTIMAL
    if optimize('maxQ'):
        cap = point['metrics']['maxQ']
        model.addConstr(M == cap)
        nonzero = model.addVars(len(old), vtype=gp.GRB.BINARY, name='nonzero_old')
        for i, value in enumerate(old):
            model.addConstr(value <= cap*nonzero[i])
            model.addConstr(value >= -cap*nonzero[i])
        nnz = gp.quicksum(nonzero.values())+gp.quicksum(v['fresh_nnz']*x[j] for j, v in enumerate(variants))
        model.setObjective(nnz, gp.GRB.MINIMIZE)
        if optimize('nnz'):
            model.addConstr(nnz == point['metrics']['nnz'])
            magnitude = model.addVars(len(old), lb=0, ub=cap, name='absolute_old')
            for i, value in enumerate(old):
                model.addConstr(magnitude[i] >= value)
                model.addConstr(magnitude[i] >= -value)
            l1 = gp.quicksum(magnitude.values())+gp.quicksum(v['fresh_L1']*x[j] for j, v in enumerate(variants))
            model.setObjective(l1, gp.GRB.MINIMIZE)
            optimize('L1')
    result = dict(status='finite_minimum_count_cover_coefficient_selection', point=point,
        minimum_count_states=K, count_bank_forms=len(problem['forms']), orientations=len(variants),
        count_syndrome_rank=problem['rank'], model_steps=steps,
        all_objectives_proved_optimal=len(steps) == 3 and all(s['optimal'] for s in steps),
        scope='Fixed parent and finite count bank,minimum count width,thenQ,NNZ,L1;not globalQUBO optimality.',
        seconds=time.monotonic()-started)
    model.dispose()
    return result
