"""Whole-cube discovery of negative energies or invalid arithmetic zeros.

Numerical negative results are NOT proofs. Extra valid zeros are temporarily
blocked only inside a query for one fixed polynomial, never across candidates.
"""
from itertools import combinations
import time
import numpy as np
from compiler.native_inverse_decoder import valid_core_words


def classify(q, word, n, decoder):
    energy = int(q[-1]) + sum(int(q[i]) * (word >> i & 1) for i in range(n))
    energy += sum(int(v) * (word >> i & 1) * (word >> j & 1)
                  for v, (i, j) in zip(q[n:-1], combinations(range(n), 2)))
    valid = bool(valid_core_words([word], decoder, n)[0])
    return dict(word=word, energy=energy, arithmetic_valid_all_free_modes=valid,
                threshold=0 if valid else 1,
                semantic_failure=energy < (0 if valid else 1))


def local_query(q, n, decoder, zeros, radius=3, seconds=8):
    """Fast Hamming-shell discovery, permitting all valid alternative zeros."""
    began = time.monotonic()
    if not 1 <= n <= 40 or radius not in (1, 2, 3, 4) or not .01 <= seconds <= 30:
        raise ValueError('bounded semantic Hamming shell required')
    if any(classify(q, int(word), n, decoder)['energy'] != 0 for word in zeros):
        raise ValueError('shell centers must have exactly zero energy')
    bits = ((np.asarray(zeros, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    sign = 1 - 2 * bits
    matrix = np.zeros((n, n), dtype=np.int64)
    for value, (i, j) in zip(q[n:-1], combinations(range(n), 2)):
        matrix[i, j] = matrix[j, i] = value
    gradient = sign * (np.asarray(q[:n]) + bits @ matrix)
    checks = 0
    for axes in combinations(range(n), radius):
        if time.monotonic() - began >= seconds:
            return dict(complete=False, checks=checks, seconds=time.monotonic() - began)
        energy = sum(gradient[:, i] for i in axes)
        for i, j in combinations(axes, 2):
            energy += matrix[i, j] * sign[:, i] * sign[:, j]
        checks += len(zeros)
        indices = np.flatnonzero(energy < 0)
        if not len(indices):
            indices = np.flatnonzero(energy == 0)
        mask = sum(1 << i for i in axes)
        words = [int(zeros[int(index)]) ^ mask for index in indices]
        if len(indices):
            valid = valid_core_words(words, decoder, n)
            failures = np.flatnonzero((energy[indices] < 0) | ~valid)
            if len(failures):
                index = int(failures[0])
                witness = classify(q, words[index], n, decoder)
                if not witness['semantic_failure'] or witness['energy'] != int(energy[indices[index]]):
                    raise ValueError('semantic Hamming witness failed literal replay')
                return dict(complete=False, checks=checks, counterexample=witness,
                            seconds=time.monotonic() - began)
    return dict(complete=True, checks=checks, seconds=time.monotonic() - began)


def query(env, q, n, decoder, required_zeros, seconds=6, maximum_allowed_zeros=64):
    import gurobipy as gp
    began = time.monotonic()
    if (not 1 <= n <= 40 or len(q) != n * (n + 1) // 2 + 1
            or any(not isinstance(v, (int, np.integer)) for v in q)
            or sum(abs(int(v)) for v in q) >= 2**40
            or not .05 <= seconds <= 30 or not 1 <= maximum_allowed_zeros <= 256):
        raise ValueError('bounded exact integer whole-cube query required')
    required_zeros = sorted(set(map(int, required_zeros)))
    if any(not 0 <= w < 1 << n for w in required_zeros):
        raise ValueError('invalid required zero word')
    for word in required_zeros:
        row = classify(q, word, n, decoder)
        if row['energy'] != 0 or not row['arithmetic_valid_all_free_modes']:
            raise ValueError('only exactly verified valid zeros may be blocked')
    result = dict(scope='entire Boolean cube; no parent-energy premise',
                  global_feasibility_NOT_proved=True, allowed_extra_zeros=[], phases=[])
    with gp.Model('whole_cube_arithmetic_semantic_counterexample', env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = 1
        model.Params.SoftMemLimit = 1.5
        model.Params.MIPFocus = 1
        model.Params.Heuristics = .5
        model.Params.SolutionLimit = 1
        model.Params.FeasibilityTol = 1e-9
        model.Params.IntFeasTol = 1e-9
        x = model.addVars(n, vtype=gp.GRB.BINARY)
        expression = q[-1] + gp.quicksum(int(q[i]) * x[i] for i in range(n))
        for v, (i, j) in zip(q[n:-1], combinations(range(n), 2)):
            if not v:
                continue
            y = model.addVar(lb=0, ub=1)
            model.addConstr(y <= x[i])
            model.addConstr(y <= x[j])
            model.addConstr(y >= x[i] + x[j] - 1)
            expression += int(v) * y
        model.setObjective(0)
        constraint = model.addConstr(expression <= -1)

        def optimize(phase, budget):
            model.Params.TimeLimit = max(.01, budget)
            model.optimize()
            result['phases'].append(dict(phase=phase, solver_status=int(model.Status),
                                         seconds=float(model.Runtime), nodes=float(model.NodeCount)))
            if not model.SolCount:
                return None
            word = sum(int(x[i].X > .5) << i for i in range(n))
            return classify(q, word, n, decoder)

        witness = optimize('negative_energy', seconds / 2)
        if witness is not None:
            if witness['energy'] >= 0:
                raise ValueError('numerical negative witness failed exact replay')
            result['counterexample'] = witness
        else:
            model.remove(constraint)
            model.addConstr(expression == 0)

            def block(word):
                model.addConstr(gp.quicksum(1 - x[i] if word >> i & 1 else x[i]
                                            for i in range(n)) >= 1)

            for word in required_zeros:
                block(word)
            while len(result['allowed_extra_zeros']) < maximum_allowed_zeros:
                remaining = seconds - (time.monotonic() - began)
                if remaining < .02:
                    break
                witness = optimize('zero_energy', remaining)
                if witness is None:
                    break
                if witness['energy'] != 0:
                    raise ValueError('numerical zero witness failed exact replay')
                if witness['semantic_failure']:
                    result['counterexample'] = witness
                    break
                result['allowed_extra_zeros'].append(witness['word'])
                block(witness['word'])
    result['seconds'] = time.monotonic() - began
    result['all_no_good_blocks_local_to_this_fixed_polynomial'] = True
    return result
