"""Exact modulo-four technology constraints for equal-weight carry outputs.

For integer-affine S=c+sum(w_i*x_i), bit1(S) has quadratic GF2 part
sum_{i<j}(w_i mod2)(w_j mod2)x_i*x_j. A clique geometry mask therefore
fixes every w_i modulo4 once its remaining affine phase is known.
Range fitting then needs NO outside-side binaries. This is only the
P(S-2u-2v),0<=S<=5 family, not a general two-output lower bound.
"""
import time
import numpy as np
from compiler.quaternary_carry_fit import data
from compiler.lazy_count_band_master import verify_band_form


def bit1_polynomial(constant, weights):
    """Boolean constant, linear coefficients, clique mask, including negatives."""
    if type(constant) is not int or any(type(w) is not int for w in weights):
        raise ValueError('exact integer form required')
    mask = tuple(w & 1 for w in weights)
    linear = tuple(((w >> 1) & 1) ^ ((constant & 1)*a) for w, a in zip(weights, mask))
    return (constant >> 1) & 1, linear, mask


def coefficient_residues(mask, phase, constant_parity):
    if (not mask or len(phase) != len(mask)+1 or constant_parity not in (0, 1)
            or any(v not in (0, 1) for v in (*mask, *phase))):
        raise ValueError('aligned binary clique mask/affine phase required')
    constant = constant_parity+2*phase[0]
    weights = tuple(a+2*(l ^ (constant_parity*a)) for a, l in zip(mask, phase[1:]))
    return constant, weights


def fit_residues(B, target, mask, phase, environment, *, seconds=3, cap=16):
    from scipy.optimize import linprog
    import gurobipy as gp
    A, target = data(B, target)
    if not .1 <= seconds <= 10 or not 1 <= cap <= 32:
        raise ValueError('finite residue-fit budget required')
    coefficient_residues(mask, phase, 0)
    if len(mask) != A.shape[1]-1:
        raise ValueError('mask does not match physical chart')
    mask = np.asarray(mask, dtype=np.int64)
    phase = np.asarray(phase, dtype=np.int64)
    sums = A[:, 1:] @ mask
    reconstructed = ((sums*(sums-1)//2) + A@phase) % 2
    if not np.array_equal(reconstructed, target):
        raise ValueError('clique/affine decomposition failed complete care replay')
    Z = 2*A[:, 1:]-1
    inside, outside = np.flatnonzero(target == 1), np.flatnonzero(target == 0)
    if not len(inside) or not len(outside):
        raise ValueError('nonconstant two-output target required')
    start = time.monotonic()
    anchor = int(outside[0])
    lp = linprog(np.zeros(len(mask)), A_ub=np.vstack((Z, -Z, Z[inside], -Z[inside], -Z[anchor:anchor+1])),
                 b_ub=np.concatenate((np.full(2*len(Z), 5), np.ones(2*len(inside)), [-3])),
                 bounds=[(None, None)]*len(mask), method='highs', options={'threads': 1, 'time_limit': .5})
    report = dict(status='residue_range_LP_screen_NOT_exact_UNSAT', LP_status=int(lp.status),
                  form=None, attempts=[], outside_side_binaries=0, scout_cap=cap)
    if not lp.success:
        report['seconds'] = time.monotonic()-start
        return report
    for constant_parity in (0, 1):
        remaining = seconds-(time.monotonic()-start)
        if remaining < .05:
            break
        constant, residues = coefficient_residues(tuple(map(int, mask)), tuple(map(int, phase)), constant_parity)
        with gp.Model('mod4_equal_weight_count_range', env=environment) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.TimeLimit = min(1.5, remaining)
            model.Params.SoftMemLimit = .6
            model.Params.SolutionLimit = 1
            model.Params.MIPFocus = 1
            n = len(mask)
            w = model.addMVar(n, lb=-cap, ub=cap, vtype=gp.GRB.INTEGER)
            wraps = model.addMVar(n, lb=-cap, ub=cap, vtype=gp.GRB.INTEGER)
            constant_wrap = model.addVar(lb=-n*cap, ub=n*cap, vtype=gp.GRB.INTEGER)
            model.addConstr(w == np.asarray(residues)+4*wraps)
            model.addConstr(w.sum() == 5-2*constant+8*constant_wrap)
            model.addMConstr(Z, w, gp.GRB.LESS_EQUAL, np.full(len(Z), 5))
            model.addMConstr(Z, w, gp.GRB.GREATER_EQUAL, np.full(len(Z), -5))
            model.addMConstr(Z[inside], w, gp.GRB.LESS_EQUAL, np.ones(len(inside)))
            model.addMConstr(Z[inside], w, gp.GRB.GREATER_EQUAL, -np.ones(len(inside)))
            model.addConstr(Z[anchor]@w >= 3)
            model.setObjective(0)
            model.optimize()
            report['attempts'].append(dict(constant_parity=constant_parity, status=int(model.Status), solutions=int(model.SolCount)))
            if model.SolCount:
                coefficients = tuple(map(int, np.rint(w.X)))
                c = (5-sum(coefficients))//2
                form = (c, *coefficients)
                if c % 4 != constant or any(wi % 4 != r for wi, r in zip(coefficients, residues)):
                    raise ValueError('integer solver did not preserve mod4 residues')
                if not verify_band_form(B, target, form, 'redundant'):
                    raise ValueError('residue solution failed complete exact count replay')
                report.update(status='exact_redundant_count_from_mod4_geometry', form=list(form))
                break
    if report['form'] is None and report['attempts']:
        report['status'] = 'bounded_mod4_range_unresolved_NOT_global_infeasibility'
    report['seconds'] = time.monotonic()-start
    return report
