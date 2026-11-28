from itertools import product
import random
from pysat.solvers import Solver
from compiler.weighted_range_cnf import WeightedRangeCNF


def test_reified_signed_intervals_match_both_directions_on_every_small_input():
    rng = random.Random(2116)
    for weights in ((1, -3, 2), (0, 0, 0), (8, -7, -4), (1, 1, 1), (100000, -99999, 17)):
        cnf = WeightedRangeCNF(3)
        queries = []
        lo, hi = sum(min(0, w) for w in weights), sum(max(0, w) for w in weights)
        bounds = [(0, 0), (lo-1, hi+1), (hi+1, hi+2), (2, 1)]
        bounds += [tuple(sorted((rng.randint(lo-2, hi+2), rng.randint(lo-2, hi+2)))) for _ in range(20)]
        for lower, upper in bounds:
            literal = cnf.encode(tuple((j+1, w) for j, w in enumerate(weights)), lower, upper)
            queries.append((lower, upper, literal))
        with Solver(name='m22', bootstrap_with=cnf.clauses) as solver:
            for bits in product((0, 1), repeat=3):
                assumptions = [(j+1)*(1 if bit else -1) for j, bit in enumerate(bits)]
                value = sum(w*b for w, b in zip(weights, bits))
                for lower, upper, literal in queries:
                    expected = lower <= value <= upper
                    assert solver.solve(assumptions=assumptions+[literal if expected else -literal])
                    assert not solver.solve(assumptions=assumptions+[-literal if expected else literal])


def test_large_weights_do_not_expand_into_unary_or_bdd_states():
    cnf = WeightedRangeCNF(6)
    literal = cnf.encode(tuple((j+1, (-1 if j % 2 else 1)*(10**9+j)) for j in range(6)), -2, 3)
    assert abs(literal) <= cnf.top
    assert cnf.top < 3000
