"""Isolated CryptoMiniSat adapter for the SAME verified quadratic CNF.

Keep every original CNF clause. Native XORs are redundant exact copies of
the existing structurally hashed XOR definitions,not a changed problem.
No global installation and no claim that native UNSAT is a certificate.
"""
import sys
from pathlib import Path


class NativeXorSolver:
    def __init__(self, cnf, package, *, equations=()):
        package = Path(package).resolve()
        if not package.is_dir() or cnf.top > 60000:
            raise ValueError('existing isolated runtime andbounded60000column Gaussian model required')
        sys.path.insert(0, str(package))
        import pycryptosat
        self.version = pycryptosat.VERSION
        self.options = dict(maxmatrixrows='60000', maxmatrixcols='60000',
                            maxnummatrices='1', autodisablegauss='0')
        self.raw = pycryptosat.Solver(threads=1, options=self.options)
        self.raw.add_clauses(cnf.clauses)
        self.model = None
        self.clauses = len(cnf.clauses)
        self.xors = self.calls = self.direct_equations = 0
        for kind, z, *inputs in cnf.definitions:
            if kind == 'xor':
                self.raw.add_xor_clause([z, *map(abs, inputs)], bool(sum(v < 0 for v in inputs) % 2))
                self.xors += 1
        for literals, rhs in equations:
            if any(type(v) is not int or not 0 < abs(v) <= cnf.top for v in literals):
                raise ValueError('direct XOR equation exceeds the exact declared synthesis variables')
            variables = set()
            rhs = bool(rhs)
            for v in literals:
                rhs ^= v < 0
                if abs(v) in variables:
                    variables.remove(abs(v))
                else:
                    variables.add(abs(v))
            if variables:
                self.raw.add_xor_clause(sorted(variables), rhs)
            elif rhs:
                self.raw.add_clause([])
            self.direct_equations += 1

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.raw = None

    def add_clause(self, clause):
        self.raw.add_clause(list(clause))
        self.clauses += 1

    def solve_for(self, seconds, assumptions=()):
        self.calls += 1
        answer, values = self.raw.solve(assumptions=list(assumptions), time_limit=seconds)
        self.model = ([i if values[i] else -i for i in range(1, len(values))] if answer else None)
        return answer

    def get_model(self):
        return self.model

    def accum_stats(self):
        return dict(solver_version=self.version, redundant_native_XOR_definitions=self.xors,
            supplied_CNF_clauses_retained=True, original_CNF_clauses_retained=not bool(self.direct_equations),
            direct_native_equations=self.direct_equations, legacy_XOR_tree_NOT_materialized=bool(self.direct_equations),
            OR_clauses=self.clauses, solve_calls=self.calls,
            threads=1, requested_Gaussian_limits=self.options,
            actual_Gaussian_activity_NOT_measured=True)
