import sys
import types
import unittest
from unittest.mock import patch

from sat_qubo.qubo_encoding import solve_pulp_with_gurobi_fallback


class SolverRoutingTests(unittest.TestCase):
    def test_pulp_route_falls_back_to_cbc(self):
        fake_pulp = types.ModuleType("pulp")

        class FakePulpSolverError(Exception):
            pass

        def unavailable_gurobi(**_kwargs):
            raise FakePulpSolverError("Gurobi unavailable")

        fake_pulp.PulpSolverError = FakePulpSolverError
        fake_pulp.GUROBI = unavailable_gurobi
        fake_pulp.PULP_CBC_CMD = lambda **kwargs: ("cbc", kwargs)

        class FakeProblem:
            solver = None

            def solve(self, solver):
                self.solver = solver
                return 7

        problem = FakeProblem()
        with patch.dict(sys.modules, {"pulp": fake_pulp}):
            status = solve_pulp_with_gurobi_fallback(problem, msg=False)

        self.assertEqual(status, 7)
        self.assertEqual(problem.solver, ("cbc", {"msg": False}))


if __name__ == "__main__":
    unittest.main()
