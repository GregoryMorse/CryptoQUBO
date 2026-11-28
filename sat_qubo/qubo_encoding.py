from .cnf_tools import *

def _solve_pulp_with_scipy_milp(prob, msg=True):
  """Solve a PuLP MILP with SciPy/HiGHS and copy the solution back to PuLP."""
  import numpy as np
  import pulp
  from scipy.optimize import Bounds, LinearConstraint, milp
  from scipy.sparse import csc_array

  variables = prob.variables()
  variable_index = {variable: index for index, variable in enumerate(variables)}
  objective = np.zeros(len(variables), dtype=float)
  if prob.objective is not None:
    for variable, coefficient in prob.objective.items():
      objective[variable_index[variable]] = float(coefficient)

  lower_bounds = np.array([
    -np.inf if variable.lowBound is None else variable.lowBound
    for variable in variables
  ], dtype=float)
  upper_bounds = np.array([
    np.inf if variable.upBound is None else variable.upBound
    for variable in variables
  ], dtype=float)
  integrality = np.array([
    0 if variable.cat == pulp.LpContinuous else 1 for variable in variables
  ], dtype=np.uint8)

  row_indices, column_indices, coefficients = [], [], []
  constraint_lower, constraint_upper = [], []
  for row, constraint in enumerate(prob.constraints.values()):
    for variable, coefficient in constraint.items():
      row_indices.append(row)
      column_indices.append(variable_index[variable])
      coefficients.append(float(coefficient))
    rhs = -float(constraint.constant)
    if constraint.sense == pulp.LpConstraintEQ:
      constraint_lower.append(rhs)
      constraint_upper.append(rhs)
    elif constraint.sense == pulp.LpConstraintLE:
      constraint_lower.append(-np.inf)
      constraint_upper.append(rhs)
    else:
      constraint_lower.append(rhs)
      constraint_upper.append(np.inf)

  matrix = csc_array(
    (coefficients, (row_indices, column_indices)),
    shape=(len(constraint_lower), len(variables)),
  )
  result = milp(
    objective,
    integrality=integrality,
    bounds=Bounds(lower_bounds, upper_bounds),
    constraints=LinearConstraint(matrix, constraint_lower, constraint_upper),
    options={"disp": msg},
  )
  if result.x is None:
    prob.assignStatus(pulp.LpStatusInfeasible, pulp.LpSolutionInfeasible)
    return pulp.LpStatusInfeasible

  for variable, value in zip(variables, result.x):
    variable.varValue = round(value) if variable.cat != pulp.LpContinuous else value
  prob.assignStatus(pulp.LpStatusOptimal, pulp.LpSolutionOptimal)
  return pulp.LpStatusOptimal

def solve_pulp_with_gurobi_fallback(prob, msg=True, **gurobi_options):
  """Use Gurobi, then SciPy/HiGHS, retaining CBC as the final fallback."""
  import pulp
  try:
    solver = pulp.GUROBI(
      manageEnv=True,
      msg=msg,
      **gurobi_options,
    )
    if not solver.available():
      raise pulp.PulpSolverError("PuLP Gurobi backend is unavailable")
    return prob.solve(solver)
  except Exception as error:
    print(f"PuLP Gurobi unavailable ({error}); trying SciPy/HiGHS")
  try:
    return _solve_pulp_with_scipy_milp(prob, msg=msg)
  except Exception as error:
    print(f"SciPy/HiGHS unavailable ({error}); falling back to CBC")
    return prob.solve(pulp.PULP_CBC_CMD(msg=msg))

def linprog_to_z3(c, Aineq, Bineq, Aeq, Beq, x_bounds, labels=None, updfunc=None, updenum=None, cb=None, constraints=None):
  from z3 import And, Bool, Int, Solver, BoolRef, is_true, CheckSatResult, Z3_L_TRUE, set_param
  set_param('parallel.enable', True)
  s = Solver()
  v = [Bool(labels[i] if not labels is None else None) if x_bounds[i] == (0,1) else Int(name=labels[i] if not labels is None else None) for i in range(len(x_bounds))]
  s.add([And(v[i] >= bound[0], v[i] <= bound[1]) for i, bound in enumerate(x_bounds) if bound != (0,1)])
  if constraints is None:
      ineqconstrparts = [([[v[i], a] for i, a in enumerate(Aineq[j])], Bineq[j]) for j in range(len(Aineq))]
      ineqconstrs = [sum(x*y for x, y in constr if y != 0) <= lim for constr, lim in ineqconstrparts]
      eqconstrparts = [([[v[i], a] for i, a in enumerate(Aeq[j])], Beq[j]) for j in range(len(Aeq))]
      eqconstrs = [sum(x*y for x, y in constr if y != 0) == lim for constr, lim in eqconstrparts]
  else: s.add(constraints(v, None))
  def upd(isIneq, idx, offset, vec):
    cnstr, lim = ineqconstrparts[idx] if isIneq else eqconstrparts[idx]      
    for i, val in enumerate(vec):
      cnstr[offset+i][1] = val
    if isIneq: ineqconstrs[idx] = sum(x*y for x, y in cnstr if y != 0) <= lim
    else: eqconstrs[idx] = sum(x*y for x, y in cnstr if y != 0) == lim
  best = []
  for vals in (None,) if updenum is None else updenum:
    if not updfunc is None: updfunc(*vals, upd)
    if constraints is None: s.reset(); s.add(ineqconstrs + eqconstrs)
    if s.check() == CheckSatResult(Z3_L_TRUE):
      m = s.model()
      res = [int(is_true(m.eval(x))) if isinstance(m.eval(x), BoolRef) else m.eval(x).as_long() for x in v]
    else: res = None
    best.append(res)
  return res if updfunc is None else best
def linprog_to_cplex(c, Aineq, Bineq, Aeq, Beq, x_bounds, labels=None, updfunc=None, updenum=None, cb=None, constraints=None):
  use_cp = True
  #import cplex #with cplex.Cplex() as cpx:
  if use_cp:
    from docplex.cp.model import CpoModel, SOLVE_STATUS_FEASIBLE
  else:
    from docplex.mp.model import Model
  with CpoModel() if use_cp else Model() as m:
    v = [m.binary_var(name=labels[i] if not labels is None else None) if x_bounds[i] == (0,1) else m.integer_var(*x_bounds[i], name=labels[i] if not labels is None else None) for i in range(len(x_bounds))]
    if constraints is None:
      ineqconstrparts = [([[v[i], a] for i, a in enumerate(Aineq[j])], Bineq[j]) for j in range(len(Aineq))]
      ineqconstrs = [sum(x*y for x, y in constr if y != 0) <= lim for constr, lim in ineqconstrparts]
      eqconstrparts = [([[v[i], a] for i, a in enumerate(Aeq[j])], Beq[j]) for j in range(len(Aeq))]
      eqconstrs = [sum(x*y for x, y in constr if y != 0) == lim for constr, lim in eqconstrparts]
      m.add(ineqconstrs)
      m.add(eqconstrs)
    else: (m.add if use_cp else m.add_quadratic_constraints)(constraints(v, None if use_cp else lambda bounds: [m.binary_var(None) if bounds[i] == (0,1) else m.integer_var(*bounds[i], name=None) for i in range(len(bounds))]))
    m.minimize(sum(v[i]*c[i] for i in range(len(c)) if c[i] != 0))
    def upd(isIneq, idx, offset, vec):
      m.remove(ineqconstrs[idx] if isIneq else eqconstrs[idx])
      cnstr, lim = ineqconstrparts[idx] if isIneq else eqconstrparts[idx]      
      for i, val in enumerate(vec):
        cnstr[offset+i][1] = val
      if isIneq: ineqconstrs[idx] = sum(x*y for x, y in cnstr if y != 0) <= lim
      else: eqconstrs[idx] = sum(x*y for x, y in cnstr if y != 0) == lim
      m.add(ineqconstrs[idx] if isIneq else eqconstrs[idx])
    best = []
    for vals in (None,) if updenum is None else updenum:
      if not updfunc is None: updfunc(*vals, upd)
      if not use_cp:
        import multiprocessing
        m.parameters.threads = multiprocessing.cpu_count()
        m.parameters.parallel = -1 #CPX_PARALLEL_OPPORTUNISTIC
        m.parameters.emphasis.mip = 1 #CPX_MIPEMPHASIS_FEASIBILITY
        m.parameters.mip.strategy.probe = 3 #Very aggressive probing level
        m.parameters.mip.strategy.search = 1 #CPX_MIPSEARCH_TRADITIONAL
        m.parameters.mip.strategy.fpheur = 1 #Apply the feasibility pump heuristic with an emphasis on finding a feasible solution
        #m.parameters.optimalitytarget = 2 #CPX_OPTIMALITYTARGET_FIRSTORDER only for continuous
      import os
      cp_options = {}
      if use_cp and os.environ.get("CPO_EXECFILE"):
        cp_options["execfile"] = os.environ["CPO_EXECFILE"]
      res = m.solve(LogPeriod=1000000, FailureDirectedSearch='On', SearchType='Auto', SolutionLimit=1, TemporalRelaxation='Off', ConflictRefinerOnVariables='On', DefaultInferenceLevel='Low', MultiPointNumberOfSearchPoints=len(c), **cp_options) if use_cp else m.solve(log_output=True)
      if not use_cp and not res is None and res.is_valid_solution():
        res = [int(round(res.get_value(x))) for x in v]
      elif use_cp and res.get_solve_status() == SOLVE_STATUS_FEASIBLE:
        res = [res.get_var_solution(x).get_value() for x in v]
      else: res = None
      best.append(res)
      if not cb is None: cb(res, *vals)
    return res if updfunc is None else best
def qubo_to_gurobi(Q, const=None):
  N = Q.shape[0]
  import numpy as np #; print(np.sum(Q))
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    env.start()
    with Model(env=env) as m:
      m.setParam(GRB.Param.Presolve, 2)
      m.setParam(GRB.Param.PreDual, 2)
      m.setParam(GRB.Param.MIPFocus, 1)
      m.setParam(GRB.Param.IntegralityFocus, 1)
      m.setParam(GRB.Param.DegenMoves, 0)
      #m.setParam(GRB.Param.MinRelNodes, 0)
      m.setParam(GRB.Param.Heuristics, 1.0) #maximum feasibility heuristics
      m.setParam(GRB.Param.NoRelHeurWork, 10) #float('inf'))
      m.setParam(GRB.Param.NonConvex, 2)
      m.setParam(GRB.Param.Threads, 120)
      #m.setParam(GRB.Param.ImproveStartNodes, 0)
      m.setParam(GRB.Param.ImproveStartTime, 0)
      m.setParam(GRB.Param.ImproveStartGap, float('inf'))
      m.setParam(GRB.Param.ZeroObjNodes, 50000) #2000000000)
      m.setParam(GRB.Param.PumpPasses, 50000) #2000000000)
      m.setParam(GRB.Param.Cuts, 3) #very aggressive
      m.setParam(GRB.Param.RINS, 1)
      #x = m.addVars(range(N), lb=[0]*N, ub=[1]*N, vtype=[GRB.BINARY]*N, name=["x_" + str(i) for i in range(N)])
      x = m.addMVar((N,), lb=0, ub=1, vtype=GRB.BINARY, name="x_")
      if const is None:
        m.setObjective(x @ Q @ x, GRB.MINIMIZE)
        #m.setObjective(sum(Q[i,j]*x[i]*x[j] for i in range(N) for j in range(N) if Q[i,j] != 0), GRB.MINIMIZE)
      else:
        #m.setParam(GRB.Param.SolutionLimit, 1)
        #m.addConstr(sum(Q[i,j]*x[i]*x[j] for i in range(N) for j in range(N) if Q[i,j] != 0) == -const)
        m.setObjective(x @ Q @ x + const, GRB.MINIMIZE)
        #m.setObjective(sum(Q[i,j]*x[i]*x[j] for i in range(N) for j in range(N) if Q[i,j] != 0) + const, GRB.MINIMIZE)
        m.setParam(GRB.Param.BestObjStop, 0)
      m.optimize()
      res = [int(round(v.x)) for v in m.getVars()] if m.Status == GRB.OPTIMAL or m.Status == GRB.USER_OBJ_LIMIT or m.Status == GRB.INTERRUPTED else None
      return res
def test_qubo_to_gurobi():
    from qubo_ising import load_qubo_problem, qubo_sol_tobitstring
    filename, sign = "Objective_Matrix_ME_23339_", 1 #385, 1490, 4118, 23339
    res = qubo_to_gurobi(load_qubo_problem(filename + ".qubo", sign)[0])
    with open(filename + ".sol", "w") as f:
        f.write(qubo_sol_tobitstring(res))
#test_qubo_to_gurobi()
def linprog_to_gurobi(c, Aineq, Bineq, Aeq, Beq, x_bounds, labels=None,
                      updfunc=None, updenum=None, cb=None, constraints=None,
                      time_limit=None, threads=None, solver_metadata=None):
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    if not cb is None or True: env.setParam("OutputFlag", 0)
    env.start()
    #with read("curmodel.mps") as m:
    with Model(env=env) as m:
      m.setParam(GRB.Param.Method, 0) #primal simplex
      m.setParam(GRB.Param.Presolve, 2)
      #m.setParam(GRB.Param.PreQLinearize, 1)
      #m.setParam(GRB.Param.PreMIQCPForm, 2)
      #m.setParam(GRB.Param.PreDual, 2)
      m.setParam(GRB.Param.MIPFocus, 1)
      #m.setParam(GRB.Param.IntegralityFocus, 0)
      #m.setParam(GRB.Param.DegenMoves, 0)
      #m.setParam(GRB.Param.MinRelNodes, 2000000000)
      m.setParam(GRB.Param.BranchDir, -1)
      m.setParam(GRB.Param.Heuristics, 1.0) #minimum heuristics
      m.setParam(GRB.Param.NoRelHeurWork, 0 if not cb is None else 0) #float('inf'))
      #m.setParam(GRB.Param.VarBranch, 2)
      m.setParam(GRB.Param.Threads, 120 if threads is None else max(1, int(threads)))
      if time_limit is not None:
        m.setParam(GRB.Param.TimeLimit, max(0.001, float(time_limit)))
      m.setParam(GRB.Param.TuneTimeLimit, 480)
      m.setParam(GRB.Param.TuneCriterion, 3)
      #m.setParam(GRB.Param.NonConvex, -1)
      #m.setParam(GRB.Param.QCPDual, 1)
      #m.setParam(GRB.Param.ImproveStartNodes, 0)
      #m.setParam(GRB.Param.ImproveStartTime, 0)
      #m.setParam(GRB.Param.ImproveStartGap, float('inf'))
      #m.setParam(GRB.Param.ZeroObjNodes, 0) #2000000000)
      #m.setParam(GRB.Param.PumpPasses, 2000000000) #2000000000)
      m.setParam(GRB.Param.Cuts, 3) #very aggressive
      #m.setParam(GRB.Param.RINS, 1)
      #if cb is None: m.setParam(GRB.Param.SolutionLimit, 1)
      v = m.addVars(range(len(c)), lb=[x[0] for x in x_bounds], ub=[x[1] for x in x_bounds], vtype=[GRB.BINARY if x == (0,1) else GRB.INTEGER for x in x_bounds], name=labels)
      #v = m.addVars(range(len(c)), lb=[-float('inf') for x in x_bounds], vtype=[GRB.BINARY if x == (0,1) else GRB.INTEGER for x in x_bounds], name=labels)
      m.update()
      #for i in range(len(c)):
      #  if v[i].vtype == GRB.BINARY and '$' in v[i].varname: v[i].setAttr(GRB.Attr.BranchPriority, 1)
      #for i in range(len(c)):
      #  if v[i].vtype == GRB.BINARY and not '*' in v[i].varname: v[i].setAttr(GRB.Attr.Partition, int(v[i].varname[1]))
      if constraints is None:
        ineqconstrs = m.addConstrs((sum(v[i]*a for i, a in enumerate(Aineq[j]) if a != 0) <= Bineq[j] for j in range(len(Aineq))), name="ub")
        eqconstrs = m.addConstrs((sum(v[i]*a for i, a in enumerate(Aeq[j]) if a != 0) == Beq[j] for j in range(len(Aeq))), name="eq")
      else: 
        constrs, obj = constraints(v, lambda bounds: m.addVars(range(len(bounds)), lb=[x[0] for x in bounds], ub=[x[1] for x in bounds], vtype=[GRB.BINARY if x == (0,1) else GRB.INTEGER for x in bounds]))
        m.addConstrs((x for x in constrs))
        #c = None
        if not obj is None: c = None; m.setObjective(obj, GRB.MINIMIZE)
      if not c is None: m.setObjective(sum(v[i]*c[i] for i in range(len(c)) if c[i] != 0), GRB.MINIMIZE)
      def upd(isIneq, idx, offset, vec):
        cnstr = ineqconstrs[idx] if isIneq else eqconstrs[idx]
        for i, val in enumerate(vec):
          m.chgCoeff(cnstr, v[offset+i], val)
      best = []
      for vals in (None,) if updenum is None else updenum:
        if not updfunc is None: updfunc(*vals, upd)
        #m.tune()
        #print(m.getTuneResult)
        m.update()
        #m.presolve().write("curmodel.mps")
        #m.printStats()
        #m.feasRelaxS(2, False, False, True)
        #m.tune()
        #for i in range(m.tuneResultCount): print(m.getTuneResult(i))
        import time
        time_threshold = 2 * m.numVars + 2 * m.numConstrs
        #print(f'Time limit for no improvement: {time_threshold}')
        m._cur_obj = None
        def cblimit(model, where):
          if where == GRB.Callback.MIP:
            obj = m.cbGet(GRB.Callback.MIP_OBJBST)
            if m._cur_obj is None or obj < m._cur_obj:
              m._cur_obj = obj
              m._time = time.time()
            if time.time() - m._time > time_threshold: m.terminate()
        m.optimize(callback=cblimit)
        if solver_metadata is not None:
          status_names = {
            GRB.LOADED: "loaded", GRB.OPTIMAL: "optimal",
            GRB.INFEASIBLE: "infeasible", GRB.INF_OR_UNBD: "inf_or_unbd",
            GRB.UNBOUNDED: "unbounded", GRB.CUTOFF: "cutoff",
            GRB.ITERATION_LIMIT: "iteration_limit",
            GRB.NODE_LIMIT: "node_limit", GRB.TIME_LIMIT: "time_limit",
            GRB.SOLUTION_LIMIT: "solution_limit",
            GRB.INTERRUPTED: "interrupted",
            GRB.NUMERIC: "numeric", GRB.SUBOPTIMAL: "suboptimal",
            GRB.USER_OBJ_LIMIT: "user_obj_limit",
          }
          solver_metadata.clear()
          solver_metadata.update({
            "status_code": int(m.Status),
            "status": status_names.get(m.Status, f"status_{m.Status}"),
            "solution_count": int(m.SolCount),
            "runtime_seconds": float(m.Runtime),
            "node_count": float(m.NodeCount),
          })
        res = [int(round(v.x)) for v in m.getVars()] if (
          m.Status in (
            GRB.OPTIMAL, GRB.SOLUTION_LIMIT,
            GRB.USER_OBJ_LIMIT, GRB.INTERRUPTED,
          ) or (m.Status == GRB.TIME_LIMIT and m.SolCount > 0)
        ) else None
        best.append(res)
        if not cb is None: cb(res, *vals)
      return res if updfunc is None else best

#A Simplified Fraction-Free Integer Gauss Elimination Algorithm
def fraction_free_gaussian_elim(A, backsub=False): #does not handle all zero columns!
  h, i, prev_pivot_col, n, m = 0, 0, -1, len(A), len(A[0])
  #print(A)
  while i < n-1 and h < m:
    max_row = min(filter(lambda k: A[k][h]!=0, range(i, n)), key=lambda k: (abs(A[k][h]), *(abs(x) for x in A[k][h+1:])), default=None) #for fraction free, smallest non-zero is best, not largest
    if max_row is None or A[max_row][h] == 0: h += 1; continue
    if max_row != i: A[i], A[max_row] = A[max_row], A[i]
    if A[i][h] < 0:
      for k in range(h, m): A[i][k] = -A[i][k]
    for j in range(0 if backsub else i+1, n):
      if j==i: continue #even if A[j][h]==0 must process for simplification to work
      if j >= i+1 and A[j][h] < 0:
        for k in range(h, m): A[j][k] = -A[j][k]
      for k in range(h+1, m):
        A[j][k] = A[i][h]*A[j][k]-A[j][h]*A[i][k]
      A[j][h] = 0
      if i >= 1 and prev_pivot_col != -1 and A[i-1][prev_pivot_col] != 0:
        for k in range(h+1, m):
          assert A[j][k] % A[i-1][prev_pivot_col] == 0, (A[j][k], A[i-1][prev_pivot_col], A[j], A[i-1])
          A[j][k] = A[j][k] // A[i-1][prev_pivot_col]
    prev_pivot_col = h; h += 1; i += 1
  return A
def fraction_free_rank_matrix(A):
  return sum(1 for x in fraction_free_gaussian_elim(A) if any(y!=0 for y in x)) #number of non-zero on diagonal, but handle skipped all zero columns
def func_to_quadratic_matrix(f, n, usemaxterms=False):
  import itertools
  return [[1, *x, *(x[i]*x[j] for i in range(n) for j in range(i+1, n)), *(-1 if i==j and not dont_care(f(*x)) else 0 for j in range(1<<n))] for i, x in enumerate(itertools.product([0, 1], repeat=n))]
  #return [[*x, *(x[i]*x[j] for i in range(n) for j in range(i+1, n)), 1] for x in itertools.product([0, 1], repeat=n) if usemaxterms ^ dont_care(f(*x))]
def min_equations_ilp(f, n, nsubs):
  import itertools
  eqmat, ineqmat = [], []
  for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
    verify = 1 - f(*x)
    eq = ([z for z in x] + [x[i]*x[j] for i in range(n) for j in range(i+1, n)] +
          [1 if i==xidx else 0 for i in range(1<<n)]+[1])#[x[i] for i in range(n) for j in range(nsubs)] +
          #[1 for j in range(nsubs)] + [1 for i in range(nsubs) for j in range(i+1, nsubs)] + [1])
    if verify==0: eqmat.append(eq)
    else: ineqmat.append(eq)
    for badsub in itertools.product((0,1), repeat=nsubs):
      pass
  print(len(eqmat), fraction_free_gaussian_elim(eqmat)); assert False
#min_equations_ilp(lambda a,b,c,d,e,f: a|b|c|d|e|f, 6, 0)
"""
def iqp_ideal_qubo_encoding_allsubs(f, n, nsubs, coeff=None, knownsubs=None):
  import itertools
  d = (n+nsubs)*(n+nsubs+1)//2
  dn = n*(n+1)//2
  C = dn*2 #(1<<(n+nsubs))**2 #d+1+1
  x_bounds = [(-C, C)]*d + [(0, 2*C)] + [(0, 1)]*((1<<n)*nsubs)
  basenum = nary_func_to_num(f, n)
  c = [0]*d + [0] + [1 if (1<<i)&basenum==0 else 0 for i in range(1<<n) for _ in range(nsubs)]
  labels = [f"c_{i}" for i in range(d+1)] + [f"s{j}_{i}" for i in range(1<<n) for j in range(nsubs)]  
  def constraints_from_vars(v, makevars=None):
    if not knownsubs is None:
      for i, x in enumerate(itertools.product((0,1), repeat=n)):
        for k, sub in enumerate(knownsubs):
          v[d+1+i*nsubs+k]=sub(*x)
    for k in range(0 if knownsubs is None else len(knownsubs), nsubs):
      for i in range(1<<n):
        if (basenum & (1<<i)) == 0: v[d+1+i*nsubs+k]=0
      #for l in range(k+1, nsubs):
        #constraints.append(sum((1<<i)*v[d+1+i*nsubs+k] - (1<<i)*v[d+1+i*nsubs+l] for i in range(1<<n)) <= 0)
    objective = None
    constraints = []
    if makevars is None:
      quadvars = [v[d+1+xidx*nsubs+i]*v[d+1+xidx*nsubs+j] for xidx in range(1<<n) for i in range(nsubs) for j in range(i+1, nsubs)]
    else:
      quadvars = makevars([(0, 1)]*((1<<n)*nsubs*(nsubs-1)//2))
      constraints.extend([v[d+1+xidx*nsubs+ij[0]]*v[d+1+xidx*nsubs+ij[1]]==quadvars[xidx*nsubs*(nsubs-1)//2+vidx] for xidx in range(1<<n) for vidx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))])
    for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
      verify = 1 - f(*x)
      eq = ([v[i]*z for i, z in enumerate(x) if z] + [v[n+vidx]*x[ij[0]]*x[ij[1]] for vidx, ij in enumerate((i, j) for i in range(n) for j in range(i+1, n)) if x[ij[0]] and x[ij[1]]] +
            [v[dn+j*n+i]*v[d+1+xidx*nsubs+j] for i in range(n) for j in range(nsubs) if x[i]] +
            [v[dn+n*nsubs+j]*v[d+1+xidx*nsubs+j] for j in range(nsubs)] +
            [v[dn+n*nsubs+nsubs+vidx]*quadvars[xidx*nsubs*(nsubs-1)//2+vidx] for vidx, _ in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))] + [v[d]])
      if verify == 0 or not coeff is None:
        constraints.append(sum(eq) == verify) #==0
      else:
        constraints.append(sum(eq) >= verify) #>=1
      for badsub in itertools.product((0,1), repeat=nsubs):
        if all(y == 0 for y in badsub): continue
        #known: Cst, Cs, Ct so C(1-s)t=Ct-Cst or Cs(1-t)=Cs-Cst or C(1-s)(1-t)=C-Cs-Ct+Cst
        condnegate = lambda z, s: 1-1*z if s else z
        dualnegate = lambda z0, z1, zmix, s0, s1: ((1+zmix-z0-z1 if s0 and s1 else zmix) if s0 == s1 else (z1 if s0 else z0)-zmix)
        eq = ([v[i]*z for i, z in enumerate(x) if z] + [v[n+vidx]*x[ij[0]]*x[ij[1]] for vidx, ij in enumerate((i, j) for i in range(n) for j in range(i+1, n)) if x[ij[0]] and x[ij[1]]] +
              [v[dn+j*n+i]*condnegate(v[d+1+xidx*nsubs+j], badsub[j]) for i in range(n) for j in range(nsubs) if x[i]] +
              [v[dn+n*nsubs+j]*condnegate(v[d+1+xidx*nsubs+j], badsub[j]) for j in range(nsubs)] +
              [v[dn+n*nsubs+nsubs+vidx]*dualnegate(v[d+1+xidx*nsubs+ij[0]], v[d+1+xidx*nsubs+ij[1]], quadvars[xidx*nsubs*(nsubs-1)//2+vidx], badsub[ij[0]], badsub[ij[1]]) for vidx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))] + [v[d]])
        constraints.append(sum(eq)*(coeff if not coeff is None else 1) >= (coeff if not coeff is None else 1)) #>=1
    return constraints, objective
  cplex, gurobi, z3 = False, True, False
  if cplex or gurobi or z3: 
    if z3: res = linprog_to_z3(c, None, None, None, None, x_bounds, labels, constraints=constraints_from_vars)
    elif cplex: res = linprog_to_cplex(c, None, None, None, None, x_bounds, labels, constraints=constraints_from_vars)
    else: res = linprog_to_gurobi(c, None, None, None, None, x_bounds, labels, constraints=constraints_from_vars)
    return (res[:d+1], [sum(res[d+1+i*nsubs+j]<<i for i in range(1<<n)) for j in range(nsubs)]) if not res is None else res
"""
def all_symmetries(f, n, mx=None):
  import itertools
  if mx == None: n = mx
  val = nary_func_to_num(f, n)
  group = []
  for comb in itertools.combinations(range(n), mx):
    for perm in itertools.permutations(comb, mx):
      if perm == comb: continue
      term = list(range(n))
      for c, p in zip(comb, perm): term[c] = p
      s = sum(dont_care(f(*(x[term[i]] for i in range(n))))<<j for j, x in enumerate(itertools.product((False, True), repeat=n)))
      if s == val: group.append(perm)
  return group
#print([all_symmetries(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6, i) for i in range(2, 6+1)]); assert False
def check_minterms(coeffs, f, n, nsubs, useminterms=True):
  import itertools
  allsol = [(f(*x), x, [sum(coeffs[i]*x[i] for i in range(n)) +
    sum(coeffs[n+idx]*x[i]*x[j] for idx, (i, j) in enumerate(((i, j) for i in range(n) for j in range(i+1, n)))) +
    sum(coeffs[n*(n+1)//2+j*n+i]*x[i]*s[j] for i in range(n) for j in range(nsubs)) +
    sum(coeffs[n*(n+1)//2+n*nsubs+i]*s[i] for i in range(nsubs)) +
    sum(coeffs[n*(n+1)//2+nsubs*(n+1)+idx]*s[i]*s[j] for idx, (i, j) in enumerate(((i, j) for i in range(nsubs) for j in range(i+1, nsubs)))) +
    coeffs[(n+nsubs)*(n+nsubs+1)//2]
      for s in itertools.product((0,1), repeat=nsubs)])
        for x in itertools.product((0,1), repeat=n)]
  #print(allsol)
  if useminterms:
    assert all(all(z>0 for z in x) for expect, _, x in allsol if expect==0)
    return {t for expect, t, x in allsol if expect!=0 and not expect is None and 0 in x and all(z>=0 for z in x)}
  else:
    assert all(0 in x and all(z>=0 for z in x) for expect, _, x in allsol if expect!=0 and not expect is None)
    return {t for expect, t, x in allsol if expect==0 and all(z>0 for z in x)} #all(all(z>0 for z in x) for expect, _, x in allsol if expect==0)
#https://eprint.iacr.org/2021/1099.pdf 
def iqp_ideal_qubo_encoding_greedy(f, n):
  nsubs, subres, remove_nminterms = 0, [], set()
  #non_minterm_combs, remove_nminterms = find_quadratic_non_minterms(f, n)
  basenum = nary_func_to_num(f, n)
  popcount = sum(int_to_bits(basenum, 1<<n))
  while True:
    #if nsubs == 1: remove_nminterms = set()
    chk = iqp_ideal_qubo_encoding_allsubs(f, n, nsubs, knownsubs=[get_nary_func(x, n) for x in subres], max_non_minterms=True, remove_nminterms=remove_nminterms)
    #if chk is None and nsubs == 0: nsubs = 1; continue
    res, subres = chk
    remove_nminterms = check_minterms(res, f, n, len(subres))
    print(remove_nminterms, popcount)
    if len(remove_nminterms) == popcount:
      #print(iqp_ideal_qubo_encoding_allsubs(f, n, nsubs, knownsubs=[get_nary_func(x, n) for x in subres]))
      res = ilp_ideal_qubo_encoding(f, n, [[get_nary_func(x, n) for x in subres]])
      return res, subres
    nsubs += 1
def iqp_ideal_qubo_encoding_allsubs(f, n, nsubs, coeff=None, knownsubs=[],
                                    subparts=None, strongsubidxs=[],
                                    knownsubidxs=[], max_non_minterms=False,
                                    remove_nminterms=set(), mtermgroups=None,
                                    time_limit=None, threads=None,
                                    solver_metadata=None):
  import itertools, operator
  d = (n+nsubs)*(n+nsubs+1)//2
  dn = n*(n+1)//2
  C = d*2 #(1<<(n+nsubs))**2 #d+1+1
  basenum = nary_func_to_num(f, n)
  popcount = sum(int_to_bits(basenum, 1<<n))
  x_bounds = [(-C, C)]*d + [(0, 2*C)] + [(0, 1)]*(popcount*(1<<(nsubs-len(knownsubs)))) + [(0, 2*C*(d+2))]*((1<<n)*(1<<nsubs))
  c = [0]*d + [0] + [0 for i in range(popcount) for j in range(1<<(nsubs-len(knownsubs)))] + [0 if basenum&(1<<xidx) else 0 for xidx in range(1<<n) for sidx in range(1<<nsubs)]
  labels = [f"c_{i}" for i in range(d+1)] + [f"s{j}_{i}" for i in range(popcount) for j in range(1<<(nsubs-len(knownsubs)))] + [""]*((1<<n)*(1<<nsubs))
  sympairs = all_symmetries(f, n, 2)
  print(sympairs, popcount, (1<<n)-popcount, len(remove_nminterms))
  if not subparts is None:
    subpartdict = {}
    for i in range(1<<n):
      key = ((basenum & (1<<i)) == 0 or True, subparts[i])
      if not key in subpartdict: subpartdict[key] = i
  def constraints_from_vars(v, makevars=None):
    constraints = []
    for sym in sympairs: constraints.append(v[sym[0]] <= v[sym[1]]) #break symmetry on pairs of symmetric variables
    objective = None
    subsym = []
    for k in range(nsubs-len(knownsubs)):
      subsym.append([sum(v[d+1+popcount*i+popidx] for i in range(1<<(nsubs-len(knownsubs))) if (1<<k)&i) for popidx in range(popcount)])
      subsym[-1] = sum(x*(1<<popidx) for popidx, x in enumerate(subsym[-1]))
    def lexcompare(val1, val2):
      assert len(val1) == len(val2)
      blocksize = 10
      constrs, lts, gts = [], [], []
      for i in range(0, len(val1), blocksize):
        c1, c2 = sum(x*(1<<j) for j, x in enumerate(val1[i:i+blocksize])), sum(x*(1<<j) for j, x in enumerate(val2[i:i+blocksize]))
        isgt, islt = makevars([(0,1)]*2)
        slack = makevars([1, 1<<blocksize])[0]
        lastgt = 0 if i==0 else gts[-1]
        constrs.append(islt+isgt <= 1)
        constrs.append(lastgt*(1<<blocksize) + c1 - c2 - islt*slack + isgt*slack == 0)
        lts.append(islt); gts.append(isgt)
      constrs.append(functools.reduce(operator.or_, lts))
      return constrs
    for i in range(len(subsym)):
      for j in range(i+1, len(subsym)):
        constraints.append(subsym[i] <= subsym[j]-1)
    popidx = 0
    mtermgroupvars = {}
    if max_non_minterms: allm = []
    for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
      #if x in remove_nminterms: continue
      fx = f(*x)
      verify = 1 - dont_care(fx)
      s = [sf(*x) for sf in knownsubs]
      if verify == 0:
        slackbools = [v[d+1+popcount*i+popidx] for i in range(1<<(nsubs-len(knownsubs)))]
        eq = sum(slackbools) + makevars([(0, (1<<(nsubs-len(knownsubs)))-1)])[0]
        if max_non_minterms and not x in remove_nminterms:
          if (nsubs-len(knownsubs)) > 0:
            malt = makevars([(0,1)])[0]
            allm.append(malt)
            constraints.append(eq == (1<<(nsubs-len(knownsubs)))-1 + malt)
          else: allm.append(slackbools[0])
        elif (nsubs-len(knownsubs)) > 0:
          constraints.append(eq == (1<<(nsubs-len(knownsubs)))-1) #constraints.append(eq == (1<<(nsubs-len(knownsubs)))-1)
          #objective += (eq - ((1<<(nsubs-len(knownsubs)))-1))*(eq - ((1<<(nsubs-len(knownsubs)))-1))
        popidx += 1
      elif False and verify != 0 and max_non_minterms and not x in remove_nminterms:
        slackbools = makevars([(0,1)]*(1<<(nsubs-len(knownsubs))))
        eq = sum(slackbools) + makevars([(0, (1<<(nsubs-len(knownsubs)))-1)])[0]
        if (nsubs-len(knownsubs)) > 0:
          malt = makevars([(0,1)])[0]
          allm.append(malt)
          constraints.append(eq == (1<<(nsubs-len(knownsubs)))-1 + 1-malt)
        else: allm.append(1-slackbools[0])
        #nmeq = makevars([(0,1)])[0]
        #nm = makevars([(0,1)])[0]
        #allnm.append(nm)
        #nm = makevars([(0,1)]*(1<<(nsubs-len([]))))
        #nmchk = makevars([(0,1)])[0]
        #constraints.append(sum(nm[z] for z in nm) <= (1-nmchk) * len(nm))
        #allnm.append(nmchk)
      for sidx, badsub in enumerate(itertools.product((0,1), repeat=nsubs)): #as+at+s+t+st, a(1-s)+at+(1-s)+t+t-st, as+a(1-t)+s+(1-t)+s-st, a(1-s)+a(1-t)+(1-s)+(1-t)+1+st-s-t -> 2a+2a+2+2+1
        if sidx!=0 and any(y and i in knownsubidxs for i, y in enumerate(badsub)): continue
        badsub = [bs^s[i] if i < len(knownsubs) else bs for i, bs in enumerate(badsub)] #must deal with knownsubs?
        curslack = v[d+1+(popcount*(1<<(nsubs-len(knownsubs)))) + xidx*(1<<nsubs)+sidx]
        #[(n-1)*(n-2)//2-(n-i-1)*(n-i-2)//2+j-1 for i in range(n) for j in range(i+1, n)] #current ij mapping
        #[j*(j-1)//2+i for i in range(n) for j in range(i+1, n)] #simpler but different order
        baseeq = sum([v[i]*z for i, z in enumerate(x) if z] + [v[n+vidx]*x[ij[0]]*x[ij[1]] for vidx, ij in enumerate((i, j) for i in range(n) for j in range(i+1, n)) if x[ij[0]] and x[ij[1]]] +
                [v[dn+j*n+i]*badsub[j] for i in range(n) for j in range(nsubs) if x[i]] +
                [v[dn+n*nsubs+j]*badsub[j] for j in range(nsubs)] +
                [v[dn+n*nsubs+nsubs+vidx]*badsub[ij[0]]*badsub[ij[1]] for vidx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))] + [v[d]] + [-curslack])
        if fx is None and x in mtermgroups:
          ismterm = makevars([(0,1)])[0]
          constraints.append(C*(d+2)*ismterm>=curslack)
          if not mtermgroups[x] in mtermgroupvars: mtermgroupvars[mtermgroups[x]] = []
          mtermgroupvars[mtermgroups[x]].append(ismterm)
        if verify==0 and sidx < (1<<(nsubs-len(knownsubs))):
          if not (max_non_minterms and not x in remove_nminterms) and (nsubs-len(knownsubs)) == 0: constraints.append(0>=curslack)
          #elif not (max_non_minterms and not x in remove_nminterms) and (nsubs-len(knownsubs)) == 1 and sidx==1: constraints.append(C*(d+2)*(1-slackbools[0])>=curslack)
          else: constraints.append(C*(d+2)*slackbools[sidx]>=curslack)
        if False and verify!=0 and sidx < (1<<(nsubs-len(knownsubs))) and max_non_minterms and not x in remove_nminterms:
          constraints.append(C*(d+2)*slackbools[sidx]>=curslack)
        if sidx == 0:
          #objective += (baseeq-verify)*(baseeq-verify)
          eq = baseeq; constraints.append(eq == (0 if fx is None else verify)); continue
        baseeq = baseeq*(coeff if not coeff is None else 1) - eq
        #objective += baseeq*baseeq            
        if any(y and i in strongsubidxs for i, y in enumerate(badsub)):
          condnegate = lambda z, s: 1-2*z if s else 0
          dualnegate = lambda z0, z1, zmix, s0, s1: ((1-z0-z1 if s0 and s1 else 0) if s0 == s1 else (z1 if s0 else z0)-2*zmix)
          badeq = ([v[dn+j*n+i]*condnegate(v[d+1+xidx*nsubs+j], badsub[j]) for i in range(n) for j in range(nsubs) if x[i]] +
              [v[dn+n*nsubs+j]*condnegate(v[d+1+xidx*nsubs+j], badsub[j]) for j in range(nsubs)] +
              [v[dn+n*nsubs+nsubs+vidx]*dualnegate(v[d+1+xidx*nsubs+ij[0]], v[d+1+xidx*nsubs+ij[1]], v[dn+xidx*nsubs*(nsubs-1)//2+vidx], badsub[ij[0]], badsub[ij[1]]) for vidx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))])
          constraints.append(sum(badeq)*(coeff if not coeff is None else 1) >= (coeff if not coeff is None else 1))
        else:
          #known: Cst, Cs, Ct so C(1-s)t=Ct-Cst or Cs(1-t)=Cs-Cst or C(1-s)(1-t)=C-Cs-Ct+Cst
          #constraints.append(sum(badeq)*(coeff if not coeff is None else 1)-sum(eq) >= verify*(coeff if not coeff is None else 1)-verify) #>=1 #+1 #+sum((1<<i)*z for i, z in enumerate(badsub))
          constraints.append(baseeq == verify*(coeff if not coeff is None else 1)-verify)
    for g in mtermgroupvars: constraints.append(sum(mtermgroupvars[g]) <= len(mtermgroupvars[g])-1)
    if max_non_minterms: objective = sum(allm)
    return constraints, objective
  cplex, gurobi, z3 = False, True, False
  if cplex or gurobi or z3: 
    if z3: res = linprog_to_z3(c, None, None, None, None, x_bounds, labels, constraints=constraints_from_vars)
    elif cplex: res = linprog_to_cplex(c, None, None, None, None, x_bounds, labels, constraints=constraints_from_vars)
    else: res = linprog_to_gurobi(
      c, None, None, None, None, x_bounds, labels,
      constraints=constraints_from_vars, time_limit=time_limit, threads=threads,
      solver_metadata=solver_metadata,
    )
    if res is None: return res
    res, subres = (res[:d+1], [nary_func_to_num(knownsubs[j], n) if not knownsubs is None and j < len(knownsubs) else
                              sum((1 if any(not badsub is None and badsub[j-len(knownsubs)] for badsub in (min((badsub for sidx, badsub in enumerate(itertools.product((0,1), repeat=nsubs-len(knownsubs))) if res[d+1+popcount*sidx+popidx]==0), default=None, key=lambda x: sum(x)),)) else 0)<<i
                                  for popidx, i in enumerate(i for i in range(1<<n) if basenum&(1<<i))) for j in range(nsubs)])
    import sys; sys.set_int_max_str_digits(16384)
    print(res, subres)
    #if not max_non_minterms: res = ilp_ideal_qubo_encoding(f, n, [[get_nary_func(x, n) for x in subres]])
    return res, subres
def ilp_ideal_qubo_encoding_allsubs(f, n, nsubs, coeff=None, knownsubs=None,
                                    strongsubidxs=[], knownsubidxs=[],
                                    time_limit=None, threads=None,
                                    solver_metadata=None):
  from scipy.optimize import linprog
  import numpy as np
  import itertools
  d = (n+nsubs)*(n+nsubs+1)//2
  dn = n*(n+1)//2
  C = dn*2 #(1<<(n+nsubs))**2 #d+1+1
  x_bounds = [(-C, C)]*d + [(0, 2*C)] + [(0, 1)]*((1<<n)*nsubs) + [(0, 1)]*((1<<n)*nsubs*(nsubs-1)//2) + [(-C, C)]*((1<<n)//2*nsubs*(2+n)) + [(-C, C)]*((1<<n)*nsubs*(nsubs-1)//2) + [(-C, C)]*((1<<n)*nsubs*(nsubs-1))
  assert d == dn + nsubs*n + nsubs + nsubs*(nsubs-1)//2 #dimensionality check
  #remaining dimensions: [1<<n X nsubs] [1<<n X nsubs*(nsubs-1)//2] [(1<<n)//2*n X nsubs] [1<<n X nsubs] [1<<n X nsubs*(nsubs-1)//2] [1<<n X nsubs*(nsubs-1)//2 X 2]
  basenum = nary_func_to_num(f, n)
  c = [0]*d + [0] + [1 if (1<<i)&basenum==0 else 0 for i in range(1<<n) for _ in range(nsubs)] + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)//2*nsubs*(2+n)) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)*nsubs*(nsubs-1))
  #c = [0]*d + [0] + [1]*((1<<n)*nsubs) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)//2*nsubs*(2+n)) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)*nsubs*(nsubs-1))
  labels = [f"c_{i}" for i in range(d+1)] + [f"s{j}_{i}" for i in range(1<<n) for j in range(nsubs)] + [f"s_{j}_{i}*s_{k}_{i}" for i in range(1<<n) for j in range(nsubs) for k in range(j+1, nsubs)]
  labels += [f"M_{j}_{i}" for i in range((1<<n)//2*n) for j in range(nsubs)] + [f"c_{dn+n*nsubs+j}*s_{j}_{i}" for i in range(1<<n) for j in range(nsubs)]
  labels += [f"c_{dn+(n+1)*nsubs}_{j},{k}*s_{j}_{i}*s_{k}_{i}" for i in range(1<<n) for j in range(nsubs) for k in range(j+1, nsubs)]
  labels += [f"c_{dn+(n+1)*nsubs}_{j},{k}*s_{j if l==0 else k}_{i}" for i in range(1<<n) for j in range(nsubs) for k in range(j+1, nsubs) for l in range(2)]
  assert len(labels) == len(c)
  #print(labels)
  Aeq, Beq, Aineq, Bineq = [], [], [], []
  nonzeroidx = 0
  #Fortet inequalities (binary specification of McCormick) linearize product of two binary variables z=xy  z<=x z<=y z>=x+y-1 z-x<=0 z-y<=0 x+y-z<=1 (0<=z<=1 bound)
  def binary_quadratic(xidx, yidx, zidx): #-z-x<=0 -z+x+y<=1 z-x<=0 z+x-y<=1
    assert xidx < (1<<n)*nsubs
    assert yidx < (1<<n)*nsubs
    assert zidx < (1<<n)*nsubs*(nsubs-1)//2+(1<<n)//2*nsubs*(2+n)+(1<<n)*nsubs*(nsubs-1)//2+(1<<n)*nsubs*(nsubs-1)
    x = [0]*(d+1) + [1 if idx == xidx else 0 for idx in range((1<<n)*nsubs)]
    y = [0]*(d+1) + [1 if idx == yidx else 0 for idx in range((1<<n)*nsubs)]
    z = [1 if idx == zidx else 0 for idx in range((1<<n)*nsubs*(nsubs-1)//2+(1<<n)//2*nsubs*(2+n)+(1<<n)*nsubs*(nsubs-1)//2+(1<<n)*nsubs*(nsubs-1))]
    Aineq.append([-q for q in x] + z); Bineq.append(0)
    Aineq.append([-q for q in y] + z); Bineq.append(0)
    Aineq.append([q+r for q,r in zip(x,y)] + [-q for q in z]); Bineq.append(1)
  #McCormick inequalities (relaxation if not integers): for z=Ms  -z-Cs<=0 -z+Cs+M<=C z-Cs<=0 z+Cs-M<=C  
  #if s==0 then z>=0 z>=M-C z<=0 z<=C+M, if s==1 then z>=-C z>=M z<=C z<=M
  def mccormick_relaxation(Midx, sidx, zidx):
    assert Midx < d-dn
    assert sidx < ((1<<n)*nsubs+(1<<n)*nsubs*(nsubs-1)//2)
    assert zidx < (1<<n)//2*nsubs*(2+n)+(1<<n)*nsubs*(nsubs-1)//2+(1<<n)*nsubs*(nsubs-1)
    M = [0]*dn + [1 if idx == Midx else 0 for idx in range(d-dn)] + [0]
    s = [C if idx == sidx else 0 for idx in range((1<<n)*nsubs+(1<<n)*nsubs*(nsubs-1)//2)]
    z = [1 if idx == zidx else 0 for idx in range((1<<n)//2*nsubs*(2+n)+(1<<n)*nsubs*(nsubs-1)//2+(1<<n)*nsubs*(nsubs-1))]
    Aineq.append([0]*(d+1) + [-q for q in s] + [-q for q in z]); Bineq.append(0)
    Aineq.append(M + s + [-q for q in z]); Bineq.append(C)
    Aineq.append([0]*(d+1) + [-q for q in s] + z); Bineq.append(0)
    Aineq.append([-q for q in M] + s + z); Bineq.append(C)
  for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
    verify = 1 - f(*x)
    nzmax = nonzeroidx + sum(x)
    eq = list(x) + [x[i]*x[j] for i in range(n) for j in range(i+1, n)] + [0]*(d-dn) + [1] + [0]*((1<<n)*nsubs+(1<<n)*nsubs*(nsubs-1)//2) + [1 if i >= nonzeroidx and i < nzmax else 0 for i in range((1<<n)//2*n) for j in range(nsubs)] + [1 if xidx == i else 0 for i in range(1<<n) for j in range(nsubs)] + [1 if xidx == k else 0 for k in range(1<<n) for i in range(nsubs) for j in range(i+1, nsubs)] + [0]*((1<<n)*nsubs*(nsubs-1))
    #eq = [x_i, x_j, x_k, x_i*x_j, x_i*x_k, x_j*x_k, x_i*s, x_j*s, x_k*s, s, 1]
    if verify == 0 or not coeff is None:
      Aeq.append(eq); Beq.append(verify) #==0
    else:
      Aineq.append([-y for y in eq]); Bineq.append(-verify) #>=1
    for badsub in itertools.product((0,1), repeat=nsubs):
      if all(y == 0 for y in badsub) or any(y and i in knownsubidxs for i, y in enumerate(badsub)): continue
      #known: Cst, Cs, Ct so C(1-s)t=Ct-Cst or Cs(1-t)=Cs-Cst or C(1-s)(1-t)=C-Cs-Ct+Cst
      eq = list(x) + [x[i]*x[j] for i in range(n) for j in range(i+1, n)] + [1 if badsub[i] and x[j] else 0 for i in range(nsubs) for j in range(n)] + [1 if badsub[i] else 0 for i in range(nsubs)] + [1 if badsub[i] and badsub[j] else 0 for i in range(nsubs) for j in range(i+1, nsubs)] + [1] + [0]*((1<<n)*nsubs+(1<<n)*nsubs*(nsubs-1)//2) + [(-1 if badsub[j] else 1) if i >= nonzeroidx and i < nzmax else 0 for i in range((1<<n)//2*n) for j in range(nsubs)] + [(-1 if badsub[j] else 1) if xidx == i else 0 for i in range(1<<n) for j in range(nsubs)] + [(-1 if badsub[i] != badsub[j] else 1) if xidx == k else 0 for k in range(1<<n) for i in range(nsubs) for j in range(i+1, nsubs)] + [(1 if badsub[i] != badsub[j] else -1) if xidx == k and (badsub[i] and badsub[j] or badsub[i] and l==1 or badsub[j] and l==0) else 0 for k in range(1<<n) for i in range(nsubs) for j in range(i+1, nsubs) for l in range(2)]
      if coeff == 1:
        Aeq.append(eq); Beq.append(verify)
      else:
        Aineq.append([-y*(coeff if not coeff is None else 1) for y in eq]); Bineq.append(-(verify+(1 if any(y and i in strongsubidxs for i, y in enumerate(badsub)) else 0))*(coeff if not coeff is None else 1)) #>=1
    for i, xi in enumerate(x):
      if xi == 0: continue
      for j in range(nsubs):
        mccormick_relaxation(n*j+i, xidx*nsubs+j, nonzeroidx*nsubs+j)
      nonzeroidx += 1
    offset = 0
    for i in range(nsubs):
      mccormick_relaxation(n*nsubs+i, xidx*nsubs+i, (1<<n)//2*nsubs*n + xidx*nsubs+i)
      for j in range(i+1, nsubs):
        zidx = xidx*nsubs*(nsubs-1)//2+offset
        binary_quadratic(xidx*nsubs+i, xidx*nsubs+j, zidx)
        mccormick_relaxation((n+1)*nsubs+offset, (1<<n)*nsubs+zidx, (1<<n)//2*nsubs*(2+n)+xidx*nsubs*(nsubs-1)//2+offset)
        mccormick_relaxation((n+1)*nsubs+offset, xidx*nsubs+i, (1<<n)//2*nsubs*(2+n) + (1<<n)*nsubs*(nsubs-1)//2 + xidx*nsubs*(nsubs-1)//2*2 + offset*2)
        mccormick_relaxation((n+1)*nsubs+offset, xidx*nsubs+j, (1<<n)//2*nsubs*(2+n) + (1<<n)*nsubs*(nsubs-1)//2 + xidx*nsubs*(nsubs-1)//2*2 + offset*2+1)
        offset += 1
  if not knownsubs is None:
    for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
      for idx, sub in enumerate(knownsubs):
        Aeq.append([0]*d + [0] + [1 if i==xidx and j==idx else 0 for i in range(1<<n) for j in range(nsubs)] + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)//2*nsubs*(2+n)) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)*nsubs*(nsubs-1)))
        Beq.append(sub(*x))
  else:
    for k in range(nsubs): #symmetry breaking
      for l in range(1<<n):
        if (basenum & (1<<l)) == 0: Aeq.append([0]*d + [0] + [1 if j==k and i==l else 0 for i in range(1<<n) for j in range(nsubs)] + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)//2*nsubs*(2+n)) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)*nsubs*(nsubs-1))); Beq.append(0)
    #  for l in range(k+1, nsubs):
    #    Aineq.append([0]*d + [0] + [(1<<i if j==k else -1<<i) if j==k or j==l else 0 for i in range(1<<n) for j in range(nsubs)] + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)//2*nsubs*(2+n)) + [0]*((1<<n)*nsubs*(nsubs-1)//2) + [0]*((1<<n)*nsubs*(nsubs-1))); Bineq.append(0)
  #for row, brow in zip(Aineq, Bineq): print('+'.join(f"{c}*{l}" for l, c in zip(labels, row) if c != 0) + "<=" + str(brow))
  #for row, brow in zip(Aeq, Beq): print('+'.join(f"{c}*{l}" for l, c in zip(labels, row) if c != 0) + "==" + str(brow))
  #print("Constants:", d+1, "Substitution variables:", (1<<n)*nsubs, "Total:", len(c))
  if False:
    subs = [lambda a, b, c, d: a | b, lambda a, b, c, d: c | d]
    compare = ilp_ideal_qubo_encoding(f, n, [subs])[0].tolist()
    compare += [subs[j](*x) for x in itertools.product((0,1), repeat=n) for j in range(nsubs)]
    compare += [subs[j](*x)*subs[k](*x) for x in itertools.product((0,1), repeat=n) for j in range(nsubs) for k in range(j+1, nsubs)]
    nonzeroidx = 0
    for x in itertools.product((0,1), repeat=n):
      for i, xi in enumerate(x):
        if xi == 0: continue
        for j in range(nsubs):
          compare.append(subs[j](*x)*compare[dn+n*j+i])
      nonzeroidx += 1
    compare += [subs[j](*x)*compare[dn+n*nsubs+j] for i in itertools.product((0,1), repeat=n) for j in range(nsubs)]
    compare += [subs[j](*x)*subs[k](*x)*compare[dn+(n+1)*nsubs+0] for x in itertools.product((0,1), repeat=n) for j in range(nsubs) for k in range(j+1, nsubs)]  
    compare += [subs[j if l == 0 else k](*x)*compare[dn+(n+1)*nsubs+0] for x in itertools.product((0,1), repeat=n) for j in range(nsubs) for k in range(j+1, nsubs) for l in range(2)]  
    for row, brow in zip(Aeq, Beq): print(sum(val*l for val, l in zip(compare, row)) == brow, sum(val*l for val, l in zip(compare, row)), brow)
    for row, brow in zip(Aineq, Bineq): print(sum(val*l for val, l in zip(compare, row)) <= brow, sum(val*l for val, l in zip(compare, row)), brow)
    print([sum(compare[d+1+i*nsubs+j]<<i for i in range(1<<n)) for j in range(nsubs)])
    print(compare[:d+1], ilp_ideal_qubo_encoding(f, n, [[lambda a, b, c, d: get_quaternary_func(12850)(a, b, c, d), lambda a, b, c, d: get_quaternary_func(28785)(a, b, c, d)]]))
    print(ilp_ideal_qubo_encoding(f, n, [[lambda a, b, c, d: get_quaternary_func(12850)(a, b, c, d), lambda a, b, c, d: get_quaternary_func(28785)(a,b,c,d)]], None))
  if n <= 5 or nsubs - len([] if knownsubs is None else knownsubs) <= 1:
    cplex, gurobi, z3, glpk = False, True, False, False
  else:
    cplex, gurobi, z3, glpk = False, True, False, False
  if glpk:
    from glpk import glpk
    res = glpk(c, A_ub=Aineq, b_ub=Bineq, A_eq=None if len(Aeq) == 0 else Aeq, b_eq=None if len(Beq) == 0 else Beq, bounds=x_bounds, scale=False, solver="mip",
               mip_options={'nomip': False, 'backtrack':'bestp', 'branch':'pcost', 'cuts':'all', 'fpump':True, 'intcon': [i for i, x in enumerate(x_bounds) if x!=(0,1)], 'bincon': [i for i, x in enumerate(x_bounds) if x==(0,1)]})
    print(res.x)
  elif cplex or gurobi or z3: 
    if z3: res = linprog_to_z3(c, Aineq, Bineq, Aeq, Beq, x_bounds, labels)
    elif cplex: res = linprog_to_cplex(c, Aineq, Bineq, Aeq, Beq, x_bounds, labels)
    else: res = linprog_to_gurobi(
      c, Aineq, Bineq, Aeq, Beq, x_bounds, labels,
      time_limit=time_limit, threads=threads,
      solver_metadata=solver_metadata,
    )
    return (res[:d+1], [sum(res[d+1+i*nsubs+j]<<i for i in range(1<<n)) for j in range(nsubs)]) if not res is None else res
  else:
    res = linprog(c, A_ub=Aineq, b_ub=Bineq, A_eq=None if len(Aeq) == 0 else Aeq, b_eq=None if len(Beq) == 0 else Beq, bounds=x_bounds, method="highs", integrality=1)
    if not res.x is None:
      #for row, brow in zip(Aeq, Beq): print(sum(val*l for val, l in zip(np.rint(res.x).astype(np.int64), row)) == brow, sum(val*l for val, l in zip(np.rint(res.x).astype(np.int64), row)), brow)
      #for row, brow in zip(Aineq, Bineq): print(sum(val*l for val, l in zip(np.rint(res.x).astype(np.int64), row)) <= brow, sum(val*l for val, l in zip(np.rint(res.x).astype(np.int64), row)), brow)
      print(np.rint(res.x).astype(np.int64))
    #print(res)
    return np.rint(res.x[:d+1]).astype(np.int64) if not res.x is None else None, [sum(np.rint(res.x[d+1+i*nsubs+j]).astype(np.int64)<<i for i in range(1<<n)) for j in range(nsubs)] if not res.x is None else res.x
def ilp_ideal_qubo_encoding(
    f, n, subs, coeff=None, nomin=False, funcevals=None,
    strongsubidxs=[], knownsubidxs=[], *, time_limit=None,
    threads=None, solver_metadata=None,
): #coeff==1 is not relaxed
  from scipy.optimize import linprog
  import numpy as np
  import itertools
  nsubs = len(subs[0])
  d = (n+nsubs)*(n+nsubs+1)//2
  dn = n*(n+1)//2
  C = d*2 #dn*2 #(1<<(n+nsubs))**2 #d+1+1
  x_bounds = [(-C, C)]*d + [(0, 2*C)] if nomin else [(-C, C)]*d+[(0, 2*C)] + [(0, C)]*d + [(0, 1)]*d + [(0, C)] #+ [(0, 1)]*nsubs #[(-n+1, n-1)]*n+[(0,n//2)]*(dn-n)+[(-C, C)]*(d-dn+1)
  allbest = []
  #zero or one zero range where C=abs(max(x_bounds)): (xn, xCn) while two zeros (x(n-1), xC(n-1)) so xC(n-1) < xn in this case x*12*9<x*10
  # Exact lexicographic order for the legacy one-shot objective:
  #   1. minimum max |Q|, 2. minimum nnz(Q).
  # There are d support indicators, so d+1 makes a one-unit max-|Q|
  # improvement strictly dominate every possible change in support.
  c = [0]*d + [0] + ([] if nomin else [0]*d + [1]*d + [d+1]*1) #introduce new variables to do absolute value abs(x_i)=y_i where -y_i<=x_i<=y_i
  #sign(abs(x_i))=sign(y_i)=z_i where y_i<=Cz_i
  Aeq, Beq, Aineq, Bineq = [], [], [], []
  fdict = {}
  for x in itertools.product((0,1), repeat=n) if funcevals is None else funcevals:
    fx = f(*x)
    verify = 1 - dont_care(fx)
    fdict[x] = (verify, len(Aeq), len(Aineq))
    eq = list(x) + [x[i]*x[j] for i in range(n) for j in range(i+1, n)] + [0]*(d-dn) + [1] + ([] if nomin else [0]*d + [0]*d + [0])
    #eq = [x_i, x_j, x_k, x_i*x_j, x_i*x_k, x_j*x_k, x_i*s, x_j*s, x_k*s, s, 1]
    if verify == 0 or not coeff is None:
      Aeq.append(eq); Beq.append(verify) #==0
    else:
      Aineq.append([-y for y in eq]); Bineq.append(-(0 if fx is None else verify)) #>=1
    for badsub in itertools.product((0,1), repeat=nsubs):
      if all(y == 0 for y in badsub) or any(y and i in knownsubidxs for i, y in enumerate(badsub)): continue
      eq = list(x) + [x[i]*x[j] for i in range(n) for j in range(i+1, n)] + [0]*(d-dn) + [1] + ([] if nomin else [0]*d + [0]*d + [0])
      if coeff == 1:
        Aeq.append(eq); Beq.append(0 if fx is None else verify)
      elif False and any(y and i in strongsubidxs for i, y in enumerate(badsub)):
        Aineq.append([0]*len(eq)); Bineq.append(-(coeff if not coeff is None else 1))
      else:
        Aineq.append([-y*(coeff if not coeff is None else 1) for y in eq]); Bineq.append(-((0 if fx is None else verify)+(1 if any(y and i in strongsubidxs for i, y in enumerate(badsub)) else 0))*(coeff if not coeff is None else 1)) #>=1
  if not nomin:
    for idx in range(d):
      neg = [-1 if i == idx else 0 for i in range(d)]
      pos = [1 if i == idx else 0 for i in range(d)]
      Aineq.append(neg + [0] + neg + [0]*d + [0]); Bineq.append(0) #-x_i-y_i<=0
      Aineq.append(pos + [0] + neg + [0]*d + [0]); Bineq.append(0) #x_i-y_i<=0
      Aineq.append([0]*d + [0] + pos + [C*x for x in neg] + [0]); Bineq.append(0) #y_i-Cz_i<=0
      Aineq.append([0]*d + [0] + pos + [0]*d + [-1]); Bineq.append(0) #x_i-y_i<=0
    #for idx in range(nsubs):
    #  pos = [0]*dn + [y for i in range(nsubs) for y in [1 if i == idx else 0 for _ in range(n)]] + [1 if i == idx else 0 for i in range(nsubs)] + [1 if i == idx or j == idx else 0 for i in range(nsubs) for j in range(i+1, nsubs)]
    #  Aineq.append([0]*d + [0] + [0]*d + pos + [-(nsubs+n) if i == idx else 0 for i in range(nsubs)]); Bineq.append(0) #y_i-Cz_i<=0
  def updfunc(idx, sub, upd=None):
    for x in itertools.product((0,1), repeat=n) if funcevals is None else funcevals:
      verify, eqidx, ineqidx = fdict[x]
      s = [sf(*x) for sf in sub]
      eq = [y for si in s for y in [z*si for z in x]] + s + [s[i]*s[j] for i in range(nsubs) for j in range(i+1, nsubs)]
      if verify == 0 or not coeff is None:
        if not upd is None: upd(0, eqidx, dn, eq)
        else: Aeq[eqidx][dn:d] = eq
      else:
        if not upd is None: upd(1, ineqidx, dn, [-y for y in eq])
        else: Aineq[ineqidx][dn:d] = [-y for y in eq]
        ineqidx+=1
      for badsub in itertools.product((0,1), repeat=nsubs):
        if all(y == 0 for y in badsub) or any(y and i in knownsubidxs for i, y in enumerate(badsub)): continue
        bs = [1 - si if bs else si for si, bs in zip(s, badsub)] #bad substitution
        if False and any(y and i in strongsubidxs for i, y in enumerate(badsub)):
          eq = [y for i, si in enumerate(bs) for y in [z*(si-s[i]) for z in x]] + [si-s[i] for i, si in enumerate(bs)] + [bs[i]*bs[j]-s[i]*s[j] for i in range(nsubs) for j in range(i+1, nsubs)]
        else:
          eq = [y for si in bs for y in [z*si for z in x]] + bs + [bs[i]*bs[j] for i in range(nsubs) for j in range(i+1, nsubs)]        
        if not upd is None: upd(1, ineqidx, dn, [-y*(coeff if not coeff is None else 1) for y in eq])
        else: Aineq[ineqidx][dn:d] = [-y*(coeff if not coeff is None else 1) for y in eq]
        ineqidx+=1
  def pfunc(res, idx, sub):
    if len(subs) > 256 and not res is None: print(res, [(nary_func_to_num(sf, n), n) for sf in sub]) #[nary_func_to_num(sf, n) for sf in sub], [num_func_to_formula(nary_func_to_num(sf, n), n) for sf in sub]
    #if n > 3 and not res is None: assert valid_nary_combs(n, [set(nary_func_to_count_nums(sf, n)) for sf in sub]), [nary_func_to_count_nums(sf, n) for sf in sub]
  cplex, gurobi = False, False
  try:
    import gurobipy
  except ModuleNotFoundError:
    pass
  else:
    gurobi = True
  if cplex or gurobi:
    if cplex: res = linprog_to_cplex(c, Aineq, Bineq, Aeq, Beq, x_bounds, updfunc=updfunc, updenum=enumerate(subs), cb=pfunc)
    else: res = linprog_to_gurobi(
      c, Aineq, Bineq, Aeq, Beq, x_bounds,
      updfunc=updfunc, updenum=enumerate(subs), cb=pfunc,
      time_limit=time_limit, threads=threads,
      solver_metadata=solver_metadata,
    )
    allbest.extend([x[:d+1] if not x is None else x for x in res])
  else:
    for idx, sub in enumerate(subs):
      updfunc(idx, sub)
      res = linprog(c, A_ub=None if len(Aineq) == 0 else Aineq, b_ub=None if len(Bineq) == 0 else Bineq, A_eq=None if len(Aeq) == 0 else Aeq, b_eq=None if len(Beq) == 0 else Beq, bounds=x_bounds, method="highs", integrality=1)
      allbest.append(np.rint(res.x[:d+1]).astype(np.int64) if not res.x is None else res.x) #res.success
      if not allbest[-1] is None and (allbest[-1][:d] == 0).all(): allbest[-1][d] = np.sign(allbest[-1][d])
      pfunc(allbest[-1], idx, sub)
  return allbest
def bitcount(x):
  b = 0
  while x > 0: x&=x-1; b+=1
  return b
def find_ideal_qubo_encoding_allsubs_tree(f, n, nsubs, coeff=None, knownsubs=[], strongsubidxs=[]):
  import itertools, functools, operator
  extensions = list(sorted(itertools.product((1,0), repeat=nsubs), key=lambda x: all(z==x[0] for z in x[1:])))
  #extensions = list(itertools.product((0,1), repeat=nsubs))
  s = [[x] for x in extensions]
  basenum = nary_func_to_num(f, n)
  #bitorder = list(reversed([i for j in range(n+1) for i in range(1<<n) if j==sum(1 if i&(1<<k)!=0 else 0 for k in range(n))]))
  bitorder = list(([i for l in range(2) for j in range(n+1) for i in range(1<<n) if (((basenum&(1<<i))!=0)^(l==0)) and (j==sum(1 if i&(1<<k)!=0 else 0 for k in range(n)))]))
  #bitorder = list([i for j in range(2) for i in range((1<<n)) if (basenum&(1<<i)!=0) ^ (j==0)])
  #bitorder = list([i for j in range(2) for i in range((1<<n)-1,-1,-1) if (basenum&(1<<i)!=0) ^ (j==0)])
  #bitorder = list(range(1<<n))
  funcevals = list(itertools.product((0,1), repeat=n))
  funcevals = [funcevals[i] for i in bitorder]
  print(hex(basenum), bitorder, funcevals, num_func_to_formula(basenum, n, to_cnf=False))
  while len(s) != 0:
    subs = s.pop()
    tots = [sum(x[i]<<bitorder[j] for j, x in enumerate(subs)) for i in range(nsubs)]
    if any(tots[i] > tots[i+1] for i in range(nsubs-1)): continue
    if any((x & ~basenum) != 0 for x in tots): continue
    if bitcount(functools.reduce(operator.and_, (basenum, *tots))) >= bitcount(basenum)*2//3: continue
    #print(len(subs), hex(basenum), [hex(x) for x in tots])
    check = ilp_ideal_qubo_encoding(f, n, [knownsubs+[get_nary_func(x, n) for x in tots]], coeff, True, funcevals=funcevals[:len(subs)], strongsubidxs=strongsubidxs)[0]
    if not check is None:
      if len(subs) == 1<<n: print("Solution:", [hex(x) for x in tots], [num_func_to_formula(x, n, to_cnf=False) for x in tots], subs, check, hex(basenum), bitcount(basenum), [bitcount(x) for x in tots], [bitcount(x&basenum) for x in tots], [bitcount(tots[i]&tots[j]) for i in range(nsubs) for j in range(i+1, nsubs)], [num_func_to_formula(x^basenum, n, to_cnf=False) for x in tots])
      if len(subs) == 1<<n and strongsubidxs != []:
        assert iqp_ideal_qubo_encoding_allsubs(lambda *args: get_nary_func(tots[0], n)(*args[:-1])==args[-1], n+1, 1, knownsubs=[lambda *args: get_nary_func(tots[1], n)(*args[:-1])]) is None
      else: #eliminate symmetric cases in 2 variables by making the first always larger than the second
        s.extend([subs + [x] for x in extensions])
def find_ideal_qubo_encoding(f, subs):
  import itertools
  allbest = []
  for idx, sub in enumerate(subs):
    best, num_zeros = [], -1
    for C in itertools.product((0,-1,1,-2,2,3), repeat=10):
      z = sum(1 for x in C[:-1] if x == 0)
      if z < num_zeros: continue
      c_0, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9 = C; c_10, firstcheck = -4, True
      for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)):
        verify = 1 - f(x_i, x_j, x_k)
        s = sub(x_i, x_j, x_k)
        check = c_0*x_i+c_1*x_j+c_2*x_k+c_3*x_i*x_j+c_4*x_i*x_k+c_5*x_j*x_k+c_6*x_i*s+c_7*x_j*s+c_8*x_k*s+c_9*s+c_10
        if firstcheck:
          if verify == 0 and check < 0: c_10 -= check; check = 0
          elif verify != 0 and check <= 0: c_10 -= check - 1; check = 1
          if verify == 0: firstcheck = False
        #if verify != check: break
        if (verify == 0) != (check == 0) or check < verify: break
        s = 1 - s #bad substitution
        check = c_0*x_i+c_1*x_j+c_2*x_k+c_3*x_i*x_j+c_4*x_i*x_k+c_5*x_j*x_k+c_6*x_i*s+c_7*x_j*s+c_8*x_k*s+c_9*s+c_10
        if check < verify: break
      else:
        if z > num_zeros or z == num_zeros and sum(abs(x) for x in C) < sum(abs(x) for x in best[-1][:-1]): best, num_zeros = [C + (c_10,)], z
        elif z == num_zeros and sum(abs(x) for x in C) == sum(abs(x) for x in best[-1][:-1]):
          best.append(C + (c_10,))
    allbest.append((idx, best))
  return allbest
allbinarysubs = [lambda a, b, c: a & b, lambda a, b, c: 1-(a & b), lambda a, b, c: a | b, lambda a, b, c: 1-(a | b),
                                lambda a, b, c: a ^ b, lambda a, b, c: 1-(a ^ b), lambda a, b, c: a & (1-b), lambda a, b, c: (1-a) | b,
                                lambda a, b, c: (1-a) & b, lambda a, b, c: a | (1-b)]
allternarysat = [lambda a, b, c: a | b | c, lambda a, b, c: a | b | (1-c), lambda a, b, c: a | (1-b) | c, lambda a, b, c: (1-a) | b | c,
                 lambda a, b, c: a | (1-b) | (1-c), lambda a, b, c: (1-a) | b | (1-c), lambda a, b, c: (1-a) | (1-b) | c, lambda a, b, c: (1-a) | (1-b) | (1-c)]
def all_cnf_binary_ops():
  from sympy import Symbol
  from sympy.logic.boolalg import to_cnf, Xor, Nand, Nor, Xnor, Implies
  a, b, c = Symbol("a"), Symbol("b"), Symbol("c")
  print(to_cnf(a & b), to_cnf(Nand(a, b)), to_cnf(a | b), to_cnf(Nor(a, b)), to_cnf(Xor(a, b)), to_cnf(Xnor(a, b)), to_cnf(Implies(a, b)), to_cnf(~Implies(a, b)), to_cnf(Implies(b, a)), to_cnf(~Implies(b, a)))
def get_ternary_func(val): return lambda a, b, c: 1 if (val & (1<<(a * 4 + b * 2 + c))) != 0 else 0
def get_quaternary_func(val): return lambda a, b, c, d: 1 if (val & (1<<(a * 8 + b * 4 + c * 2 + d))) != 0 else 0
def get_quinary_func(val): return lambda a, b, c, d, e: 1 if (val & (1<<(a * 16 + b * 8 + c * 4 + d * 2 + e))) != 0 else 0
def get_nary_func(val, n):
  return lambda *args: 1 if val & (1<<(sum(args[n-1-i]<<i for i in range(n)))) != 0 else 0
def get_nary_count_func(counts):
  return lambda *args: 1 if sum(args) in counts else 0
#assert nary_func_to_num(lambda a, b, c: c ^ (a & (1-b)), 3) == nary_func_to_num(get_nary_func(nary_func_to_num(lambda a, b, c: c ^ (a & (1-b)), 3), 3), 3)
def int_to_bits(x, l): return [1 if x&(1<<i)!=0 else 0 for i in range(l-1,-1,-1)]
def num_func_to_popcount(num, n, mask=-1):
  s, ms, ns, nms = set(), set(), set(), set()
  for i in range(1<<n):
    c = sum(int_to_bits(i,n))
    if num&(1<<i):
      if mask&(1<<i): ms.add(c)
      else: s.add(c)
    elif mask&(1<<i): nms.add(c)
    else: ns.add(c)
  return s, ms, ns, nms
def nary_func_to_count_nums(f, n):
  import itertools
  counts = {(1 if f(*x) else -1)*(sum(x)+1) for x in itertools.product((0,1), repeat=n)}
  assert len(counts & {-x for x in counts}) == 0
  return {x-1 for x in counts if x>0}
def all_nary_count_combs(n):
  import itertools
  for i in range(1, n+1):
    for comb in itertools.combinations(range(1, n+1), i):
      #assert nary_func_to_count_nums(get_nary_count_func(set(comb)), n) == set(comb)
      yield set(comb)
def subsets_k(collection, k): yield from partition_k(collection, k, k)
def partition_k(collection, min, k, maxsize=2):  
  if len(collection) == 1:
    yield [collection]
    return
  first = collection[0]
  for smaller in partition_k(collection[1:], min - 1, k):
    if any(len(x)>maxsize for x in smaller): continue
    if len(smaller) > k: continue
    if len(smaller) >= min:
      for n, subset in enumerate(smaller):
        if len(subset) == maxsize: continue
        yield smaller[:n] + [[first] + subset] + smaller[n+1:]
    if len(smaller) < k: yield [[first]] + smaller
def partition_groups(collection, groups):
  if len(groups) == 1: yield [collection]; return
  import itertools
  for selection in itertools.combinations(range(len(collection)), groups[0]):
    yield from [[[collection[i] for i in selection]] + x for x in partition_groups([collection[i] for i in range(len(collection)) if not i in selection], groups[1:])]
def valid_nary_combs(n, combs):
  import functools, operator, itertools
  negset = frozenset({0}) #all case and the singular negative case (for 3CNF it is 0)
  combs = [set(comb) - negset for comb in combs]
  basesets = {frozenset(set(range(n+1)) - set(functools.reduce(operator.or_, combs)) - negset), negset}
  for i in range(len(combs), 1, -1):
    for subcombs in itertools.combinations(combs, i):
      inallsets = frozenset(functools.reduce(operator.and_, subcombs))
      if len(inallsets) != 0:
        basesets.add(inallsets)
        combs = [comb - inallsets for comb in combs]
  #if sum(len(x)==0 for x in combs) > len(combs)-2: return False
  basesets |= {frozenset(comb) for comb in combs}
  return all(len(x) <= 2 for x in basesets)
def stirling_numbers_second_kind(n, k):
  import math
  return sum((-1 if ((k-i) & 1) != 0 else 1)*(i**n)*math.comb(k, i) for i in range(k+1))//math.factorial(k)
#C0*z+C1*z*(z-1)//2+C2*z(z in sums1)+C3*z*(z in sums2)+C4*(z in sums1)+C5*(z in sums2)+C6(z in sums2)(z in sums1)+C7
#z=sum(x), C0=-n+1, C1=1, C7=n(n-1)//2, C6=C3*C4
def find_quadratic_non_minterms(f, n):
  import itertools
  import numpy as np
  minterms = np.array([x for x in itertools.product((0,1), repeat=n) if f(*x)])
  non_minterm_combs = []
  for linquad in (1, 2):
    allcombs = set(tuple(x) for x in itertools.product((0,1), repeat=linquad))
    for comb in itertools.combinations(range(n), linquad):
      z = allcombs - set(tuple(x) for x in np.unique(minterms[:,comb], axis=0).tolist())
      if len(z) != 0: non_minterm_combs.append((comb, z))
  return non_minterm_combs, [x for x in itertools.product((0,1), repeat=n) if any(tuple([x[i] for i in z[0]])==q for z in non_minterm_combs for q in z[1])]
#print(find_quadratic_non_minterms(lambda a,b,c,d,e,f: (2*a+b)**2==8*c+4*d+2*e+f, 6)); assert False
def ilp_linear_eq_encoding(f, n, Cmin=None, Cmax=None, Cminr=None, Cmaxr=None):
  import itertools
  from gurobipy import Env, Model, GRB, read
  def indicator_constraint(x, y, z, M): #x<=y <== z where M is max(x)-min(y)
    return x<=y+(M+1)*(1-z)
  with Env(empty=True) as env:
    env.start()
    with Model(env=env) as m:
      m.setParam(GRB.Param.MIPFocus, 1)
      m.setParam(GRB.Param.IntegralityFocus, 1)
      m.setParam(GRB.Param.NoRelHeurWork, 10)
      basenum = nary_func_to_num(f, n)
      popcount = sum(int_to_bits(basenum, 1<<n))
      non_minterm_combs, remove_nminterms = find_quadratic_non_minterms(f, n)
      print("Minterms:", popcount, "Remove non-minterms:", len(remove_nminterms))
      C = 1<<(n-1) #popcount
      if Cmin is None: Cmin = -C
      if Cmax is None: Cmax = C
      if Cminr is None: Cminr = min(n*Cmin, 0)
      if Cmaxr is None: Cmaxr = max(n*Cmax, 0)
      vs = m.addVars(range(n), lb=Cmin, ub=Cmax, vtype=GRB.INTEGER, name=["c_" + str(i) for i in range(n)])      
      constrs, minsums, maxsums = [vs[0]>=0], [], [] #anchor one polarity to halve search space
      gs, bs = m.addVars(Cmaxr-Cminr+1, lb=0, ub=1, vtype=GRB.BINARY), m.addVars(Cmaxr-Cminr+1, lb=0, ub=1, vtype=GRB.BINARY)
      for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
        if x in remove_nminterms: continue
        verify = 1 - f(*x)
        s = m.addVars(Cmaxr-Cminr+1, lb=0, ub=1, vtype=GRB.BINARY)
        constrs.append(sum([s[i] for i in range(len(s))])==1)
        constrs.append(sum((Cminr+i)*s[i] for i in range(len(s)))==sum([vs[i] for i in range(n) if x[i]]))
        if verify == 0:
          minsums.append(s) #minsums.append(sum([vs[i] for i in range(n) if x[i]]))
        else:
          maxsums.append(s) #maxsums.append(sum([vs[i] for i in range(n) if x[i]]))
      constrs.extend([len(minsums)*gs[i]>=sum([x[i] for x in minsums]) for i in range(len(gs))])
      constrs.extend([len(maxsums)*bs[i]>=sum([x[i] for x in maxsums]) for i in range(len(bs))])
      constrs.extend([gs[i]+bs[i]<=1 for i in range(Cmaxr-Cminr+1)])
      """
      minmax = m.addVars(2, lb=-n*C, ub=n*C, vtype=GRB.INTEGER)
      constrs.extend([x >= minmax[0] for x in minsums])
      constrs.extend([x <= minmax[1] for x in minsums])
      #constrs.extend([x!=y for x in minsums for y in maxsums])
      bs = m.addVars(len(minsums)*len(maxsums), lb=0, ub=1, vtype=GRB.BINARY)
      #x!=y in ILP is x-y<=-1+My and x-y>=1-(1-y)M where M=max(x)-min(y)+1
      constrs.extend([x-y<=-1+(2*n*C+1)*bs[i*len(maxsums)+j] for i, x in enumerate(minsums) for j, y in enumerate(maxsums)])
      constrs.extend([x-y>=1-(2*n*C+1)*(1-bs[i*len(maxsums)+j]) for i, x in enumerate(minsums) for j, y in enumerate(maxsums)])
      m.setObjective((minmax[1]-minmax[0])*n*C*C + sum(vs[i]*vs[i] for i in range(n)), GRB.MINIMIZE)
      """
      m.setObjective(sum([gs[i] for i in range(len(gs))]), GRB.MINIMIZE)
      m.addConstrs((x for x in constrs))
      m.update()
      m.optimize()
      res = [int(round(v.x)) for v in m.getVars()][:n] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED:
        print("Minterm values:", {sum(res[i]*x[i] for i in range(n)) for xidx, x in enumerate(itertools.product((0,1), repeat=n)) if f(*x)}, "Non-minterm values:", {sum(res[i]*x[i] for i in range(n)) for xidx, x in enumerate(itertools.product((0,1), repeat=n)) if (1-f(*x)) and not x in remove_nminterms}, "Quadratics:", non_minterm_combs)
      return res
      vs = m.addVars(range(n+1), lb=-C, ub=C, vtype=GRB.INTEGER, name=["c_" + str(i) for i in range(n+1)]) #dont include constant to zero-base, as it explodes solution space
      csoffs, cs = 0, 2*C+1
      #csoffs, cs = -popcount//2, popcount+1
      negslacks = m.addVars((1<<n) - popcount, lb=0, ub=C, vtype=GRB.INTEGER)
      bs = m.addVars(range((1<<n)*cs), lb=0, ub=1, vtype=GRB.BINARY)
      constrs, minidx, maxidx = [], [], [] # [vs[0]>=0], [], [] #anchor one polarity to halve search space
      nidx = 0
      for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
        if x in remove_nminterms: continue
        verify = 1 - f(*x)
        if verify == 0:
          constrs.append(sum([vs[i] for i in range(n) if x[i]] + [vs[n]] + [-(csoffs+i)*bs[xidx*cs+i] for i in range(cs)]) == 0)
          constrs.append(sum(bs[xidx*cs+i] for i in range(cs)) == 1)
          minidx.append(xidx)          
        else:
          constrs.append(sum([vs[i] for i in range(n) if x[i]] + [vs[n], negslacks[nidx]] + [-(csoffs+i)*bs[xidx*cs+i] for i in range(cs)]) == 0)
          constrs.append(sum(bs[xidx*cs+i] for i in range(cs)) == 1)
          constrs.append(C*bs[xidx*cs+0] >= negslacks[nidx]) #they must both be zero or non-zero
          constrs.append(bs[xidx*cs+0] <= negslacks[nidx])
          nidx+=1
          maxidx.append(xidx)
      notiszero = m.addVars(2*cs, lb=0, ub=1, vtype=GRB.BINARY)
      for i in range(cs):
        if i == 0: continue
        minsum, maxsum = sum(bs[xidx*cs+i] for xidx in minidx), sum(bs[xidx*cs+i] for xidx in maxidx)
        constrs.extend([minsum >= notiszero[i*2], minsum <= (1<<n)*notiszero[i*2],
                        maxsum >= notiszero[i*2+1], maxsum <= (1<<n)*notiszero[i*2+1],
                        notiszero[i*2]+notiszero[i*2+1]<=1])
      maxrange = m.addVars(cs-1, lb=0, ub=1, vtype=GRB.BINARY)
      for i in range(cs-1):
        constrs.extend([sum(notiszero[j*2] for j in range(i+1, cs)) + maxrange[i] >= 1,
                        sum(notiszero[j*2] for j in range(i+1, cs)) + cs*maxrange[i] <= cs])
      m.addConstrs((x for x in constrs))
      m.setObjective((cs-sum(maxrange[i] for i in range(cs-1)))*n*C*C + sum(vs[i]*vs[i] for i in range(n)), GRB.MINIMIZE)
      #m.setObjective(sum(notiszero[i*2] for i in range(cs))*cs*n*C*C + (cs-sum(maxrange[i] for i in range(cs-1)))*n*C*C + sum(vs[i]*vs[i] for i in range(n)), GRB.MINIMIZE)
      #m.setObjective(sum(notiszero[i*2] for i in range(cs))*cs + cs-sum(maxrange[i] for i in range(cs-1)), GRB.MINIMIZE)
      #m.setObjective(sum(notiszero[i*2] for i in range(cs))*n*C*C + sum(vs[i]*vs[i] for i in range(n)), GRB.MINIMIZE)
      #m.setObjective(sum(i*notiszero[i*2] for i in range(cs)) + vs[n], GRB.MINIMIZE)
      m.update()
      m.optimize()      
      res = [int(round(v.x)) for v in m.getVars()][:n+1] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED:
        print("Minterm values:", [csoffs+i for i in range(cs) if any(bs[xidx*cs+i].getAttr(GRB.Attr.X) for xidx in minidx)], "Non-minterm values:", [csoffs+i for i in range(cs) if any(bs[xidx*cs+i].getAttr(GRB.Attr.X) for xidx in maxidx)], "Quadratics:", non_minterm_combs)
        print([(f(*x), sum(a*b for a, b in zip(res, x)) + 2*sum([1 for comb in non_minterm_combs for q in comb[1] if tuple([x[z] for z in comb[0]]) == q])) for x in itertools.product((0,1), repeat=n)])
      return res
def ilp_factor_qubo_encoding(f, n, nsubs, is_symmetric=False, is_square=False, lineq=None):
  def fortet_inequalities(x, y, z): #-z-x<=0 -z+x+y<=1 z-x<=0 z+x-y<=1
    return [z-x<=0, z-y<=0, x+y-z<=1]
  def mccormick_inequalities(z, M, s, C): #C is the worst-case bound
    return [-z-C*s<=0, -z+C*s+M<=C, z-C*s<=0, z+C*s-M<=C]
  def abs_inequalities(z, M):
    return [z>=M, z>=-M]
  import pulp, itertools
  from pulp import LpProblem, LpVariable, lpSum, LpStatus, value
  basenum = nary_func_to_num(f, n)
  popcount = sum(int_to_bits(basenum, 1<<n))
  non_minterm_combs, remove_nminterms = find_quadratic_non_minterms(f, n)
  N = n+nsubs+1
  C = 2*N
  prob = LpProblem("ILP_Factor_QUBO_Encoding")
  vs = [LpVariable(f"c_{i}", -C, C, cat='Integer') for i in range(2*N)]
  ve = [LpVariable(f"ve_{i}", cat='Binary') for i in range(2*2*nsubs*(nsubs-1)//2)]
  sb = [LpVariable(f"sb_{i}", cat='Binary') for i in range(popcount*(1<<nsubs))]
  if is_symmetric:
    for i in range(1, n): prob += vs[0] == vs[i]; prob += vs[N] == vs[N+i]
  if is_square:
    for i in range(N): prob += vs[i] == vs[N+i]
  if not lineq is None:
    for i in range(1, len(lineq)): prob += vs[0] == vs[i]
    for i in range(1, len(lineq)): prob += vs[N] == vs[N+i]
    #vs = [lineq[i%N]*vs[(i//N)*N] if i < len(lineq) else vs[i] for i in range(2*N)]
    vs = [lineq[i%N]*vs[(i//N)*N] if i % N < len(lineq) else vs[i] for i in range(2*N)]
  for i in range(nsubs-1):
    prob += vs[n+i] <= vs[n+i+1]
    prob += vs[N+n+i] <= vs[N+n+i+1]
  popidx = 0
  for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
    if x in remove_nminterms: continue
    verify = 1 - f(*x)
    if verify == 0:
      slackbools = [sb[popcount*i+popidx] for i in range(1<<nsubs)]
      eq = sum(slackbools) + LpVariable(f"eq_{popidx}", 0, (1<<nsubs)-1, cat='Integer')
      prob += eq == (1<<nsubs)-1
      popidx += 1
    for sidx, badsub in enumerate(itertools.product((0,1), repeat=nsubs)): #as+at+s+t+st, a(1-s)+at+(1-s)+t+t-st, as+a(1-t)+s+(1-t)+s-st, a(1-s)+a(1-t)+(1-s)+(1-t)+1+st-s-t -> 2a+2a+2+2+1
      lside, rside = sum([vs[i] for i in range(n) if x[i]] + [vs[n+i] for i in range(nsubs) if badsub[i]] + [vs[N-1]]), sum([vs[N+i] for i in range(n) if x[i]] + [vs[N+n+i] for i in range(nsubs) if badsub[i]] + [vs[2*N-1]])
      ves = [ve[2*2*idx+2*badsub[ij[0]]+badsub[ij[1]]] for idx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))]
      if verify==0:            
        if is_square:
          slackvar = LpVariable(f"z_{xidx}_{sidx}", -C*N, C*N, cat='Integer')
          prob += lside - slackbools[sidx]*slackvar == 0 #should likely remove this quadratic to be consistent
        else:
          #slackvars = m.addVars(2, lb=-C*N, ub=C*N, vtype=GRB.INTEGER)
          #iszero = m.addVars(2, lb=0, ub=1, vtype=GRB.BINARY)
          #constrs.extend([lside - iszero[0]*slackvars[0] == 0, rside - iszero[1]*slackvars[1] == 0, iszero[0]+iszero[1]-1<=slackbools[sidx]])
          slackvars = [LpVariable(f"z_{xidx}_{sidx}_{i}", 1, C*N, cat='Integer') for i in range(4)]
          polarity = [LpVariable(f"p_{xidx}_{sidx}_{i}", cat='Binary') for i in range(4)]
          subst = [LpVariable(f"subst_{xidx}_{sidx}_{i}", 0, C*N, cat='Integer') for i in range(4)]
          for i in range(4):
            for z in mccormick_inequalities(subst[i], slackvars[i], polarity[i], C*N): prob += z
          prob += lside - subst[0] + subst[1] == 0
          prob += rside - subst[2] + subst[3] == 0
          prob += polarity[0]+polarity[3]<=1; prob += polarity[1]+polarity[2]<=1
          prob += polarity[0]+polarity[1]<=1; prob += polarity[2]+polarity[3]<=1
          prob += 2*sum(ves)+polarity[0]+polarity[1]+polarity[2]+polarity[3]-1<=(2*len(ves)+2)*slackbools[sidx]
      else:
        if is_square:
          polarity = LpVariable(f"p_{xidx}_{sidx}", cat='Binary')
          prob += lside <= -1+C*N*polarity; prob += lside >= 1 - C*N+C*N*polarity
        else:
          slackvars = [LpVariable(f"z_{xidx}_{sidx}_{i}", 1, C*N, cat='Integer') for i in range(4)]
          polarity = [LpVariable(f"p_{xidx}_{sidx}_{i}", cat='Binary') for i in range(4)]
          subst = [LpVariable(f"subst_{xidx}_{sidx}_{i}", 0, C*N, cat='Integer') for i in range(4)]
          for i in range(4):
            for z in mccormick_inequalities(subst[i], slackvars[i], polarity[i], C*N): prob += z
          prob += lside - subst[0] + subst[1] == 0
          prob += rside - subst[2] + subst[3] == 0
          prob += polarity[0]+polarity[3]<=1; prob += polarity[1]+polarity[2]<=1
          prob += polarity[0]+polarity[1]<=1; prob += polarity[2]+polarity[3]<=1
          prob += 2*sum(ves)+polarity[0]+polarity[1]+polarity[2]+polarity[3]>=2
      #if verify==0: prob += C*C*N*N*slackbools[sidx]>=slackvars[xidx*(1<<nsubs)+sidx]
      #prob += lside*rside - slackvars[xidx*(1<<nsubs)+sidx] == verify
  absvs = [LpVariable(f"absc_{i}", 0, C, cat='Integer') for i in range(2*N)]
  for i in range(2*N):
    for z in abs_inequalities(absvs[i], vs[i]): prob += z
  prob.setObjective(lpSum(absvs))
  solve_pulp_with_gurobi_fallback(prob)
  #import mosek
  #prob.solve(pulp.MOSEK(options={mosek.dparam.optimizer_max_time: 60.0})) #['CPLEX_PY', 'GUROBI', 'MOSEK', 'PULP_CBC_CMD']
  res = [value(v) for v in vs] 
  #if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED: print("Substitution quadratic exclusions:", [ve[i].getAttr(GRB.Attr.X) for i in range(nsubs*(nsubs-1)//2)])
  return res  
  
def iqp_factor_qubo_encoding(f, n, nsubs, is_symmetric=False, is_square=False, lineq=None):
  import itertools
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    env.start()
    with Model(env=env) as m:
      m.setParam(GRB.Param.MIPFocus, 1)
      m.setParam(GRB.Param.IntegralityFocus, 1)
      #m.setParam(GRB.Param.NoRelHeurWork, 10)      
      basenum = nary_func_to_num(f, n)
      popcount = sum(int_to_bits(basenum, 1<<n))
      non_minterm_combs, remove_nminterms = find_quadratic_non_minterms(f, n)
      N = n+nsubs+1
      C = 2*N
      vs = m.addVars(range(2*N), lb=[-C]*2*N, ub=[C]*2*N, vtype=[GRB.INTEGER]*2*N, name=["c_" + str(i) for i in range(2*N)])
      ve = m.addVars(2*2*nsubs*(nsubs-1)//2, lb=0, ub=1, vtype=GRB.BINARY)
      sb = m.addVars(popcount*(1<<nsubs), lb=0, ub=1, vtype=GRB.BINARY, name="sb_")
      #slackvars = m.addVars((1<<n)*(1<<nsubs), lb=0, ub=C*C*N*N, vtype=GRB.INTEGER, name="sv_")
      constrs = []
      if is_symmetric:
        for i in range(1, n): constrs.extend([vs[0] == vs[i], vs[N] == vs[N+i]])
      if is_square: constrs.extend([vs[i] == vs[N+i] for i in range(N)])
      if not lineq is None:
        constrs.extend([vs[0] == vs[i] for i in range(1, len(lineq))])
        constrs.extend([vs[N] == vs[N+i] for i in range(1, len(lineq))])
        #vs = [lineq[i%N]*vs[(i//N)*N] if i < len(lineq) else vs[i] for i in range(2*N)]
        vs = [lineq[i%N]*vs[(i//N)*N] if i % N < len(lineq) else vs[i] for i in range(2*N)]
      for i in range(nsubs-1):
        constrs.append(vs[n+i] <= vs[n+i+1])
        constrs.append(vs[N+n+i] <= vs[N+n+i+1])
      popidx = 0
      for xidx, x in enumerate(itertools.product((0,1), repeat=n)):
        if x in remove_nminterms: continue
        verify = 1 - f(*x)
        if verify == 0:
          slackbools = [sb[popcount*i+popidx] for i in range(1<<nsubs)]
          eq = sum(slackbools) + m.addVar(lb=0, ub=(1<<nsubs)-1, vtype=GRB.INTEGER)
          constrs.append(eq == (1<<nsubs)-1)
          popidx += 1
        for sidx, badsub in enumerate(itertools.product((0,1), repeat=nsubs)): #as+at+s+t+st, a(1-s)+at+(1-s)+t+t-st, as+a(1-t)+s+(1-t)+s-st, a(1-s)+a(1-t)+(1-s)+(1-t)+1+st-s-t -> 2a+2a+2+2+1
          lside, rside = sum([vs[i] for i in range(n) if x[i]] + [vs[n+i] for i in range(nsubs) if badsub[i]] + [vs[N-1]]), sum([vs[N+i] for i in range(n) if x[i]] + [vs[N+n+i] for i in range(nsubs) if badsub[i]] + [vs[2*N-1]])
          ves = [ve[2*2*idx+2*badsub[ij[0]]+badsub[ij[1]]] for idx, ij in enumerate((i, j) for i in range(nsubs) for j in range(i+1, nsubs))]
          if verify==0:            
            if is_square:
              slackvar = m.addVar(lb=-C*N, ub=C*N, vtype=GRB.INTEGER)
              constrs.append(lside - slackbools[sidx]*slackvar == 0) #should likely remove this quadratic to be consistent
            else:
              #slackvars = m.addVars(2, lb=-C*N, ub=C*N, vtype=GRB.INTEGER)
              #iszero = m.addVars(2, lb=0, ub=1, vtype=GRB.BINARY)
              #constrs.extend([lside - iszero[0]*slackvars[0] == 0, rside - iszero[1]*slackvars[1] == 0, iszero[0]+iszero[1]-1<=slackbools[sidx]])
              slackvars = m.addVars(4, lb=1, ub=C*N, vtype=GRB.INTEGER)
              polarity = m.addVars(4, lb=0, ub=1, vtype=GRB.BINARY)
              constrs.extend([lside - polarity[0]*slackvars[0] + polarity[1]*slackvars[1] == 0,
                              rside - polarity[2]*slackvars[2] + polarity[3]*slackvars[3] == 0,
                              polarity[0]+polarity[3]<=1, polarity[1]+polarity[2]<=1,
                              polarity[0]+polarity[1]<=1, polarity[2]+polarity[3]<=1,
                              2*sum(ves)+polarity[0]+polarity[1]+polarity[2]+polarity[3]-1<=(2*len(ves)+2)*slackbools[sidx]
                              ])
          else:
            if is_square:
              polarity = m.addVar(lb=0, ub=1, vtype=GRB.BINARY)
              constrs.extend([lside <= -1+C*N*polarity, lside >= 1 - C*N+C*N*polarity])
            else:
              slackvars = m.addVars(4, lb=1, ub=C*N, vtype=GRB.INTEGER)
              polarity = m.addVars(4, lb=0, ub=1, vtype=GRB.BINARY)
              constrs.extend([lside - polarity[0]*slackvars[0] + polarity[1]*slackvars[1] == 0,
                              rside - polarity[2]*slackvars[2] + polarity[3]*slackvars[3] == 0,
                              polarity[0]+polarity[3]<=1, polarity[1]+polarity[2]<=1,
                              polarity[0]+polarity[1]<=1, polarity[2]+polarity[3]<=1,
                              2*sum(ves)+polarity[0]+polarity[1]+polarity[2]+polarity[3]>=2])
          #if verify==0: constrs.append(C*C*N*N*slackbools[sidx]>=slackvars[xidx*(1<<nsubs)+sidx])
          #constrs.append(lside*rside - slackvars[xidx*(1<<nsubs)+sidx] == verify)
      m.addConstrs((x for x in constrs))
      #m.setObjective(sum(v*v for v in vs), GRB.MINIMIZE)
      m.setObjective(sum(vs[i]*vs[i]+vs[N+i]*vs[N+i] for i in range(N)), GRB.MINIMIZE)
      m.update()
      m.optimize()
      res = [int(round(v.x)) for v in m.getVars()][:2*N] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED: print("Substitution quadratic exclusions:", [ve[i].getAttr(GRB.Attr.X) for i in range(nsubs*(nsubs-1)//2)])
      return res
def find_linear_combination(popset, n, ns):
  import itertools
  for C in itertools.product(range(-4*n, 4*n+1), repeat=ns+1): 
    s = {sum(C[i]*subs[i] for i in range(ns))+C[ns] for subs in itertools.product((0,1), repeat=ns)}
    if all(x < 0 or x > n or x in popset for x in s) and s.issuperset(popset): print("Solution found: ", C, s); break
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    env.start()
    with Model(env=env) as m:
      C = 2*n
      vs = m.addVars(range(ns+1), lb=-C, ub=C, vtype=GRB.INTEGER, name=["c_" + str(i) for i in range(ns+1)])
      constrs = []
      for sidx, badsub in enumerate(itertools.product((0,1), repeat=ns)):
        if sidx < len(popset): constrs.append(sum(badsub[i]*vs[i] for i in range(ns))+vs[ns] == popset[sidx])
        #else: constrs.append(sum(badsub[i]*vs[i] for i in range(ns))+vs[ns] <= -1)
      m.addConstrs((x for x in constrs))
      m.update()
      print(constrs)
      m.optimize()
      res = [int(round(v.x)) for v in m.getVars()] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      return res
def check_encoding(coeffs, f, n, nsubs):
  import itertools
  def checkval(x, s):
    if f(*x): return all(z >= 0 for z in s) and any(z == 0 for z in s)
    elif f(*x) is None: return all(z >= 0 for z in s)
    else: return all(z > 0 for z in s)
  return all((checkval(x, [sum(coeffs[i]*x[i] for i in range(n)) +
    sum(coeffs[n+idx]*x[i]*x[j] for idx, (i, j) in enumerate(((i, j) for i in range(n) for j in range(i+1, n)))) +
    sum(coeffs[n*(n+1)//2+j*n+i]*x[i]*s[j] for i in range(n) for j in range(nsubs)) +
    sum(coeffs[n*(n+1)//2+n*nsubs+i]*s[i] for i in range(nsubs)) +
    sum(coeffs[n*(n+1)//2+nsubs*(n+1)+idx]*s[i]*s[j] for idx, (i, j) in enumerate(((i, j) for i in range(nsubs) for j in range(i+1, nsubs)))) +
    coeffs[(n+nsubs)*(n+nsubs+1)//2]
      for s in itertools.product((0,1), repeat=nsubs)])
        for x in itertools.product((0,1), repeat=n)))
    
def factor_encoding(coeffs, n, nsubs, mplier=1): #search for (x-k)^2 and (x-k)(x-k-1)/2 the two most important squeezed root patterns
  assert check_encoding(coeffs, lambda *args: True, n, nsubs) 
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    #env.setParam("OutputFlag", 0)
    env.start()
    with Model(env=env) as m:
      m.setParam(GRB.Param.MIPFocus, 1)
      m.setParam(GRB.Param.IntegralityFocus, 1)
      N = n+nsubs+1
      C = max(abs(x)*mplier for x in coeffs)*2
      C = C * C
      #coeffs[-1] = m.addVars(1, lb=[-C], ub=[C*C], vtype=[GRB.INTEGER])[0]
      vs = m.addVars(range(2*N), lb=[-C]*2*N, ub=[C]*2*N, vtype=[GRB.INTEGER]*2*N, name=["c_" + str(i) for i in range(2*N)])
      vx = m.addVars(range(2*n+2), lb=-C, ub=C, vtype=GRB.INTEGER)
      vn = m.addVars(range(2*nsubs+2), lb=-C, ub=C, vtype=GRB.INTEGER)
      constrs = []
      for i in range(n):
        constrs.append(vs[i]*vs[N+i]+vs[i]*vs[2*N-1]+vs[N+i]*vs[N-1]+
                       vx[i]*vx[n+1+i]+vx[i]*vx[2*n+1]+vx[n+1+i]*vx[n]==coeffs[i]*mplier)
      idx = n
      for i in range(n):
        for j in range(i+1, n):
          constrs.append(vs[i]*vs[N+j]+vs[j]*vs[N+i]+
                         vx[i]*vx[n+1+j]+vx[j]*vx[n+1+i]==coeffs[idx]*mplier)
          idx += 1
          
      for i in range(nsubs):
        for j in range(n):
          constrs.append(vs[n+i]*vs[N+j]+vs[j]*vs[N+n+i]==coeffs[idx]*mplier)
          idx += 1
          
      for i in range(nsubs):
        constrs.append(vs[n+i]*vs[N+n+i]+vs[n+i]*vs[2*N-1]+vs[N+n+i]*vs[N-1]+
                       vn[i]*vn[nsubs+1+i]+vn[i]*vn[2*nsubs+1]+vn[nsubs+1+i]*vn[nsubs]==coeffs[idx]*mplier)
        idx += 1
      for i in range(nsubs):
        for j in range(i+1, nsubs):
          constrs.append(vs[n+i]*vs[N+n+j]+vs[n+j]*vs[N+n+i]+
                         vn[i]*vn[nsubs+1+j]+vn[j]*vn[nsubs+1+i]==coeffs[idx]*mplier)
          idx += 1
          
      constrs.append(vs[N-1]*vs[2*N-1]+vx[n]*vx[2*n+1]+vn[nsubs]*vn[2*nsubs+1]==coeffs[idx]*mplier)
      
      m.addConstrs((x for x in constrs))
      m.setObjective(sum(vx[i]*vx[i] for i in range(2*n+2)) + sum(vn[i]*vn[i] for i in range(2*nsubs+2)), GRB.MINIMIZE)
      m.update()      
      m.optimize()
      res = [int(round(v.x)) for v in m.getVars()] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      return res
"""
def cnf_linalg_solve(n):
  nsubs = (n-1).bit_length()-1
  b = [-n+1, 1, n*(n-1)//2]
  subvars = [1<<i for i in range(nsubs-1, -1, -1)]
  idx, cumsum = len(subvars)-1, n-1-(1<<nsubs)
  while cumsum != 0:
    if cumsum > subvars[idx]: cumsum -= subvars[idx]; subvars[idx] <<= 1; idx-=1
    else: subvars[idx] += cumsum; cumsum = 0
  submix = [subvars[j]*subvars[k] for j in range(nsubs) for k in range(j+1, nsubs)]
  comb = [n-2]
  for i in range(nsubs-2,-1,-1):
    comb.append(comb[-1] - max(1, subvars[i]-subvars[i+1]))
  comb = list(reversed(comb))
  subisolates = [-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*subvars[j]) for i,j in zip(comb, range(nsubs))]
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subvars[k]*subvars[l] for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  assert all(all(y<0 for y in x) if i==0 else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  #zidxs = [x.index(0) for x in subchecks[1:]]
  zidxs = [min([i for i, z in enumerate(x) if z == 0], key=lambda z: sum(int_to_bits(z, nsubs))) for x in subchecks[1:]]  
  sets = [{i+1 for i, z in enumerate(zidxs) if z&(1<<k)!=0} for k in range(nsubs)]
  #print(sets, b, subvars, subisolates, submix, comb)
  #allzidxs = [[i for i, z in enumerate(x) if z == 0] for x in subchecks[0::1]]
  #print(allzidxs)
  return sets, b, subvars, subisolates, submix
  #from scipy.optimize import linprog
  #import numpy as np
  #for sums in itertools.combinations(all_nary_count_combs(n), nsubs):
    #sums = [{1,2,3,4,5,6}, *sums]
    #if len(functools.reduce(operator.or_, [set(x) for x in sums])) < n-2: continue
    #a = [[i*int(i in sums[j]) for j in range(nsubs)] + [int(i in sums[j]) for j in range(nsubs)] + [int(i in sums[j])*int(i in sums[k]) for j in range(nsubs) for k in range(j+1, nsubs)] for i in range(1,n+1)]
    #b = [-((-n+1)*i+i*(i-1)//2+n*(n-1)//2) for i in range(1,n+1)]
    #res = linprog([1]*len(a[0]), A_ub=None, b_ub=None, A_eq=a, b_eq=b, bounds=(-(1<<n), 1<<n), method="highs", integrality=1)
    #if res.success: print(n, sums)
"""
def truth_table(f, n, subs):
  import itertools
  return [(*x, f(*x), [s(*x) for s in subs]) for x in itertools.product((0,1), repeat=n)]
def sat_qubo_encoding(f, n, nsubs, subs=None):
  import itertools
  minterms = [x for x in itertools.product((0,1), repeat=n) if f(*x)]
  nonminterms = [x for x in itertools.product((0,1), repeat=n) if not f(*x)]
  s = [[make_sym(f's_{i}_{j}') for j in range(len(minterms))] for i in range(nsubs)]
  c0 = [[[make_sym(f'c0_{i}_{j}_{k}') for k in range(j, n+nsubs)] for j in range(n+nsubs)] for i in range(len(nonminterms))]
  c1 = [[[make_sym(f'c1_{i}_{j}_{k}') for k in range(j, n+nsubs)] for j in range(n+nsubs)] for i in range(len(nonminterms))]
  def idx_to_var(v, i, x, bs): return (get_true() if v[i] else get_false()) if i < n else ((get_true() if bs[i-n] else get_false()) if x is None else (not_(s[i-n][x]) if bs[i-n] else s[i-n][x]))
  allconstrs = []
  def bin_sum(tosum):
    while len(tosum) != 1:
      tosum = [addcarry(tosum[i], tosum[i+1]) for i in range(0, len(tosum)-1, 2)] + (tosum[-1:] if len(tosum)&1 else [])
    return tosum
  for i, nm in enumerate(nonminterms):
    for badsub in itertools.product((0,1), repeat=nsubs):
      s0 = bin_sum([[all_([c0[i][j][k-j], idx_to_var(nm, j, None, badsub), idx_to_var(nm, k, None, badsub)])] for j in range(n+nsubs) for k in range(j, n+nsubs)])
      s1 = bin_sum([[all_([c1[i][j][k-j], idx_to_var(nm, j, None, badsub), idx_to_var(nm, k, None, badsub)])] for j in range(n+nsubs) for k in range(j, n+nsubs)])
      #allconstrs.append(lt_cnf(s1[0], s0[0]))
      for z, m in enumerate(minterms):
        s0 = bin_sum([[all_([c0[i][j][k-j], idx_to_var(m, j, z, badsub), idx_to_var(m, k, z, badsub)])] for j in range(n+nsubs) for k in range(j, n+nsubs)])
        s1 = bin_sum([[all_([c1[i][j][k-j], idx_to_var(m, j, z, badsub), idx_to_var(m, k, z, badsub)])] for j in range(n+nsubs) for k in range(j, n+nsubs)])
        if all(x==0 for x in badsub): allconstrs.append(all_(binary_apply(equal_, s0[0], s1[0])))
        else: allconstrs.append(lte_cnf(s1[0], s0[0]))
      #some subset of linear/quadratic in one set verse other sets are zero for minterms, greater than zero for non minterms
  #for z, m in enumerate(minterms):
    #for i in range(nsubs): allconstrs.append(equal_(bool(subs[i](*m)), s[i][z]))
  form = all_(allconstrs) #multi_input_reduce(all_(allconstrs))
  if form in (False, True): return form
  cnf, varmap, submap, formmaps = wff_to_cnf(form)
  #print(varmap)
  print(n, nsubs, len(minterms), len(nonminterms), len(cnf), len(varmap))
  sat, sol = do_pycryptosat(cnf)
  print(sat, sol)
  print([[sol[varmap[s[i][j][0]]] for j in range(len(minterms))] for i in range(nsubs)])
  print(minterms)
  #print([[[sol[varmap[c[i][j][k-j][0]]] for k in range(j, n+nsubs)] for j in range(n+nsubs)] for i in range(len(nonminterms))])
def all_multi_logic_range_proofs():
  for n in range(2, 33): assert all([(x==0) == (0 in [x]) for x in range(n+1)]) #multi-NAND
  for n in range(2, 33): assert all([(x==n) == (0 in [(n*(n-1)-x*(x-1))//2]) for x in range(n+1)]) #multi-AND
  for n in range(2, 33): assert all([(x>0) == (0 in [(n+n%2-x-2*s)*(n+n%2-x-2*s-1)//2 for s in range((n+1)//2)]) for x in range(n+1)]) #multi-OR
  for n in range(2, 33): assert all([(x>0) == (0 in [(n-x-2*s)*(n-x-2*min(s, (n+1)//2-n%2-1)-1)//2 for s in range((n+1)//2)]) for x in range(n+1)]) #multi-OR alternate
  for n in range(2, 33): assert all([(x<n) == (0 in [(n-1-x-2*s)*(n-1-x-2*min(s, (n+1)//2-n%2-1)-1)//2 for s in range((n+1)//2)]) for x in range(n+1)]) #multi-NOR alternate
  for n in range(2, 33): assert(all([(x%2!=0) == (0 in [(n-1+n%2-x-2*s)**2 for s in range((n+1)//2)]) for x in range(n+1)])) #multi-XOR
  for n in range(2, 33): assert all([(z==(x==0)) == (0 in [((n+1+(n+1)%2)*(1-z)-x-2*s)*((n+1+(n+1)%2)*(1-z)-x-2*s-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-NAND
  for n in range(2, 33): assert all([(z==(x==0)) == (0 in [((n+1)*(1-z)-x-2*s)*((n+1)*(1-z)-x-2*min(s, (n+1+1)//2-(n+1)%2-1)-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-NAND alternate
  for n in range(2, 33): assert all([(z==(x==n)) == (0 in [((n+1+(n+1)%2)*(1-z)-(n-x)-2*s)*((n+1+(n+1)%2)*(1-z)-(n-x)-2*s-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-AND
  for n in range(2, 33): assert all([(z==(x==n)) == (0 in [((n+1)*(1-z)-(n-x)-2*s)*((n+1)*(1-z)-(n-x)-2*min(s, (n+1+1)//2-(n+1)%2-1)-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-AND alternate
  for n in range(2, 33): assert all([(z==(x>0)) == (0 in [((n+1+(n+1)%2)*z-x-2*s)*((n+1+(n+1)%2)*z-x-2*s-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-OR
  for n in range(2, 33): assert all([(z==(x<n)) == (0 in [((n+1+(n+1)%2)*z-(n-x)-2*s)*((n+1+(n+1)%2)*z-(n-x)-2*s-1)//2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution multi-NOR
  for n in range(2, 33): assert(all([(z==(x%2!=0)) == (0 in [(n+(n+1)%2-x-1+z-2*s)**2 for s in range((n+1+1)//2)]) for x in range(n+1) for z in range(2)])) #substitution multi-XOR
  for n in range(2, 33):
    for low in range(0, n+1):
      for high in range(low+1, n+1):
        for low2 in range(high+2, n+1):
          for high2 in range(low2+1, n+1):
            l, h, l2, h2 = (low, high, low2, high2) if high-low <= high2-low2 else (low2, high2, low, high)
            adjhighbit = lambda s, r, z, m: sum(x*y for x, y in zip(int_to_bits(s-(m-(1<<max(0, m.bit_length()-1)))+(1<<max(0,m.bit_length()-1))-1 if s >= (1<<max(0,m.bit_length()-1)) else s, m.bit_length())[::-1], [r<<i for i in range(m.bit_length()-1)]+[z-(1<<max(0,m.bit_length()-1))*r]))
            assert all([((low<=x and x<=high) or (low2<=x and x<=high2)) == (0 in [(h-x-2*s-adjhighbit(s2, h-l+1, (h2-l2+1), (h2-l2+1+h-l)//(h-l+1)-1)+(h2-h)*t)*(h-x-2*min(s,(h-l+1+1)//2-(h-l+1)%2-1)-adjhighbit(s2, h-l+1, (h2-l2+1), (h2-l2+1+h-l)//(h-l+1)-1)+(h2-h)*t-1)//2+(1-t)*s2 for s in range((h-l+1+1)//2) for s2 in range((h2-l2+1+h-l)//(h-l+1)) for t in range(2)]) for x in range(n+1)]) #population in dual range
        assert all([(low<=x and x<=high) == (0 in [(high-x-2*s)*(high-x-2*min(s,(high-low+1+1)//2-(high-low+1)%2-1)-1)//2 for s in range((high-low+1+1)//2)]) for x in range(n+1)]) #population in range
        if low == 0: #single range
          assert all([(z==(low<=x and x<=high)) == (x-max(n-high, high-low+1)*(-z) in range(high+1, max(n,2*high-low+1)+1)) for x in range(n+1) for z in range(2)])
        elif high == n: #single range
          assert all([(z==(low<=x and x<=high)) == (x-max(low, high-low+1)*(z-1) in range(low, max(high,2*low-1)+1)) for x in range(n+1) for z in range(2)])
        elif low <= high-low+1 and n-high <= high-low+1: #double range
          assert all([(z==(low<=x and x<=high)) == (x+(high-low+1)*z in set(range(0, low))|set(range(high+1,max(n,2*high-low+1)+1))) for x in range(n+1) for z in range(2)]), (n, low, high, [(z==(low<=x and x<=high)) == (x+(high-low+1)*z in set(range(0, low))|set(range(high+1,n+1))) for x in range(n+1) for z in range(2)])
        else: #triple range
          assert all([(z==(low<=x and x<=high)) == (x+(n+1)*z in set(range(0, low))|set(range(high+1,n+1))|set(range(n+1+low,n+1+high+1))) for x in range(n+1) for z in range(2)])
        #[(z==(low<=x and x<=high)) == (0 in [(high*z-x-2*s)*(high*z-x-2*min(s,(high-low+1+1)//2-(high-low+1)%2-1)-1)//2 for s in range((high-low+1+1)//2)]) for x in range(n+1) for z in range(2)]
        #assert all([(z==(low<=x and x<=high)) == (0 in [(high*z-x-2*s)*(high*z-x-2*min(s,(high-low+1+1)//2-(high-low+1)%2-1)-1)//2 for s in range((high-low+1+1)//2)]) for x in range(n+1) for z in range(2)]) #substitution population in range
def cnf_linalg_solve(n, low=1, high=None):
  if high is None: high = n
  r = high-low+1
  assert r >= 2
  nsubs = (r-1).bit_length()-1
  b = [-high+1, 1, high*(high-1)//2]
  subvars = [2<<i for i in range(nsubs-1)] + ([(r-(1<<nsubs))] if nsubs != 0 else [])
  submix = [subvars[j]*subvars[k] for j in range(nsubs) for k in range(j+1, nsubs)]
  coversets = [{low+z-1 for z in x} for x in get_cover_set(r)] if nsubs != 0 else []
  subisolates = []
  for i in range(nsubs):
    x = max(coversets[i])
    subisolates.append(-(b[0]*x+b[1]*x*(x-1)//2+b[2]+x*sum(subvars[k] for k in range(nsubs) if x in coversets[k])+
                    sum(subisolates[k] for k in range(i) if x in coversets[k])+
                    sum(subvars[k]*subvars[l] for k in range(nsubs) for l in range(k+1, nsubs) if x in coversets[k] and x in coversets[l])))
  #return coversets, b, subvars, subisolates, submix
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subvars[k]*subvars[l] for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  assert all(all(y<0 for y in x) if i<low or i>high else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  return coversets, b, subvars, subisolates, submix
def pop_linalg_solve(n, low=1, high=None, popset=None):
  if not popset is None: low, high = min(popset), max(popset)
  elif high is None: high = n
  r = high-low+1
  assert r >= 2
  nsubs = (r-1).bit_length()-1
  b = [-high+1, 1, high*(high-1)//2] if len(popset)==r else [-2*max(z for z in range(low,high+1) if not z in popset)-1, 2, high*high]
  subvars = [(2*b[1])<<i for i in range(nsubs-1)] + ([r-(1<<nsubs) if len(popset)==r else b[1]*(1+max(z for z in range(low,high+1) if not z in popset)-low)] if nsubs != 0 else [])
  submix = [subvars[j]*subvars[k]//b[1] for j in range(nsubs) for k in range(j+1, nsubs)]
  coversets = [{low+z-1 for z in x if popset is None or low+z-1 in popset} for x in get_cover_set(r)] if nsubs != 0 else []
  subisolates = []
  for i in range(nsubs):
    x = max(coversets[i])
    subisolates.append(-(b[0]*x+b[1]*x*(x-1)//2+b[2]+x*sum(subvars[k] for k in range(nsubs) if x in coversets[k])+
                    sum(subisolates[k] for k in range(i) if x in coversets[k])+
                    sum(subvars[k]*subvars[l]//b[1] for k in range(nsubs) for l in range(k+1, nsubs) if x in coversets[k] and x in coversets[l])))
  #return coversets, b, subvars, subisolates, submix
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subvars[k]*subvars[l]//b[1] for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  print(all(all(y<0 for y in x) if not i in popset else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)), b, subvars, coversets, subchecks)
  #if popset is None: assert all(all(y<0 for y in x) if i<low or i>high else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  #else: assert all(all(y<0 for y in x) if not i in popset else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  return coversets, b, subvars, subisolates, submix
def get_cover_set(n):
  nsubs = (n-1).bit_length()-1
  pairings = (2<<nsubs)-n
  counts = [[i//2] for i in range((n-pairings)//2)]
  counts += [[i//2,(i+pairings)//2] for i in range((n-pairings)//2, (n-pairings)//2+pairings)]
  counts += [[i//2] for i in range((2<<nsubs)-(n-pairings)//2, 2<<nsubs)]
  coversets = [set() for _ in range(nsubs)]
  #print(counts)
  for i, cover in enumerate(reversed(counts)):
    for x in cover[:1]:
      for k in range(nsubs):
        if (1<<k)&x: coversets[k].add(i+1)
  return coversets
#print([get_cover_set(x) for x in range(3, 20)]); assert False
def test_cnf_linalg_solve():
  for i in range(3, 1024+1):
    print(i)
    _, b, subvars, subisolates, submix = cnf_linalg_solve(i)
#test_cnf_linalg_solve(); assert False
def xor_linalg_solve(n):
  assert n >= 1
  nsubs = 0 if n == 1 else (n-1).bit_length()-1
  b = [-4*((n-1)//2)-1, 2, (n-(1-n%2))*(n-(1-n%2))]
  subvars = [4<<i for i in range(nsubs-1)] + ([(n+1-(1<<nsubs))//2*4] if nsubs != 0 else [])
  coversets = [{z for z in cover if z&1} for cover in get_cover_set(n)] if nsubs != 0 else []
  submix = [subvars[j]*subvars[k]//2 for j in range(nsubs) for k in range(j+1, nsubs)]
  subisolates = []
  for i in range(nsubs):
    x = max(coversets[i])
    subisolates.append(-(b[0]*x+b[1]*x*(x-1)//2+b[2]+x*sum(subvars[k] for k in range(nsubs) if x in coversets[k])+
                    sum(subisolates[k] for k in range(i) if x in coversets[k])+
                    sum(subvars[k]*subvars[l]//2 for k in range(nsubs) for l in range(k+1, nsubs) if x in coversets[k] and x in coversets[l])))
  #return coversets, b, subvars, subisolates, submix
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subvars[k]*subvars[l]//2 for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  #print(b, subvars, subisolates, submix, subchecks)
  assert all(all(y<0 for y in x) if i&1==0 else (0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  zidxs = [x.index(0) for x in subchecks[1::2]]
  sets = [{(i<<1)+1 for i, z in enumerate(zidxs) if z&(1<<k)!=0} for k in range(nsubs)]
  #print(sets, b, subvars, subisolates, submix
  return sets, b, subvars, subisolates, submix
def test_xor_linalg_solve():
  for i in range(3, 1024+1):
    print(i)
    _, b, subvars, subisolates, submix = xor_linalg_solve(i)
#test_xor_linalg_solve(); assert False
def or_sub_linalg_solve(n, low=1, high=None):
  if high is None: high = n
  r = high-low+1
  assert r >= 2
  nsubs = (r-1).bit_length()-1
  b = [1, 1, 0, n*(n-1)//2, -n]
  subvars = [1<<i for i in range(nsubs-1, -1, -1)]
  idx, cumsum = len(subvars)-1, n-1-(1<<nsubs)
  while cumsum != 0:
    if cumsum > subvars[idx]: cumsum -= subvars[idx]; subvars[idx] <<= 1; idx-=1
    else: subvars[idx] += cumsum; cumsum = 0
  submix = [subvars[j]*subvars[k] for j in range(nsubs) for k in range(j+1, nsubs)]
  comb = [n-2]
  for i in range(nsubs-2,-1,-1):
    comb.append(comb[-1] - max(1, subvars[i]-subvars[i+1]))
  comb = list(reversed(comb))
  subisolates = [-(b[0]*i+b[1]*i*(i-1)//2+b[2]+b[3]+b[4]*i+i*subvars[j]) for i,j in zip(comb, range(nsubs))]
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+(b[3]+b[4]*i if i>=1 else 0)+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0 and i>=1)+
                  sum(subvars[k]*subvars[l] for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  assert all((0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  return b, subvars, subisolates, submix
def and_sub_linalg_solve(n):
  nsubs = (n-1).bit_length()-1
  b = [-n+2, 1, (n-1)*(n-2)//2, 2*n-1, -2]
  subvars = [1<<i for i in range(nsubs-1, -1, -1)]
  idx, cumsum = len(subvars)-1, n-1-(1<<nsubs)
  while cumsum != 0:
    if cumsum > subvars[idx]: cumsum -= subvars[idx]; subvars[idx] <<= 1; idx-=1
    else: subvars[idx] += cumsum; cumsum = 0
  submix = [subvars[j]*subvars[k] for j in range(nsubs) for k in range(j+1, nsubs)]
  comb = [n-2]
  for i in range(nsubs-2,-1,-1):
    comb.append(comb[-1] - max(1, subvars[i]-subvars[i+1]))
  comb = [x-1 for x in reversed(comb)]
  subisolates = [-(b[0]*i+b[1]*i*(i-1)//2+b[2]+i*subvars[j]) for i,j in zip(comb, range(nsubs))]
  subchecks = [[-(b[0]*i+b[1]*i*(i-1)//2+b[2]+(b[3]+b[4]*i if i==n else 0)+i*sum(subvars[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subisolates[k] for k in range(nsubs) if j&(1<<k)!=0)+
                  sum(subvars[k]*subvars[l] for k in range(nsubs) for l in range(k+1, nsubs) if j&(1<<k)!=0 and j&(1<<l)!=0)
                  ) for j in range(1<<nsubs)] for i in range(n+1)]
  assert all((0 in x and all(y<=0 for y in x)) for i, x in enumerate(subchecks)) #existence/correctness
  return b, subvars, subisolates, submix
def num_func_to_formula(val, n, to_cnf=False, to_anf=False):
  import operator
  if not to_anf:
    from pyeda.inter import espresso_exprs, exprvar #, Not, And, Or, Xor, Xnor, Nand, Nor, Implies
    syms = [exprvar(chr(ord('a')+i)) for i in range(n-1,-1,-1)]
    f = functools.reduce(operator.or_, (functools.reduce(operator.and_, (syms[j] if (i & (1<<j)) != 0 else ~syms[j] for j in range(n))) for i in range(1<<n) if to_cnf ^ ((val & (1<<i)) != 0)))
    return to_cnf ^ espresso_exprs(f.to_dnf())[0]
  else:
    from sympy import Symbol
    from sympy.logic.boolalg import to_cnf, to_anf, And, Or
    syms = [Symbol(chr(ord('a')+i)) for i in range(n-1,-1,-1)]
    f = Or(*(And(*(syms[j] if (i & (1<<j)) != 0 else ~syms[j] for j in range(n))) for i in range(1<<n) if (val & (1<<i)) != 0))
    print(f, to_anf(f))
    return f.simplify()
def test_ilp_square(nbits):
  import itertools
  def square(x): return x * x
  def bits_to_int(x): return sum((1<<i)*x for i,x in enumerate(reversed(x)))
  #ret = iqp_ideal_qubo_encoding_allsubs(lambda *args: square(bits_to_int(args[:nbits]))==bits_to_int(args[nbits:]), 3*nbits, max(0,nbits-3))
  ret = iqp_ideal_qubo_encoding_greedy(lambda *args: square(bits_to_int(args[:nbits]))==bits_to_int(args[nbits:]), 3*nbits)
  print([[(bits_to_int(y[:nbits]), bits_to_int(y[nbits:])) for y in itertools.product((0,1), repeat=3*nbits) if get_nary_func(x, 3*nbits)(*y)] for x in ret[1]])
  print(ret)
def test_ilp_mul(nbits1, nbits2, modn=None, eqval=None):
  import itertools
  def bits_to_int(x): return sum((1<<i)*x for i,x in enumerate(reversed(x)))
  def do_mod_n(x): return x if modn is None else x % modn
  def do_filter_mod_n(x): return True #if modn is None else x < modn
  def do_mul(x, y, z):
    return do_filter_mod_n(x) and do_filter_mod_n(y) and do_mod_n(x*y)==(z if eqval is None else eqval)
  outbits = 0 if not eqval is None else nbits1+nbits2 if modn is None else (modn-1).bit_length()
  #ret = iqp_ideal_qubo_encoding_allsubs(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:])), nbits1+nbits2+outbits, nbits-1)
  ret = iqp_ideal_qubo_encoding_greedy(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:])), nbits1+nbits2+outbits)
  print([[(bits_to_int(y[:nbits1]), bits_to_int(y[nbits1:nbits1+nbits2]), bits_to_int(y[nbits1+nbits2:])) for y in itertools.product((0,1), repeat=nbits1+nbits2+outbits) if get_nary_func(x, nbits1+nbits2+outbits)(*y)] for x in ret[1]])
  print(ret)
def test_subst_linalg_solve():
  for n in range(3, 10+1):
    for low in range(0, n):
      for high in range(low+1, n+1):
        ns = (high-low+1).bit_length()-1; rem = (high-low+1) - (1<<ns)
        sol = [[(high-x-2*s-t*rem)*(high-x-2*s-t*rem-1)//2 for s in range(1 if ns==0 else 1<<(ns-1)) for t in range(2)] for x in range(n+1)]
        assert all(all(y >= 0 for y in x) for x in sol) #correctness of basis        
        assert all((0 in x) == (low <= i and i <= high) for i, x in enumerate(sol)) #existence of minimum
  """
  for n in range(3, 5+1):
    for low in range(0, n):
      for high in range(low+1, n+1):
        #single_range = low == 0 or high == n
        #if low != 0 and high != n: continue
        overlap_low = high==n or (2*low==high+1) #(0 to low-1, low to high, high+1 to n) works always if high==n or low >= high-low+1
        overlap_high = low==0 or (n==2*high-low+1) #(0 to low-1, low to high, high+1 to n) works always if low==0 or n-high >= high-low+1
        offset = -max(low, high-low+1) if overlap_low else (max(n-high, high-low+1) if overlap_high else n+1) 
        #offset = high-low+1 if n-high >= low else -(high-low+1)
        r = abs(offset)
        r1, r2 = [-offset-x if low <= x and x <= high else -x for x in range(n+1)], [-x if low <= x and x <= high else -offset-x for x in range(n+1)]
        print(overlap_low, overlap_high, r, n, low, high, r1, r2)
        assert len(set(r1).intersection(r2)) == 0
        ns = r.bit_length()-1; rem = 0 if ns == 0 else r - (1<<ns)
        sol = [[[((low-1 if overlap_low else high+offset)-offset*subvar-x-2*s-t*rem)*((low-1 if overlap_low else high+offset)-offset*subvar-x-2*s-t*rem-1)//2 for s in range(1 if ns==0 else 1<<(ns-1)) for t in range(2)] for x in range(n+1)] for subvar in range(2)]
        assert all(all(y >= 0 for y in x) for z in sol for x in z) #correctness of basis
        print(n, low, high, ns, rem, sol, all((0 in x) == (j == int(low <= i and i <= high)) for j in range(2) for i, x in enumerate(sol[j])))
        if low == 0 or high == n: assert all((0 in x) == (j == int(low <= i and i <= high)) for j in range(2) for i, x in enumerate(sol[j])) #existence of minimum
        #else: print(iqp_factor_qubo_encoding(lambda *args: args[-1] == int(low <= sum(args[:-1]) and sum(args[:-1]) <= high), n+1, ns, lineq=[-1]*n))
  assert False
  """  
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: (8*a+4*b+2*c+d) % 3 == 2*e+f, 6, [[get_nary_func(1162210248115752993, 6)]]))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: (8*a+4*b+2*c+d) % 3 == 2*e+f, 6, 1))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f,g: (16*a+8*b+4*c+2*d+e) % 3 == 2*f+g, 7, 1)) #[-1, 1, -1, 1, 1, 2, -3, 0] [1, -1, 1, -1, 1, 1, 2, -3, 0]
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h: (32*a+16*b+8*c+4*d+2*e+f) % 3 == 2*g+h, 8, 2))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h,i: (32*a+16*b+8*c+4*d+2*e+f) % 7 == 4*g+2*h+i, 9, 2)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i: (32*a+16*b+8*c+4*d+2*e+f) % 7 == 4*g+2*h+i, 9, 2)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g: (16*a+8*b+4*c+2*d+e) % 3 == 2*f+g, 7, 1, max_non_minterms=False)); assert False #n mod p == m
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h: (32*a+16*b+8*c+4*d+2*e+f) % 3 == 2*g+h, 8, 2, max_non_minterms=False)); assert False #n mod p == m
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h: (16*a+8*b+4*c+2*d+e) % 5 == 4*f+2*g+h, 8, 1, max_non_minterms=False)); assert False #n mod p == m
  #print(find_linear_combination((0,1,2,3,4,5,6,7), 7, 3))
  #print(find_linear_combination((0,3,5,6,7), 7, 3)); assert False
  #x*y-s==0 x*y-s x^2==s (x-sqrt(s))(x+sqrt(s))
  #[(x in {0}|{x for x in range(20,50+1)}|{100}|{x for x in range(150,200+1)}) == (0 in [(x-20*t-s-100*u-150*v-w)**2+(1-t)*s+t*u+u*w+t*w+(1-v)*w for s in range(30+1) for t in range(2) for u in range(2) for v in range(2) for w in range(20+1)]) for x in range(256)] #0,20-50,100,150-200
  #(x-psi*t-s-h0*u-(h0+zeta)*v-w)**2+(1-t)*s+t*u+u*w+t*w+(1-v)*w where t, u, v are binary, s in [0..h0-zeta-psi], w in [0..Uh-(h0+zeta)-(h0-zeta-psi)]
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6)); assert False #[-6, -6, -5, -5, -2, -2]
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6)); assert False #[1,1,3,3,9,9]
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h: a&b^c&d^e&f^g&h, 8)); assert False #[-27, -27, 1, 1, -3, -3, 9, 9]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f: (2*a+b)**2==8*c+4*d+2*e+f, 6, 0, max_non_minterms=True)); assert False #a-c-d
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8)); assert False #[-9, -5, -13, -1, 11, 11, 7, 3] #[-1, -13, -5, -9, 3, 3, 7, 11]
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h,i,j: (4*a+2*b+c)*(2*d+e)==16*f+8*g+4*h+2*i+j, 10)); assert False
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f,g,h,i,j,k,l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12)); assert False
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h,i: (4*a+2*b+c)**2==32*d+16*e+8*f+4*g+2*h+i, 9)); assert False #4a+2b+c-4d-3e-2f-g #[4, 2, 1, -4, -3, -2, -1, 0, 0]
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12)); assert False #[65, 31, 27, 3, -53, -40, -23, -18, -20, -30, 0, 3] [50, 30, 31, 0, -46, -30, -24, -18, -10, -15, 0, 1]
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6)); assert False
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6)); assert False
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f: a|b|c|d|e|f, 6)); assert False
  #print(truth_table(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6, [get_nary_func(x, 6) for x in (36029381143462024, 578721382704646280)]))
  #print(sat_qubo_encoding(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6, 2, [get_nary_func(x, 6) for x in (36029381143462024, 578721382704646280)])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h: a&b|c&d|e&f|g&h, 8, 5)); assert False
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f,g,h,i,j,k: a*b+c*d+e*f+g*h==4*i+2*j+k, 11)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i,j,k: a*b+c*d+e*f+g*h==4*i+2*j+k, 11, 3, knownsubs=[lambda a,b,c,d,e,f,g,h,i,j,k: a&b&(a*b+c*d+e*f+g*h==4*i+2*j+k),lambda a,b,c,d,e,f,g,h,i,j,k: c&d&(a*b+c*d+e*f+g*h==4*i+2*j+k),lambda a,b,c,d,e,f,g,h,i,j,k: e&f&(a*b+c*d+e*f+g*h==4*i+2*j+k)], max_non_minterms=True)); assert False
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6)); assert False
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: (2*a+b)**2==8*c+4*d+2*e+f, 6, [[]])); assert False #[0, 0, 1, 1, 0, 0, -1, -1, 0, 0, 0, 0, 0, 0] #[[1, 1, 3, 1, 1, 1, 0, -2, -2, 0, 0, -2, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0]]
  #1-bit square: [1, 1, 1, 0, -2, 0, 0]  x0**2==2y1+y0 x0+y1+y0-2x0y0
  #2-bit square: [1, 1, 3, 1, 1, 1, 0, -2, -2, 0, 0, -2, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0] (2x1+x0)**2==4x1+4x1x0+x0==8y3+4y2+2y1+y0  x1+x0+3y3+y2+y1+y0-2x1y3-2x1y2-2x0y3+2x0y2-2x0y0  == x1+x0+y3+y2+y1+y0  x1+x0+y3+y2+y1+y0-2x0y0  x1+x0+y3+y2+y1+y0-2x1y2  x1+x0+y3+y2+y1+y0-x1y3-x1y0-x0y3-x0y0   (4x1+4x1x0+x0-8y3-4y2-2y1-y0)**2 == 16x1+32x1x0+x0+64y3+16y2+4y1+y0+64y3y2+32y3y1+16y3y0+16y2y1+8y2y0+4y1y0-64x1y3-32x1y2-8x1y0-64x1x0y3-32x1x0y2-16x1x0y1-8x1x0y0-16x0y3-8x0y2-4x0y1-2x0y0 so x0==y0, y1==0, x1+x1x0==2y3+y2 or x1(1+x0)==2y3+y2  y2==x1(1-x0) or x0+x1+y2-2x1y2+2x0y2 y3==x1x0 or x0+x1+3y3-2x0y3-2x1y3  how is this x1+3y3+y2-2x1y3-x1y2-x0y3+2x0y2   3y3+y2+y1+y0+(1-2y3)(x1+x0)-2y2(x1-x0)-2x0y0
  #3-bit square: [1, 2, 1, 6, 1, 4, 1, 1, 1, 2, 1, -4, -2, -2, 0, 0, 0, 0, -5, 0, -3, -3, 0, 0, -2, 0, -3, 3, 0, -2, 0, 5, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0]  (4x2+2x1+x0)**2==16x2+4x1+x0+16x2x1+8x2x0+4x1x0==32y5+16y4+8y3+4y2+2y1+y0  x2+2x1+x0+6y5+y4+4y3+y2+y1+y0+2x2x1+x2x0-4x2y5-2x2y4-2x2y3-5x1y5-3x1y3-3x1y2-2x0y5-3x0y3+3x0y2-2x0y0+5y5y3+2y4y2  so x0==y0 or x0+y0-2x0y0, y1==0 or y1, 16x2+4x1+16x2x1+8x2x0+4x1x0==32y5+16y4+8y3+4y2  so y2==x1(1-x0) or x0+x1+y2-2x1y2+2x0y2, y3==x2(1-x1)x0|(1-x2)x1x0== , y4==x2(1-x1), y5==x2x1 
  #4-bit square: [17, 3, 5, 1, 31, 9, 21, 4, 11, 8, 1, 1, 0, 16, 0, -26, -26, -16, -3, 0, -7, 0, 2, 0, 0, -24, 18, -12, -7, 10, 0, 0, 4, 0, -14, -8, -12, 5, -10, -13, 0, 0, 0, 0, 0, 0, 0, 0, 0, -2, 0, 14, 5, 0, 11, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0, -8, -4, 0, 0, -3, 0, 0, -6, 0, 13, 0, 0, -17, 17, 0, 0, 0, 0, 9, -21, 0, 0, 0, 17, 0] s0: any of (5, 25), (7, 49), (9, 81), (11, 121) works
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i,j,k,l,m,n,o: (16*a+8*b+4*c+2*d+e)**2==512*f+256*g+128*h+64*i+32*j+16*k+8*l+4*m+2*n+o, 15, 2, knownsubs=[
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l,m,n,o: (16*a+8*b+4*c+2*d+e)**2==512*f+256*g+128*h+64*i+32*j+16*k+8*l+4*m+2*n+o and (16*a+8*b+4*c+2*d+e==5)
  #]))
  #5-bit square: [1, 4, 6, 10, 14, 16, 19, 20, 22, 24, 25, 26, 30, 31], [4, 5, 6, 7, 10, 11, 12, 13, 14, 15, 19, 20, 21, 22, 23, 24, 25, 26, 27]
  #1x1-bit multiply: [ 0,  0,  1,  3,  1,  0, -2,  0, -2,  0,  0]
  #2x2-bit multiply: [-11, -5, 0, 0, 4, 16, 11, 6, 4, 5, 1, 0, -7, -6, 0, 1, 3, 0, -2, -4, -4, 0, -9, -6, -4, 2, 0, 0, -2, -5, 0, 6, -4, 4, 0, 0, 11, 5, 0, 0, 7, -8, -4, 0, -12, 12] s0: [(0, 0, 0), (0, 1, 0), (0, 2, 0), (0, 3, 0), (1, 0, 0), (1, 1, 1), (1, 2, 2), (1, 3, 3), (2, 0, 0), (2, 1, 2), (2, 2, 4), (2, 3, 6), (3, 2, 6)]
  #print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f: a&b&c&(1-d)&(1-e)&f, 6)); assert False #d+e-af-bc+2
  #[[(0,)*i+x+(0,)*(3-i) for i, z in enumerate(x) if x[i]] for x in itertools.product((0,1), repeat=4)]
  #for i in range(5, 6):
  #  test_ilp_square(i)
   #(max (prime-1) * max (prime-1)) mod primes==val: 2 - 1 output, 0 subs, 3 - 2 output, 2 subs, 5 - 3 output, 2 subs
   #(max (prime-1) * max (prime-1)) mod primes==constant: 2 - 0 subs, 3 - 0 subs, 5 - 0 subs, 7 - 1 subs @ 0, 0 subs @ 1, 2, 3, 4, 5, 6, 11 - 
  #x*y%N==k has distribution [2*N-1]+[N-1]*(N-1) so 0 is always going to be the most difficult
  for prime in (31,): #(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31): #all square-free numbers are useful
    for i in range(1, prime):
      test_ilp_mul((prime-1).bit_length(), (prime-1).bit_length(), prime, i); assert False
  for i in range(2, 6): #1xN: no subs, N outputs 2x2 - 1 sub, 4 outputs, 2x3 - 1 sub, 5 outputs
    for j in range(4, 6):
      test_ilp_mul(i, j); assert False
  assert False
  import itertools
  find_ideal_qubo_encoding_allsubs_tree(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12, 1)
  for p in itertools.product((0,1), repeat=16):
      res = ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12, [[lambda a,b,c,d,e,f,g,h,i,j,k,l: ((8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l) and p[8*a+4*b+2*c+d]]], nomin=True)
      if not res[0] is None: print(p, res)
      print(p)
  print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12, [[get_nary_func(x, n) for x in subres]]))
  mulgf2_4 = [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]]
  print(iqp_ideal_qubo_encoding_greedy(lambda a, b, c, d, e, f, g, h, i, j, k, l: mulgf2_4[a+2*b+4*c+8*d][e+2*f+4*g+8*h]==i+2*j+4*k+8*l, 12)); assert False
  
  #a+b+3c+d+e+f-2ac-2ad-2bc+2bd-2bf == e+b+f-2bf+a+d-2ad+2bd+3c-2bc-2bf
  #print(ilp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12, 2)); assert False #[1, 2, 0, 1, -2, 1, 1, 0, 0, 5, -5, -1, 2, 0, -1, -2, 2, 1, 0, -1, 6, -3]  
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i: (4*a+2*b+c)**2==32*d+16*e+8*f+4*g+2*h+i, 9, 0)); assert False #[-2, -1, 0, 2, 1, 1, 2, 0, 1, 0, -1, -2, -2, 0, 0, 2, 2, 0, 0, -1, 0, 0]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i,j,k,l: (8*a+4*b+2*c+d)**2==128*e+64*f+32*g+16*h+8*i+4*j+2*k+l, 12, 1)); assert False
  #([[0, 0, 0, 43, 30, 20, 0, 11, 0, 1, 1, 1, 0, 28, -21, -21, -41, 11, -10, 0, 0, 0, 0, 6, -3, -29, 22, -7, -8, 0, 0, 0, 0, 0, -9, -19, -12, -4, -9, -9, 0, 0, 0, 0, -27, 6, -23, 9, 0, -2, 0, 9, 6, 5, 0, 0, 0, 0, 0, 18, 0, 0, 0, 0, 13, 0, 0, 0, -4, 6, 0, 0, 0, 0, 0, 0, 0, 0, 43, 5, 8, -42, 0, 0, 33, -8, 24, 0, 0, 0, -21, 21]], [9047730553893375675073660098446325580967501815113321680178293290310396158770109885176319281070418130718121430499120206778701455475618770671096944506184280301972865714809442509788118318422470195503295525152935323609316382162996782616572415169608064338049825422164871760647712525680987740709729921688526070446566031367194076891304190164202341094061443406807698500491246233321098481028699431516449633132702949494916755746574054781102876877613741872854052678982477507273798104919469916103499516597403756118781262473037655763979237281218372997838129546548856708087770928842103412815340098056601103291756092749522485615440886764808697167559571525853263617771687241008358956561796029773567800185758775727851790616676817436673]) #0,1,2,3,4,5,7,9 are the square minterms
  #import itertools; n=4; [x for x in itertools.product((0,1),repeat=n+2*n) if sum(z<<i for i, z in enumerate(x[:n]))**2==sum(z<<i for i, z in enumerate(x[n:]))]
  #import sys; sys.set_int_max_str_digits(320000)

  print(iqp_ideal_qubo_encoding_greedy(lambda a,b,c,d,e,f,g,h,i,j,k,l,m,n,o: (16*a+8*b+4*c+2*d+e)**2==512*f+256*g+128*h+64*i+32*j+16*k+8*l+4*m+2*n+o, 15)); assert False #[248, 3, 47, 306, 160, 112, -306, 66, 62, 306, 27, 306, 0, -306, 160, 288, 203, 102, -306, -306, 58, -70, -5, 65, 39, 103, -114, -306, 201, 31, 46, -279, -306, -41, -68, -65, -33, -12, -13, 0, -306, 306, 34, 246, -146, -187, -19, 19, 52, 24, 55, -54, -306, -306, -13, -92, -64, -25, -24, 10, 11, 12, -306, -306, -306, -265, -163, 287, 268, -10, -306, -13, -306, -306, -306, 306, 81, 42, -8, -20, -53, 67, -306, 306, 7, -56, -107, -62, -132, 115, -306, 306, 35, 25, 12, 12, -7, -306, -306, 41, 19, 30, -16, -306, -306, 35, 55, -291, -306, -306, 31, -306, -306, 269, -306, -306, -306, -306, -306, -306, -261, 12, -146, -43, -173, 146, 306, -25, -66, -126, -75, -123, 97, -306, 306, 71, 6, 42, 14, -306, -48, -80, 0, 9, 23, 23, 38, -23, -306, 283, 123, 9, -74, 0] #first subst minterms: 1,4,6,10,14,16,19,20,22,24,25,26,30,31
  #print(ilp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, 2)); assert False
  print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f,g,h,i,j,k,l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, 4)); assert False
  #print(iqp_factor_qubo_encoding(lambda *args: sum(args) in {1,2, 5,6,7}, 8, 2, is_symmetric=True)); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: int(a+b+c+d+e in (2,3,4)) == f, 6, 2))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: int(a+b+c+d+e in (3,4,5)) == f, 6, 2))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e: a+b+c+d+e!=0, 5, 2, is_symmetric=True))
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: a+b+c+d+e+f!=0, 6, 2, is_symmetric=True))
  
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6, 3))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6, [[get_nary_func(36029381143462024, 6), get_nary_func(578721382704646280, 6)]]))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6, [[get_nary_func(537898714853801984, 6), get_nary_func(9256868108847546496, 6), get_nary_func(9682871726379137152, 6)]]))
  #print(factor_encoding([-2, -2, -2, -2,  0,  0,  0,  1,  1,  0,  0,  1,  1,  0,  0,  0,  0,
  #      0,  0,  0,  0,  1,  1,  2,  0, -1, -1,  1,  1,  0,  2, -1, -1,  0,
  #      0,  0,  4], 6, 2)) #(a+b-2)(c+d-2)+s(a+b+2c-e-f)+t(a+b+2d-e-f)
  #print(factor_encoding([  6,   0,   0,   0,  -2,  -6,   1,  -6,   0,   0,   0,  -6,   0,
  #       0,   0,   1,   2,   6,   4,   8,   1, -12,  -2,  12,  12,   4,
  #       8,  -6,  -6,  14, -12,  -2,  -2,   0,   6, -12, -12,  -4,  -8,
  #       0,  12,  16,   0, -10,   0,   7], 6, 3))
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f: a|b|c|d|e|f, 6))
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g: a|b|c|d|e|f==g, 7)); assert False  
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f: a&b|c&d|e&f, 6)); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d: a&b|c&d, 4, 2, lineq=(1,1,-3,-3))); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6, 3, lineq=(1,1,3,3,9,9))); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f: a&b^c&d^e&f, 6, 5, is_square=True, lineq=(1,1,3,3,9,9))); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d: a&b^c&d, 4, 3, is_square=True, lineq=(1,1,3,3))); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d: a&b^c&d, 4, 1)); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d: a&b^c&d, 4, 1, lineq=(1,1,3,3))); assert False
  #print(ilp_linear_eq_encoding(lambda a,b,c,d: a&b^c&d, 4)); assert False
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h: a&b^c&d^e&f^g&h, 8)); assert False
  #print(ilp_linear_eq_encoding(lambda a,b,c,d,e,f,g,h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8)); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, 4)); assert False
  #print(iqp_factor_qubo_encoding(lambda a,b,c,d,e,f,g,h,i,j,k,l: (4*a+2*b+c)*(4*d+2*e+f)==32*l+16*k+8*j+4*i+2*h+g, 12, 6)); assert False
  #print(iqp_factor_qubo_encoding(lambda *args: sum(args) != 0, 4, 1))
  #print(iqp_factor_qubo_encoding(lambda *args: sum(args) != 0, 7, 2))
  #print(iqp_factor_qubo_encoding(lambda *args: sum(args) in (0, 3, 5, 6, 7), 7, 2)); assert False
  #print(iqp_factor_qubo_encoding(lambda *args: sum(args) == 0 or (sum(args) >= 3 and sum(args) <= 10), 10, 3, is_symmetric=True)); assert False
  #import operator, functools, itertools
  #for i in range(3, 10+1):
  #  res = ilp_ideal_qubo_encoding(lambda *args: sum(args) != 0, i, [[get_nary_count_func(x) for x in get_cover_set(i)]], nomin=False)
  #  print(res, [factor_encoding(res[0], i, (i-1).bit_length()-1, mplier=m) for m in range(1,13)])
  for i in range(3, 1024+1):
    #cnf_linalg_solve(0, 1) #AtMostOne
    #cnf_linalg_solve(i, (i+1)//2) #majority
    #cnf_linalg_solve(i, 0, (i+1)//2-1) #minority
    and_sub_linalg_solve(i)
    or_sub_linalg_solve(i)
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d: d==int(a+b+c>=1 and a+b+c<=2), 4, 1))
    #print(num_func_to_formula(10921, 4))
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e: e==int(a+b+c+d>=1 and a+b+c+d<=2), 5, 1))
    #print(ilp_ideal_qubo_encoding(lambda a,b,c,d: d==int(a+b+c>=1 and a+b+c<=2), 4, [[lambda *args, x=x: get_nary_count_func(x)(*args[:-1]) for x in ({0,1,2},)]]))
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c: (a+b+c==0)|(a+b+c==2), 3, 1))
    for j in range(2,i):
      break
      for population in itertools.combinations(range(i+1), j):
        if population == (0, i): continue
        #s = [{z-(1 if 0 in population else 0) for z in x} for x in get_cover_set(i)]
        #s = [{min(population)+z-1 for z in x} for x in get_cover_set(max(population)-min(population)+1)] if j >= 2 else []
        """
        poppairs, x, popmap, y = [], 0, {}, 0
        while x <= max(population):
          if x in population:
            haspair = x+1 in population and (x != 0 or (min(z for z in range(i+1) if not z in population)&1) == 0)
            popmap[y], popmap[y+1], y = x, x+1 if haspair else None, y+2
            if haspair: poppairs.append([x, x+1]); x += 1
            else: poppairs.append([x])
          x += 1
        if poppairs in ([[0], [3], [5, 6], [7]],):
          z = get_cover_set(len(poppairs)*2)
          print(z)
          s = [{popmap[z-1] for z in x if not popmap[z-1] is None} for x in [{q+2 for q in z[0]}, z[1]]]
        else: s = [{popmap[z-1] for z in x if not popmap[z-1] is None} for x in get_cover_set(len(poppairs)*2)]
        #s = [{popmap[len(popmap)-z] for z in x if not popmap[len(popmap)-z] is None} for x in get_cover_set(len(poppairs)*2)]
        """
        poppairs, x, popmap, y = [], max(population), {}, 0
        while x >= 0:
          if x in population:
            popmap[y], popmap[y+1], y = x, x-1 if x-1 in population else None, y+2
            if x-1 in population: poppairs.append([x-1, x]); x -= 1
            else: poppairs.append([x])
          x -= 1
        s = [{popmap[len(popmap)-z] for z in x if not popmap[len(popmap)-z] is None} for x in get_cover_set(len(poppairs)*2)]
        #s = [{popmap[z-1] for z in x if not popmap[z-1] is None} for x in get_cover_set(len(poppairs)*2)]
        res = ilp_ideal_qubo_encoding(lambda *args: sum(args) in population, i, [[get_nary_count_func(x) for x in s]], nomin=True)
        #n(n+1)/2-(n-k)(n-k+1)/2 or k(2n+1-k)/2
        if res[0] is None:
          print(i, j, population, s, poppairs, popmap, cnf_linalg_solve(i))
          #print(ilp_ideal_qubo_encoding(lambda *args: sum(args) !=0, i, [[get_nary_count_func(x) for x in s]], nomin=True))
          for comb1 in (x for z in range(1, i+1) for x in itertools.combinations(population, z)):
            for comb2 in (x for z in range(1, i+1) for x in itertools.combinations(population, z)):
              res = ilp_ideal_qubo_encoding(lambda *args: sum(args) in population, i, [[get_nary_count_func(x) for x in (comb1, comb2)]], nomin=True)
              if not res[0] is None: print(comb1, comb2, res, [factor_encoding(res[0], i, len(s), mplier=m) for m in range(2, 2+1)])
        #print(res); assert not res[0] is None
        #pop_linalg_solve(i, popset=population)
    for k in range(0, i):
      for l in range(k+1, i+1):
        print(i, k, l)
        or_sub_linalg_solve(i)#, k, l)
        #z == (k <= sum(X) <= l)
        s = [{k+z-1 for z in x} for x in get_cover_set(l-k+1)]
        #if i-l+k >= 2: s += [{z+l if z >= k else z for z in x} for x in get_cover_set(i-l+k)]
        #s = get_cover_set(i)
        print(s)
        #print(ilp_ideal_qubo_encoding(lambda *args: sum(args) >= k and sum(args) <= l, i, [[get_nary_count_func(x) for x in s]], nomin=True))
        #print(ilp_ideal_qubo_encoding(lambda *args: sum(args) == 0 or (sum(args) >= k and sum(args) <= l), i, [[get_nary_count_func(x) for x in s]], nomin=True))
        #if k>=2: print(iqp_factor_qubo_encoding(lambda *args: sum(args) == 0 or (sum(args) >= k and sum(args) <= l), i, len(s)+1, is_symmetric=True))
        #print(ilp_ideal_qubo_encoding(lambda *args: args[-1] == int(sum(args[:-1]) >= k and sum(args[:-1]) <= l), i+1, [[lambda *args, x=x: get_nary_count_func(x)(*args[:-1]) for x in s]])) 
        #print(ilp_ideal_qubo_encoding(lambda *args: (1-args[-1]) | int(sum(args[:-1]) >= k and sum(args[:-1]) <= l), i+1, [[lambda *args, x=x: get_nary_count_func(x)(*args[:-1]) for x in s]]))
        #print(ilp_ideal_qubo_encoding(lambda *args: args[-1] | (1-int(sum(args[:-1]) >= k and sum(args[:-1]) <= l)), i+1, [[lambda *args, x=x: get_nary_count_func(x)(*args[:-1]) for x in s]]))
#test_subst_linalg_solve(); assert False
def all_nary_count_partitions(n, nsubs):
  import itertools
  #naive way
  #for combs in itertools.combinations([comb for i in range(1, n+1) for comb in itertools.combinations(range(n+1), i)], nsubs):
  #  combs = [set(comb) for comb in combs]
  #  if not valid_nary_combs(n, combs): continue
  #  yield [get_nary_count_func(comb) for comb in combs]    
  submixing = [1] + [nsubs] + [i*(i-1)//2 for i in range(2, nsubs+1)] #permutation groups
  totalpartitions = sum(submixing)
  for totalparts in (totalpartitions,): #range((n+1)//2, totalpartitions+1): #for non-all-overlapping
    for partition in subsets_k(list(range(1, n+1)), totalparts):
      partition = partition + [[]]*(totalpartitions-totalparts)
      for group in partition_groups(partition, submixing):
        subpartitions = [[] for _ in range(nsubs)]
        groupitem = iter(group)
        curgroup = next(groupitem)
        for i in range(1<<nsubs):
          for j in range(nsubs):
            if (i & (1<<j)) != 0:
              subpartitions[j].extend(curgroup[0])
          curgroup.pop(0)
          if len(curgroup) == 0 and i != (1<<nsubs)-1: curgroup = next(groupitem)
        #yield [get_nary_count_func(set(p)) for p in subpartitions]
        yield subpartitions
#print(len(list(all_nary_count_partitions(4, 1))))
#print([len(list(all_nary_count_partitions(i, 2))) for i in range(5, 8+1)])
#print(len(list(all_nary_count_partitions(9, 3))))
def all_nary_count_distributions(n, nsubs):
  import itertools, functools
  ndistros = (1<<nsubs)-1
  def sortfunc(a, b):
    l = min(len(a), len(b))
    al, bl = a[:l], b[:l]
    if al == bl: return 0 if len(a) == len(b) else (-1 if len(a) > len(b) else 1)
    return -1 if al < bl else 1
  order = list(sorted((x for i in range(1, nsubs+1) for x in itertools.combinations(range(nsubs), i)), key=functools.cmp_to_key(sortfunc)))
  for comb in itertools.combinations(range(ndistros), n-2-ndistros):
    counts = [2 if i in comb else 1 for i in range(ndistros)]
    print(counts)
    distros = [set() for _ in range(nsubs)]
    x = 1
    for idx, count in enumerate(counts):
      xset = {x} if count==1 else {x,x+1}; x+=count
      for group in order[idx]:
        distros[group] |= xset
    yield distros
#print(len(list(all_nary_count_partitions(13, 3))))
#print([nary_func_to_num(f, 5) for f in all_nary_count_funcs(5)])
def num_func_to_text(val, lbls, to_cnf=False, to_latex=False):
  import operator
  n = len(lbls)
  from pyeda.inter import espresso_exprs, exprvar #, Not, And, Or, Xor, Xnor, Nand, Nor, Implies
  syms = [exprvar(chr(ord('a')+i)) for i in range(n-1,-1,-1)]
  f = functools.reduce(operator.or_, (functools.reduce(operator.and_, (syms[j] if (i & (1<<j)) != 0 else ~syms[j] for j in range(n))) for i in range(1<<n) if to_cnf ^ ((val & (1<<i)) != 0)))
  res = espresso_exprs(f.to_dnf())[0]
  if to_latex: neg, inner, outer = '\\neg ', '\\wedge ', '\\vee '
  else: neg, inner, outer = '~', '&', '|'
  if to_cnf: inner, outer = outer, inner
  symmap = {x.uniqid: i for i, x in enumerate(syms)}
  return outer.join(('(' if to_cnf and len(clause)>1 else '') + inner.join(neg + lbls[symmap[abs(z)]] if (z < 0) ^ to_cnf else lbls[symmap[abs(z)]] for z in clause) + (')' if to_cnf and len(clause)>1 else '') for clause in pyeda_two_level_to_dnf(res))
#print(list(num_func_to_formula(i, 2) for i in range(1, 16)))
def get_all_ternary_qubo_encoding():
  import numpy as np
  allbinarysubs2 = [lambda a,b,c: x(b, c, a) for x in allbinarysubs]
  allbinarysubs3 = [lambda a,b,c: x(a, c, b) for x in allbinarysubs]
  nosubencodings = [ilp_ideal_qubo_encoding(get_ternary_func(i), 3, [[]], None) for i in range(1<<8)]
  #print(sum(1 for x in nosubencodings if not x[0] is None))
  encodings = [nosubencodings[i] + ([None]*10*3 if not nosubencodings[i][0] is None else ilp_ideal_qubo_encoding(get_ternary_func(i), 3, [[x] for x in allbinarysubs+allbinarysubs2+allbinarysubs3], None)) for i in range(256)]
  best = [max((i for i in range(len(allbinarysubs)*3+1) if not z[i] is None), key=lambda x: np.count_nonzero(z[x][:-1] == 0), default=0) for z in encodings]
  return encodings, best
def ilp_ideal_qubo_encoding_allsubs_eff(f, n, nsubs):
  res = ilp_ideal_qubo_encoding_allsubs(f, n, nsubs)
  if res is None: return res
  opt = ilp_ideal_qubo_encoding(f, n, [[get_nary_func(i, n) for i in res[1]]])
  print(opt, res[0], res[1])#, [num_func_to_formula(i, n) for i in res[1]])
  return opt, res[1]
def max_coeff_ilp_qubo_encoding(n):
  import numpy as np
  maxsubs = (n-1).bit_length()-1
  mincoeffs, maxcoeffs = [None]*(maxsubs+1), [None]*(maxsubs+1)
  totals = {x: 0 for x in range(maxsubs+1)}
  for i in range(1<<(1<<n)):
    for nsubs in range(maxsubs+1):
      if nsubs == 0: res = ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], None, True)[0]
      else: res = ilp_ideal_qubo_encoding_allsubs(get_nary_func(i, n), n, nsubs)
      if not res is None:
        totals[nsubs] += 1
        res = ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[get_nary_func(res[1][sub], n) for sub in range(nsubs)]], None)[0]
        assert not res is None, (i, totals, mincoeffs, maxcoeffs)
        if mincoeffs[nsubs] is None: mincoeffs[nsubs] = res
        else: mincoeffs[nsubs] = np.minimum(mincoeffs[nsubs], res)
        if maxcoeffs[nsubs] is None: maxcoeffs[nsubs] = res
        else: maxcoeffs[nsubs] = np.maximum(maxcoeffs[nsubs], res)
        break
      assert nsubs != maxsubs or not res is None
  print(totals, mincoeffs, maxcoeffs)
def lut2(a, b, c, d, e, f):
  return (1-a)&(1-b)&c | (1-a)&b&d | a&(1-b)&e | a&b&f
def lut2_layer():
  values = [1, 0, 1, 1, 0, 1]
  num_luts = 6
  addrmaps = [[0,1,2,3,4,5], [1,3,5,0,2,4], [2,5,0,3,1,4], [3,0,4,2,1,5], [4,3,2,1,0,5], [5,0,1,2,3,4]]
  for _ in range(16):
    next_values = [lut2(*(1-values[x] if i < 2 else values[x] for i,x in enumerate(addr))) for addr in addrmaps]
    print(next_values)
    if next_values == values: break
    values = next_values
#lut2_layer(); assert False

def flatten_xor(f, d=None):
  if d is None: d = set()
  if f is False: pass
  elif f is True:
    if True in d: d.remove(True)
    else: d.add(True)
  elif len(f) == 1:
    if f[0] in d: d.remove(f[0])
    else: d.add(f[0])
  elif len(f) == 3 and f[1] == XOR:
    flatten_xor(f[0], d)
    flatten_xor(f[2], d)
  elif len(f) == 3 and f[1] == XNOR:
    flatten_xor(True, d)
    flatten_xor(f[0], d)
    flatten_xor(f[2], d)
  else: assert False, f
  return d
def rebuild_xor(f):
  return functools.reduce(xor, [x if x is True else [x] for x in flatten_xor(f)])
def add_to_submap(x, submap, subidx):
  z = frozenset(flatten_xor(x))
  if len(z) <= 1: return x, subidx
  if z in submap: return submap[z], subidx
  for k in submap:
    if not isinstance(k, tuple) and k.issubset(z):
      z = frozenset((z - k) | {submap[k][0]})
      if z in submap: return submap[z], subidx
    elif not isinstance(k, tuple) and k.issubset(z | {True}):
      z = frozenset((z - k) | {True, submap[k][0]})
      if z in submap: return submap[z], subidx
  submap[z] = make_sym('s' + str(subidx)); subidx += 1
  return submap[z], subidx
 
def nf_to_bqm(bqm, const, submap, subidx, C, is_anf=False):
  covsets, b, subvars, subisolates, submix = xor_linalg_solve(len(C)) if is_anf else cnf_linalg_solve(len(C))
  subs = ['a' + str(subidx+b) for b in range(len(subisolates))]
  for i in range(len(subisolates)):
    #varmap[subidx + i] = subs[i]
    #submap[subs[i]] = ([x[1] for x in C], nary_func_to_num(lambda *args: get_nary_count_func(covsets[i])(*(y if not x[0] else 1-y for x, y in zip(C, args))), len(C)))
    submap[subs[i]] = (C, NARYCOUNTFUNC, covsets[i])
  subidx += len(subisolates)
  const += b[2]
  for i, x in enumerate(C):
    add_bqm(bqm, (x[1], x[1]), b[0])
    for j, y in enumerate(C):
      if i >= j: continue
      add_bqm(bqm, (x[1], y[1]), b[1])
    for j in range(len(subisolates)):
      add_bqm(bqm, (x[1], subs[j]), subvars[j])
  mixidx = 0
  for i in range(len(subisolates)):
    add_bqm(bqm, (subs[i], subs[i]), subisolates[i])
    for j in range(i+1, len(subisolates)):
      add_bqm(bqm, (subs[i], subs[j]), submix[mixidx])
      mixidx += 1
  for i, x in enumerate(C): #correct negative literals
    if not x[0]: continue
    add_bqm(bqm, (x[1], x[1]), -2*b[0]) #c(1-x) - cx = c-2cx
    const += b[0]
    for j, y in enumerate(C):
      if i == j: continue
      if y[0]: #c(1-v)(1-x)-cvx = c - cx - cv
        if i > j: continue
        add_bqm(bqm, (x[1], x[1]), -b[1])
        add_bqm(bqm, (y[1], y[1]), -b[1])
        const += b[1]
      else:
        add_bqm(bqm, (x[1], y[1]), -2*b[1]) #cv(1-x) - cvx = cv - 2cvx
        add_bqm(bqm, (y[1], y[1]), b[1])
    for j in range(len(subisolates)):
      add_bqm(bqm, (x[1], subs[j]), -2*subvars[j]) #cs(1-x) - csx = cs - 2csx
      add_bqm(bqm, (subs[j], subs[j]), subvars[j])
  return bqm, const, submap, subidx
def ilp_to_bqm(bqm, const, submap, subidx, vs, coeffs, subfuncs, subs=None):
  n, nsubs = len(vs), len(subfuncs)
  const += coeffs[-1]
  mixidx = n
  for i in range(n):
    add_bqm(bqm, (vs[i], vs[i]), coeffs[i])
    for j in range(i+1, n):
      add_bqm(bqm, (vs[i], vs[j]), coeffs[mixidx])
      mixidx += 1
  if subs is None:
    subs = ['a' + str(subidx+b) for b in range(nsubs)]
    for i in range(len(subfuncs)):
      #varmap[subidx + i] = subs[i]
      submap[subs[i]] = (vs, NARYFUNC, subfuncs[i])
    subidx += nsubs  
  startidx = n * (n+1) // 2
  for s in subs:
    for i in range(n):
      add_bqm(bqm, (vs[i], s), coeffs[startidx])
      startidx += 1
  mixidx = startidx + nsubs
  for i in range(nsubs):
    add_bqm(bqm, (subs[i], subs[i]), coeffs[startidx+i])
    for j in range(i+1, nsubs):
      add_bqm(bqm, (subs[i], subs[j]), coeffs[mixidx])
      mixidx += 1
  return bqm, const, submap, subidx
def anf_to_formula(bits, n):
  return '⊕'.join(('1' if i==0 else ''.join('x'+str(j) for j in range(n) if i&(1<<j))) for i in range(len(bits)) if bits[i])
def s_box_to_anf(s_box, n):
  return [gen_anf(sum((1 if x&(1<<i) else 0)<<j for j, x in enumerate(s_box)), n) for i in range(n)]
def gen_anf(num, n):
  M1, M2 = [1], [[1,1], [0,1]] #Moebius transformation matrix
  Mn = M1 if n == 0 else M2
  for k in range(1, n): 
    Mn = [x+x for i, x in enumerate(Mn)] + [[0]*len(x)+x for i, x in enumerate(Mn)]
  return [sum([y&(1 if num&(1<<i) else 0) for i, y in enumerate(reversed(x))])&1 for x in reversed(Mn)]
def xor_set_to_gurobi(target_numbers, numbers):
  from gurobipy import Env, Model, GRB, read
  with Env(empty=True) as env:
    env.start()
    with Model(env=env) as m:
      m.setParam(GRB.Param.Presolve, 2)
      m.setParam(GRB.Param.PreDual, 2)
      m.setParam(GRB.Param.MIPFocus, 1)
      m.setParam(GRB.Param.IntegralityFocus, 1)
      m.setParam(GRB.Param.DegenMoves, 0)
      #m.setParam(GRB.Param.MinRelNodes, 0)
      m.setParam(GRB.Param.Heuristics, 1.0) #maximum feasibility heuristics
      m.setParam(GRB.Param.NoRelHeurWork, 60) #float('inf'))
      m.setParam(GRB.Param.NonConvex, 2)
      m.setParam(GRB.Param.Threads, 120)
      #m.setParam(GRB.Param.ImproveStartNodes, 0)
      m.setParam(GRB.Param.ImproveStartTime, 0)
      m.setParam(GRB.Param.ImproveStartGap, float('inf'))
      m.setParam(GRB.Param.ZeroObjNodes, 50000) #2000000000)
      m.setParam(GRB.Param.PumpPasses, 50000) #2000000000)
      m.setParam(GRB.Param.Cuts, 3) #very aggressive
      m.setParam(GRB.Param.RINS, 1)
      N = len(numbers) * (1 + len(target_numbers))
      covers = m.addVars(range(N), lb=[0]*N, ub=[1]*N, vtype=[GRB.BINARY]*N, name=["c_" + str(i) for i in range(N)])
      for i, x in enumerate(target_numbers):
        for k in range(16):
          subcovers = []
          for j, number in enumerate(numbers):
            if number & (1<<k):
              subcovers.append(covers[(1+i)*len(numbers)+j])
          parityhelper = m.addVar(lb=0, ub=len(numbers)//2, vtype=GRB.INTEGER, name="p_" + str(x) + "_" + str(k))
          m.addConstr(sum(subcovers)==2*parityhelper+(1 if x & (1<<k) else 0))
      for i in range(len(numbers)):
        m.addGenConstrOr(covers[i], [covers[len(numbers)*(1+j)+i] for j in range(len(target_numbers))])        
      total = sum(16-sum(int_to_bits(numbers[i], 16)) for i in range(len(numbers)))
      #m.setObjective(sum((total*(1 if sum(int_to_bits(numbers[i], 16)) == 1 else 2)+16-sum(int_to_bits(numbers[i], 16)))*covers[i] for i in range(len(numbers))), GRB.MINIMIZE)
      m.setObjective(sum(covers[i] for i in range(len(numbers))), GRB.MINIMIZE)
      m.update()
      m.optimize()      
      res = [[numbers[i%len(numbers)] for i, v in enumerate(m.getVars()) if j==i//len(numbers) and int(round(v.x))] for j in range(1+len(target_numbers))] if m.Status == GRB.OPTIMAL or m.Status == GRB.INTERRUPTED else None
      for i in range(m.SolCount):
        m.setParam(GRB.Param.SolutionNumber, i)
        print([[hex(numbers[i%len(numbers)]) for i, v in enumerate(m.getVars()) if j==i//len(numbers) and int(round(v.Xn))] for j in range(1+len(target_numbers))])
  return res
def qubo_encoding_formula_labels(lbls, sublbls):
    n, nsubs = len(lbls), len(sublbls)
    labels = []
    for i in range(n): labels.append(lbls[i])
    for i in range(n):
        for j in range(i+1, n):
            labels.append(lbls[i]+lbls[j])
    for i in range(nsubs):
        for j in range(n):
            s = labels.append(sublbls[i]+lbls[j])
    for i in range(nsubs): labels.append(sublbls[i])
    for i in range(nsubs):
        for j in range(i+1, nsubs):
            labels.append(sublbls[i]+sublbls[j])
    labels.append("")
    return labels
def qubo_encoding_formula_to_text(coeff, lbls, sublbls):
    s = ""
    for c, lbl in zip(coeff, qubo_encoding_formula_labels(lbls, sublbls)):
        if c == 0: continue
        s += ('+' if s != "" and c > 0 else '') + str(c) + lbl
    return s
def all_ternary_qubo_encoding():
  import itertools
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f, g: get_nary_count_func({2,3})(a&b,c&d,e&f)==g, 7), 7, to_cnf=True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({2,3})(a&b,c&d,e&f), 6, [[lambda a, b, c, d, e, f: get_nary_count_func({0})(a&b,c&d,e&f)]])); assert False
  #def custsum(a,b,c,d,e,f): return 4*a*b+2*c*d+e*f
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({2,3})(a&b,c&d,e&f), 6, [[]]))
  #print(num_func_to_formula(140739635871744,6)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 3, knownsubs=[lambda a, b, c, d, e, f: get_nary_count_func({1})(a&b,c&d,e&f)], subparts={x: custsum(*int_to_bits(x,6)) for x in range(1<<6)})); assert False
  #def custsum(a,b,c,d,e,f,g,h): return 8*a*b+4*c*d+2*e*f+g*h
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 4, knownsubs=[lambda a, b, c, d, e, f, g, h: get_nary_count_func({1})(a&b,c&d,e&f,g&h)], subparts={x: custsum(*int_to_bits(x,8)) for x in range(1<<8)})); assert False
  def custsum(a,b,c,d,e,f,g,h,i,j): return 16*a*b+8*c*d+4*e*f+2*g*h+i*j
  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j: get_nary_count_func({1,3,5})(a&b,c&d,e&f,g&h,i&j), 10, 5, knownsubs=[lambda a, b, c, d, e, f, g, h, i, j: get_nary_count_func({1})(a&b,c&d,e&f,g&h,i&j), lambda a, b, c, d, e, f, g, h, i, j: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h,i&j)], subparts={x: custsum(*int_to_bits(x,10)) for x in range(1<<10)})); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 5, knownsubs=[lambda a, b, c, d, e, f, g, h: get_nary_count_func({4})(a&b,c&d,e&f,g&h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({2,3})(a&b,c&d,e&f,g&h)], subparts={x: custsum(*int_to_bits(x,8)) for x in range(1<<8)})); assert False
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: a*b+c*d==2*f+e, 6, 1)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a*b+c*d==2*f+e, 6, 1, subparts={x: sum(int_to_bits(x,6)[:4]) for x in range(1<<6)})); assert False
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, 2))
  #def custsum(a,b,c,d,e,f,g,h): return 4*a*b+2*c*d+e*f
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, 2, subparts={x: custsum(*int_to_bits(x,8)) for x in range(1<<8)})); assert False
  #def custsum(a,b,c,d,e,f,g,h,i,j,k): return 8*a*b+4*c*d+2*e*f+g*h
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i, 11, 3, subparts={x: custsum(*int_to_bits(x,11)) for x in range(1<<11)})); assert False
  def custsum(a,b,c,d,e,f,g,h,i,j,k,l,m): return 16*a*b+8*c*d+4*e*f+2*g*h+i*j
  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f+g*h+i*j==4*m+2*l+k, 13, 3, subparts={x: custsum(*int_to_bits(x,13)) for x in range(1<<13)})); assert False

  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 3, knownsubs=[lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,2})(a&b,c&d,e&f,g&h)])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d: get_nary_count_func({1,3})(a&b,c&d), 4, 1)); assert False
  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2)); assert False
  #print(num_func_to_formula(307371847111999761, 6, to_cnf=True))
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6), 6, to_cnf=True)); assert False
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f: a*b+c*d==2*f+e, 6), 6, to_cnf=True)); assert False
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8), 8, to_cnf=True)); assert False
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8), 8, to_cnf=True)); assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a*b+c*d==2*f+e, 6, [[lambda a, b, c, d, e, f: a*b+(1-(1-c)*(1-d))==2*f+e]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a*b+c*d==2*f+e, 6, [[get_nary_func(307371847111999761, 6)]]))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 2))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i, 11, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f+g*h+i*j==4*m+2*l+k, 13, 3))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, [[lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h, lambda a, b, c, d, e, f, g, h: a*b==2*h+g]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i, 11, [[lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f==4*k+2*j+i, lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+g*h==4*k+2*j+i, lambda a, b, c, d, e, f, g, h, i, j, k: a*b+e*f+g*h==4*k+2*j+i]])); assert False
  #fx = lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g; bitlocs = {0:0,1:0, 2:1,3:1, 4:2,5:2}
  #fx = lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i
  #bitlocs = {0:0,1:0, 2:1,3:1, 4:2,5:2, 6:3,7:3}
  fx = lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f+g*h+i*j==4*m+2*l+k
  bitlocs = {0:0,1:0, 2:1,3:1, 4:2,5:2, 6:3,7:3, 8:4,9:4}
  subs = [lambda *args,comb=comb: fx(*args) & all((args[i] if i in bitlocs and bitlocs[i] in comb else True for i, x in enumerate(args))) for l in range(1, len(bitlocs)+1) for comb in itertools.combinations(range(len(bitlocs)), l)]
  #subs = [lambda *args,comb=comb,z=z: fx(*args) & all((((z>>bitlocs[i])&1)==args[i] if i in bitlocs and bitlocs[i] in comb else True for i, x in enumerate(args))) for l in range(1, len(bitlocs)+1) for comb in itertools.combinations(range(len(bitlocs)), l) for z in range(1<<l)]
  print(len(subs))
  print(ilp_ideal_qubo_encoding(fx, 13, [scomb for scomb in itertools.combinations(subs, 3)]))
  assert False    
  
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f+g*h+i*j==4*m+2*l+k, 13, [[lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b==4*m+2*l+k, lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f==4*m+2*l+k, lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+g*h+i*j==4*m+2*l+k]])); assert False

  print(num_func_to_formula(3533801970988966927837046605164620266886877449193248316469398952212496385, 8, to_cnf=True), num_func_to_formula(58276612511329944217119552390862046993310966198430839517233425, 8, to_cnf=True))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, [[get_nary_func(3533801970988966927837046605164620266886877449193248316469398952212496385, 8), get_nary_func(58276612511329944217119552390862046993310966198430839517233425, 8)]])); assert False

  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i, 11, 2)); assert False
  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, 2)); assert False
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: ((((a+b+c+d+e+f)&4)!=0)==i) & ((((a+b+c+d+e+f)&2)!=0)==h) & ((((a+b+c+d+e+f)&1)!=0)==g), 9, [[]])); assert False
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: ((((a+b+c-d-e-f)&4)!=0)==i) & ((((a+b+c-d-e-f)&2)!=0)==h) & ((((a+b+c-d-e-f)&1)!=0)==g), 9, [[]])); assert False
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j: ((((a+b+c-d-e-f)&8)!=0)==j) & ((((a+b+c-d-e-f)&4)!=0)==i) & ((((a+b+c-d-e-f)&2)!=0)==h) & ((((a+b+c-d-e-f)&1)!=0)==g), 10, [[]])); assert False
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j: (a+b+2*c+2*d+4*e+4*f)==(8*j+4*i+2*h+g), 10, [[]])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j: (2*a+b+2*c+d+2*e+f)==(8*g+4*h+2*i+j), 10, 0)); assert False
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: (8*a+4*b+2*c+d+8*e+4*f+2*g+h)==(16*i+8*j+4*k+2*l+m), 13, [[]])); assert False
  print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 3)); assert False
  print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2)); assert False
  import itertools, functools, operator
  #print(ilp_ideal_qubo_encoding(lambda a, b: (1-a) & (1-b), 2, [[]], coeff=1))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c: (1-a) & (1-b) & (1-c), 3, [[]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g: (1-a) & (1-b) & (1-c) & (1-d) & (1-e) & (1-f) & (1-g), 7, [[]])); assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c: a == b & c, 3, [[]]))
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d: a == b & c & d, 4), 4))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d: a == b & c & d, 4, 1))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a == b & c & d, 4, [[lambda a, b, c, d: get_nary_count_func({1,2})(a, b) | get_nary_count_func({1,2})(a, c) | get_nary_count_func({1,2})(a, d) | get_nary_count_func({1,2})(1-a, 1-b, 1-c, 1-d)]]))
  print(hex(nary_func_to_num(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a & b, c & d, e & f), 6)), num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a & b, c & d, e & f), 6), 6, True))
  #print(hex(nary_func_to_num(lambda a, b, c, d, e, f: get_nary_count_func({1,2,3,4})(*(functools.reduce(operator.and_, x) for x in (
  #    (1-b, c, d, 1-f), (a, b, 1-d, 1-f), (1-a, c, d, 1-e), (1-a, 1-c, e, f), (1-b, c, d, 1-e), (1-b, 1-c, e, f), (a, b, 1-c, 1-f),
  #    (a, b, 1-c, 1-e), (a, b, c, d, e, f), (1-a, 1-d, e, f), (a, b, 1-d, 1-e), (1-b, 1-d, e, f), (1-a, c, d, 1-f)))),
  #  6)))
  #()
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: a & b ^ c & d ^ e & f ^ g & h, 8, 1, knownsubs=[
    lambda a, b, c, d, e, f, g, h: ((1-a)|(1-b)) & ((1-c)|(1-d)) & e & f & ((1-g)|(1-h)),
    lambda a, b, c, d, e, f, g, h: ((1-a)|(1-b)) & ((1-c)|(1-d)) & ((1-e)|(1-f)) & g & h,
    #lambda a, b, c, d, e, f, g, h: a&b&c&d&e&f,
    #lambda a, b, c, d, e, f: a & b & ((1-c)|(1-d)) & ((1-e)|(1-f)),
    #lambda a, b, c, d, e, f: ((1-a)|(1-b)) & c & d & ((1-e)|(1-f))
    #lambda a, b, c, d, e, f: ((1-a)|(1-b)) & ((1-c)|(1-d)) & e & f,
    ]))
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, 1, knownsubs=[
    lambda a, b, c, d, e, f: a&b&c&d&e&f,
    #lambda a, b, c, d, e, f: a & b & ((1-c)|(1-d)) & ((1-e)|(1-f)),
    lambda a, b, c, d, e, f: ((1-a)|(1-b)) & ((1-c)|(1-d)) & e & f,
    #lambda a, b, c, d, e, f: ((1-a)|(1-b)) & c & d & ((1-e)|(1-f))
    ]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a == b & c & d, 4, [[lambda a, b, c, d: get_nary_count_func({0})(b,c,d)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a == b & c & d & e, 5, [[lambda a, b, c, d, e: get_nary_count_func({0,1})(b,c,d,e)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a == b & c & d & e & f, 6, [[lambda a, b, c, d, e, f: get_nary_count_func({0,1})(b,c,d,e,f), lambda a, b, c, d, e, f: get_nary_count_func({2})(b,c,d,e,f)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g: a == b & c & d & e & f & g, 7, [[lambda a, b, c, d, e, f, g: get_nary_count_func({0,1})(b,c,d,e,f,g), lambda a, b, c, d, e, f, g: get_nary_count_func({2,3})(b,c,d,e,f,g)]]))  
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a == b & c & d & e & f & g & h, 8, [[lambda a, b, c, d, e, f, g, h: get_nary_count_func({0,1,2})(b,c,d,e,f,g,h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({0,1,3,4})(b,c,d,e,f,g,h)]]))  
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: a == b & c & d & e & f & g & h & i, 9, [[lambda a, b, c, d, e, f, g, h, i: get_nary_count_func({0,1,2,3})(b,c,d,e,f,g,h,i), lambda a, b, c, d, e, f, g, h, i: get_nary_count_func({0,1,4,5})(b,c,d,e,f,g,h,i)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: a == b & c & d & e & f & g & h & i, 9, [[lambda a, b, c, d, e, f, g, h, i: get_nary_count_func({0,1,2,3})(b,c,d,e,f,g,h,i), lambda a, b, c, d, e, f, g, h, i: get_nary_count_func({0,1,4,5})(b,c,d,e,f,g,h,i)]]))
  #for i in range(1<<8):
  #  s1 = {x for x in range(8) if (1<<x)&i!=0}
  #  for j in range(i+1,1<<8):
  #    s2 = {x for x in range(8) if (1<<x)&j!=0}
  #    res = ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a == b & c & d & e & f & g & h, 8, [[lambda a, b, c, d, e, f, g, h: get_nary_count_func(s1)(b,c,d,e,f,g,h), lambda a, b, c, d, e, f, g, h: get_nary_count_func(s2)(b,c,d,e,f,g,h)]])
  #    if not res[0] is None: print(s1,s2,res)
  #  print(i,s1)
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: a == b & c & d & e & f & g & h, 8, 1, knownsubs=[get_nary_count_func({2,3,6})]))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d: a == b & c & d, 4, 1)) #[32888]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: a == b & c & d & e, 5, 1)) #[32488] [279]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a == b & c & d & e & f, 6, 2)) #[18290558, 1]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g: a == b & c & d & e & f & g, 7, 2)) #[4295033111, 170141183460469231731765861064713862889]
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j: a | b | c | d | e | f | g | h | i | j, 10, [[get_nary_count_func({1,2,3,4,5}), get_nary_count_func({1,2,3,6,7}), get_nary_count_func({1,2,4,6,8})]], None)) #2,1,1,1,1,1,1
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a | b | c | d | e | f | g | h | i | j | k | l | m, 13, [[get_nary_count_func(x) for x in comb] for comb in all_nary_count_distributions(13, 3)], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k: a | b | c | d | e | f | g | h | i | j | k, 11, [[get_nary_count_func({1,2,3,4,5}), get_nary_count_func({1,2,3,6,7,8}), get_nary_count_func({1,2,4,6,9})]], None, True)) #2,1,1,1,1,2,1
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k: a | b | c | d | e | f | g | h | i | j | k, 11, [[get_nary_count_func({1,2,3,4,5}), get_nary_count_func({1,2,3,6,7,8}), get_nary_count_func({1,2,4,6,7,9})]], None, True)) #2,1,1,1,2,1,1
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l: a | b | c | d | e | f | g | h | i | j | k | l, 12, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,7,8,9}), get_nary_count_func({1,2,4,5,7,8,10})]], None, True)) #2,1,2,1,2,1,1
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l: a | b | c | d | e | f | g | h | i | j | k | l, 12, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,7,8,9}), get_nary_count_func({1,2,4,7,10})]], None, True)) #2,1,1,2,1,2,1
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a | b | c | d | e | f | g | h | i | j | k | l | m, 13, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8,9}), get_nary_count_func({1,2,5,6,7,10,11})]], None, True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a | b | c | d | e | f | g | h | i | j | k | l | m, 13, [[get_nary_count_func({1,2,3,4,5,6,7}), get_nary_count_func({1,2,3,4,8,9}), get_nary_count_func({1,2,5,8,10,11})]], None, True)) #2,2,1,2,1,1,2
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n: a | b | c | d | e | f | g | h | i | j | k | l | m | n, 14, [[get_nary_count_func({1,2,3,4,5,6,7}), get_nary_count_func({1,2,3,4,8,9,10}), get_nary_count_func({1,2,5,6,8,11,12})]], None, True)) #2,2,2,1,1,2,2
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n, o: a | b | c | d | e | f | g | h | i | j | k | l | m | n | o, 15, [[get_nary_count_func({1,2,3,4,5,6,7,8}), get_nary_count_func({1,2,3,4,9,10,11}), get_nary_count_func({1,2,5,6,9,12,13})]], None, True)) #2,2,2,2,1,2,2
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n, o: a | b | c | d | e | f | g | h | i | j | k | l | m | n | o, 15, [[get_nary_count_func({1,2,3,4,5,6,7}), get_nary_count_func({1,2,3,4,8,9,10,11}), get_nary_count_func({1,2,5,6,8,9,12,13})]], None, True)) #2,2,2,1,2,2,2
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p: a | b | c | d | e | f | g | h | i | j | k | l | m | n | o | p, 16, [[get_nary_count_func({1,2,3,4,5,6,7,8}), get_nary_count_func({1,2,3,4,9,10,11,12}), get_nary_count_func({1,2,5,6,9,10,13,14})]], None, True)) #2,2,2,2,2,2,2
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a | b | c | d | e | f | g | h | i | j | k | l | m, 13, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2} | set(comb1)), get_nary_count_func({1,2} | set(comb2))] for comb1 in itertools.combinations(range(3, 11+1), 4) for comb2 in itertools.combinations(range(3, 11+1), 5)], None, True))))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: a | b | c | d | e | f | g | h | i, 9, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,7,8,9,10}), get_nary_count_func({1,3,5,7,9,11,12,13})]], None))
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d: a | b | c | d, 4, [[get_nary_count_func(x)] for x in all_nary_count_combs(4)], None, True))))
  
  #find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d: a|b|c|d, 4, 1); assert False
  #ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, 2, knownsubs=[lambda a, b, c, d, e, f: ((1-a)|(1-b))&c&d&e&f]); assert False
  #find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: a|b|c|d|e|f, 6, 2); assert False
  #find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: (a & b ^ c & d ^ e & f), 6, 2, knownsubs=[get_nary_count_func({2,3})]); assert False
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6, 2)); assert False
  #ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h), 8, 3, knownsubs=[lambda a, b, c, d, e, f, g, h: get_nary_count_func({2,3})(a&b,c&d,e&f,g&h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({4})(a&b,c&d,e&f,g&h)]); assert False
  #find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: a & b ^ c & d ^ e & f ^ g & h, 8, 1, knownsubs=[get_nary_count_func({2,3}), get_nary_count_func({4})]); assert False
  #print(ilp_ideal_qubo_encoding_allsubs_eff(lambda a, b, c, d: a ^ b ^ c ^ d, 4, 1))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: a ^ b ^ c ^ d ^ e, 5, 2)); assert False
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: a & b ^ c & d ^ e, 5, 2, knownsubs=[lambda a, b, c, d, e: get_nary_count_func({2,3})(a&b,c&d,e)]))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: (a & b) ^ (c & d) ^ e, 5, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d: a|b|c|d, 4, 1))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: (a & b) ^ (c & d) ^ e, 5, 2))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: (a & b) | (c & d) | (e & f), 6, 2))
  #print(nary_func_to_num(lambda a, b, c, d, e: get_nary_count_func({1})(a&b,c&d,e), 5))
  #print(nary_func_to_num(lambda a,b,c,d,e,f: a & b ^ c & d ^ e & f, 6)); assert False
  #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f), 6), 6, True))
  #print(num_func_to_formula(nary_func_to_num(lambda a,b,c,d,e,f: a & b ^ c & d ^ e & f, 6), 6))
  #print(nary_func_to_num(lambda a, b, c, d: a == (b ^ c ^ d), 4))  
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: (a == get_nary_count_func({2})(c,d)) & (b == get_nary_count_func({1})(c,d)), 4, [[]])) #half adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: (a == get_nary_count_func({2,3})(c,d,e)) & (b == get_nary_count_func({1,3})(c,d,e)), 5, [[]])) #full adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g: (a == get_nary_count_func({4})(d,e,f,g)) & (b == get_nary_count_func({2,3})(d,e,f,g)) & (c == get_nary_count_func({1,3})(d,e,f,g)), 7, [[]])) #4-adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: (a == get_nary_count_func({4,5})(d,e,f,g,h)) & (b == get_nary_count_func({2,3})(d,e,f,g,h)) & (c == get_nary_count_func({1,3,5})(d,e,f,g,h)), 8, [[]])) #5-adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i: (a == get_nary_count_func({4,5,6})(d,e,f,g,h,i)) & (b == get_nary_count_func({2,3,6})(d,e,f,g,h,i)) & (c == get_nary_count_func({1,3,5})(d,e,f,g,h,i)), 9, [[]])) #6-adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h, i, j: (a == get_nary_count_func({4,5,6,7})(d,e,f,g,h,i,j)) & (b == get_nary_count_func({2,3,6,7})(d,e,f,g,h,i,j)) & (c == get_nary_count_func({1,3,5,7})(d,e,f,g,h,i,j)), 10, [[]])) #7-adder
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: (a == get_nary_count_func({2})(b&c,d&e)) & get_nary_count_func({1})(b&c,d&e), 5, [[]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: (a == get_nary_count_func({2})(b&c,d&e)) & (1-get_nary_count_func({1})(b&c,d&e)), 5, [[]]))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: (a == get_nary_count_func({2})(c&d,e&f)) & (b == get_nary_count_func({1})(c&d,e&f)), 6, 1))
  print(num_func_to_formula(0x8880000, 6, True)); print(num_func_to_formula(0x70000000, 6, True))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g: (a == get_nary_count_func({2,3})(b&c,d&e,f&g)) & get_nary_count_func({1,3})(b&c,d&e,f&g), 7, 1))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g: (a == get_nary_count_func({2,3})(b&c,d&e,f&g)) & (1-get_nary_count_func({1,3})(b&c,d&e,f&g)), 7, 1))
  print(num_func_to_formula(0x100000000000000001111000100010000000011101110111, 8, True))
  print(num_func_to_formula(0x800000000000000078880000000000000777, 8, True))
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: (a == get_nary_count_func({2,3})(c&d,e&f,g&h)) & (b == get_nary_count_func({1,3})(c&d,e&f,g&h)), 8, 1))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: (a == get_nary_count_func({2,3})(c&d,e&f,g&h)) & (b == get_nary_count_func({1,3})(c&d,e&f,g&h)), 8, 2))
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h, i, j, k: (a == get_nary_count_func({4})(d&e,f&g,h&i,j&k)) & (b == get_nary_count_func({2,3})(d&e,f&g,h&i,j&k)) & (c == get_nary_count_func({1,3})(d&e,f&g,h&i,j&k)), 11, 1)); assert False
  assert False
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: (a == (c & d & e & f)) & (b == (c & d ^ e & f)), 6, 1)); assert False
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, c, d, e, f, g, h: (a == get_nary_count_func({2,3})(c&d,e&f,g&h)) & get_nary_count_func({1,3})(c&d,e&f,g&h), 7, 1)); assert False
  print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: (a == get_nary_count_func({4})(d&e,f&g,h&i,j&k)) & (b == get_nary_count_func({2,3})(d&e,f&g,h&i,j&k)) & (c == get_nary_count_func({1,3})(d&e,f&g,h&i,j&k)), 11, 2, knownsubs=[get_nary_func(0x00000000000000000000000000000000000000000000000000000000000000001000000000000000000000000000000000000000000000000000000000000000011110001000100010000000000000001000000000000000100000000000000000000111011101110111100010001000011110001000100001111000100010000000000000000000000001110111011100000111011101110000011101110111, 11)])); assert False
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: (a == get_nary_count_func({2,3})(c&d,e&f,g&h)) & (b == get_nary_count_func({1,3})(c&d,e&f,g&h)), 8, 1, knownsubs=[get_nary_func(0x100000000000000001111000100010000000011101110111, 8)])); assert False #0x100000000000000001111000100010000000011101110111 0x800000000000000078880000000000000777
  print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e: (a == (b & c | c & d | b & d)) & (e == (b & c | c & d | b & d)), 5, 1))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({3})(a&b,c&d,e&f), 6, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({2})(a&b,c&d,e&f), 6, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({0})(a&b,c&d,e&f), 6, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g: get_nary_count_func({2,3})(a&b,c&d,e&f)==g, 7, [[lambda a, b, c, d, e, f, g: get_nary_count_func({1})(a&b,c&d,e&f)]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: get_nary_count_func({4})(a&b,c&d,e&f,g&h), 8, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: get_nary_count_func({3})(a&b,c&d,e&f,g&h), 8, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: get_nary_count_func({0})(a&b,c&d,e&f,g&h), 8, [[]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: get_nary_count_func({2,3,4})(a&b,c&d,e&f,g&h), 8, [[lambda a, b, c, d, e, f, g, h: get_nary_count_func({0,1})(a&b,c&d,e&f,g&h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({4})(a&b,c&d,e&f,g&h)]]))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: get_nary_count_func({1})(a&b,c&d,e&f), 6, 1))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,2})(a&b,c&d,e&f,g&h), 8, 1))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: get_nary_count_func({1})(a&b,c&d,e&f,g&h), 8, 1))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: get_nary_count_func({2})(a&b,c&d,e&f,g&h), 8, 1))
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: get_nary_count_func({2,3})(a&b,c&d,e&f), 6, 1))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a | b | c | d | e | f, 6, 2))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, 2, knownsubs=[lambda a,b,c,d,e,f: (a & b ^ c & d) & ~(e & f)]))
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a & b ^ c & d ^ e & f & g & h, 8, 3, knownsubs=[get_nary_count_func({2,3}), get_nary_count_func({4})]))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, 2)); assert False #8685332621019877448, 8685614095996583936
  #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: a & b ^ c & d == e, 5, 2))
  #a&b^c&d==a&b&(~c|~d)|(~a|~b)&c&d
  #a&b&(~c|~d)&e&f|(~a|~b)&c&d&e&f|a&b|(~c|~d)&(~a|~b)|c&d&(~e|~f)
  #ab+cd+ef-s-3t+4
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, [[lambda a, b, c, d, e, f: get_nary_count_func({1})(a&b,c&d,e&f), lambda a, b, c, d, e, f: get_nary_count_func({3})(a&b,c&d,e&f)]]))
  print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a & b ^ c & d ^ e & f ^ g & h, 8, [[lambda a, b, c, d, e, f, g, h: a & b & (~c|~d) & (~e|~f) & (~g|~h), lambda a, b, c, d, e, f, g, h: (~a|~b) & c&d & (~e|~f) & (~g|~h), lambda a, b, c, d, e, f, g, h: (~a|~b) & (~c|~d) & e&f & (~g|~h)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, [[get_nary_func(8685332621019877448, 6), lambda a, b, c, d, e, f: get_nary_func(8685614095996583936,6)(a,b, c,d, e,f)]]))  
  for i in range(1<<8):
    for j in range(1<<8): #range(i+1,1<<8):
      if ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, [[lambda a, b, c, d, e, f: get_nary_func(i, 3)(a, c, e), lambda a, b, c, d, e, f: get_nary_func(j, 3)(b, d, f)]]) != [None]:
        print(i,j)
    print(i, "complete")
  #for i in range(1<<8):
  #  print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, 2, knownsubs=[lambda a, b, c, d, e, f: get_nary_func(i, 3)(a&b,c&d,e&f)]))  
  #max_coeff_ilp_qubo_encoding(3) #{0: 226, 1: 30} [array([-3, -3, -3, -2, -2, -2,  0]), array([-3, -3, -3, -2, -2, -2, -4, -4, -4, -4,  0])] [array([3, 3, 3, 2, 2, 2, 4]), array([3, 3, 3, 2, 2, 2, 4, 3, 4, 4, 5])]
  #max_coeff_ilp_qubo_encoding(4) #partial {0: 14832, 1: 24330}, [array([-8, -8, -8, -8, -4, -4, -4, -4, -4, -4,  0]), array([-16, -15, -12, -13,  -8,  -8,  -7,  -9,  -8, -11, -11, -12, -12, -12, -18,   0])], [array([8, 8, 8, 8, 4, 4, 4, 4, 4, 4, 9]), array([13, 13, 12, 13, 10, 10, 10, 12,  9, 10, 10, 10, 10,  9, 17, 22])])
  #nosubencodings4 = [ilp_ideal_qubo_encoding(get_quaternary_func(i), 4, [[]], None) for i in range(1<<16)]
  #print(sum(1 for x in nosubencodings4 if not x[0] is None)) #20298
  #for i in range(1<<16):
  #  if nosubencodings4[i][0] is None:
  #    nosubencodings4[i][0] = ilp_ideal_qubo_encoding_allsubs(get_quaternary_func(i), 4, 1)
  #  assert not nosubencodings4[i][0] is None
  #encodings4 = [ilp_ideal_qubo_encoding(get_quaternary_func(i), 4, [[lambda a, b, c, d: a or b]], None) for i in range(1<<16)]
  #print(sum(1 for x in encodings4 if not x[0] is None)) #38338  
  #print(ilp_ideal_qubo_encoding(lambda a, b, c: a ^ b ^ c, 3, [[get_nary_count_func({2,3})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a ^ b ^ c ^ d, 4, [[get_nary_count_func({2,3}), get_nary_count_func({4})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a ^ b ^ c ^ d ^ e, 5, [[get_nary_count_func({2,3}), get_nary_count_func({4,5})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a ^ b ^ c ^ d ^ e ^ f, 6, [[get_nary_count_func({2,3,6}), get_nary_count_func({4,5,6})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g: a ^ b ^ c ^ d ^ e ^ f ^ g, 7, [[get_nary_count_func({2,3,6,7}), get_nary_count_func({4,5,6,7})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a ^ b ^ c ^ d ^ e ^ f ^ g ^ h, 8, [[get_nary_count_func({2,3,6,7}), get_nary_count_func({4,5,6,7}), get_nary_count_func({8})]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a & b ^ c & d, 4, [[]], None)) #sum of half adder of quadratic terms
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a & b & c & d, 4, [[]], None)) #carry of half adder of quadratic terms #-ac-bd+2
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a & b ^ c & d ^ e, 5, [[lambda a, b, c, d, e: get_nary_count_func({2,3})(a&b,c&d,e), lambda a, b, c, d, e: a & b & (~c | ~d) & ~e]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a & b ^ c & d ^ e & f, 6, [[lambda a, b, c, d, e, f: get_nary_count_func({2,3})(a&b,c&d,e&f), lambda a, b, c, d, e, f: get_nary_count_func({1,3})(a&b,c&d,e&f)]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a & b ^ c & d ^ e & f ^ g & h, 8, [[lambda a, b, c, d, e, f, g, h: get_nary_count_func({4})(a&b,c&d,e&f,g&h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({2,3})(a&b,c&d,e&f,g&h), lambda a, b, c, d, e, f, g, h: get_nary_count_func({1,3})(a&b,c&d,e&f,g&h)]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a & b & c & d | (e & f & (a & b ^ c & d)), 6, [[]], None)) #carry of full adder does not require substitution
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: get_nary_count_func({2,3})(a&b, c&d, e&f), 6, [[]], None))
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d: a & b ^ c & d, 4, [[get_quaternary_func(i)] for i in range(1<<16)], None, True))))
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d, e: (a & b) ^ (c & d) ^ e, 5, [[lambda a, b, c, d, e: get_quaternary_func(i)(a,b,c,d)] for i in range(1<<16)], None, True))))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: (a & b) ^ (c & d), 4, [[]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: (a & b) & (c & d), 4, [[]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: (a & b) ^ (c & d) ^ (e & f) ^ (g & h), 8, [[lambda a, b, c, d, e, f, g, h: (a | b) ^ (c | d), lambda a, b, c, d, e, f, g, h: (e | f) ^ (g | h)]])); assert False
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d: a | b | c | d, 4, [[lambda a, b, c, d: get_quaternary_func(i)(a,b,c,d)] for i in range(1<<16)], None, True))))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: (1-a) or (1-b) or (1-c) or (1-d), 4, [[lambda a, b, c, d: get_ternary_func(i)(a,b,c)] for i in range(256)], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a or b or c or d, 4,
  #                              [[lambda a, b, c, d: a ^ b ^ c ^ d, lambda a, b, c, d: a&b&c&d, lambda a, b, c, d: (a & (b | c | d) | b & (c | d) | c & d) & (1-(a&b&c&d))]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: a or b or c or d, 4,
  #                              [[lambda a, b, c, d: a or b, lambda a, b, c, d: c or d]], None))
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a or b or c or d or e, 5,
  #                              [[lambda a, b, c, d, e: get_ternary_func(i)(a,b,c), lambda a, b, c, d, e: get_quaternary_func(j)(b, c, d, e)] for i in range(1, 256) for j in range(1<<16)], None, True))))
  #print(list(filter(lambda x: not x is None, ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a or b or c or d or e, 5,
  #                              [[lambda a, b, c, d, e: a & b & c & d & e, lambda a, b, c, d, e: get_quinary_func(i)(a, b, c, d, e)] for i in range(1<<32)], None, True))))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a or b or c or d or e, 5,
  #                              [[lambda a, b, c, d, e: a ^ b ^ c ^ d ^ e, lambda a, b, c, d, e: a&b&c&(d|e)|b&c&d&e, lambda a, b, c, d, e: (a & (b | c | d | e) | b & (c | d | e) | c & (d | e) | d & e) & (1-(a&b&c&(d|e)|b&c&d&e))]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: a or b or c or d or e, 5,
  #                              [[lambda a, b, c, d, e: a or b, lambda a, b, c, d, e: c or d, lambda a, b, c, d, e: a or b or e]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a or b or c or d or e or f, 6,
  #                              [[lambda a, b, c, d, e, f: a or b, lambda a, b, c, d, e, f: c or d, lambda a, b, c, d, e, f: a or b or c or d, lambda a, b, c, d, e, f: e or f]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a or b or c or d or e or f or g or h, 8,
  #                              [[lambda a, b, c, d, e, f, g, h: a or b, lambda a, b, c, d, e, f, g, h: c or d, lambda a, b, c, d, e, f, g, h: e or f, lambda a, b, c, d, e, f, g, h: g or h,
  #                              lambda a, b, c, d, e, f, g, h: a or b or c or d, lambda a, b, c, d, e, f, g, h: e or f or g or h]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a or b or c or d or e or f or g or h, 8,
  #                              [[lambda a, b, c, d, e, f, g, h: a or b, lambda a, b, c, d, e, f, g, h: c or d, lambda a, b, c, d, e, f, g, h: e or f, lambda a, b, c, d, e, f, g, h: g or h,
  #                              lambda a, b, c, d, e, f, g, h: a or b or c or d, lambda a, b, c, d, e, f, g, h: e or f or g or h]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: (1-a) or (1-b) or (1-c) or (1-d), 4, [[lambda a, b, c, d: a and b, lambda a, b, c, d: c and d]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: int(a == (b ^ c ^ d)), 4, [[lambda a, b, c, d: a & b, lambda a, b, c, d: c & d]], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d: int(a == (b ^ c ^ d)), 4, [[lambda a, b, c, d: get_ternary_func(i)(b,c,d)] for i in range(256)], None))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: int(((a & b) ^ (c & d) ^ (e & f)) == 0), 6, [[lambda a, b, c, d, e, f: get_ternary_func(i)(a,c,e)] for i in range(256)], None))
  import numpy as np
  encodings, best = all_ternary_qubo
  print(best)
  print([sum(1 for z in encodings if not z[i] is None) for i in range(len(allbinarysubs)*3+1)])
  #badidxs = [i for i, x in enumerate(encodings) if x[1] is None]
  syms = all_ternary_funcs()
  symnames, subnames = ("a", "b", "c", "d", "e", "f", "g", "h"), ("s", "t", "u")
  binopnames = ("∧", "⊼", "∨", "⊽", "⊕ ", "↔", "⇏ ", "→", "⇍ ", "←")
  negsymltx = "\\neg "
  binopnamesltx = ("\\wedge ", "\\barwedge ", "\\vee ", "\\barvee ", "\\oplus ", "\\leftrightarrow ", "\\nrightarrow ", "\\implies ", "\\nleftarrow ", "\\leftarrow ")
  binopnames, negsym = binopnamesltx, negsymltx
  def get_ltx_sub(enc, i):
    return "" if (enc[i][6:10] == 0).all() else ("$" + symnames[0] + binopnames[i-1] + symnames[1] + "$")
  def get_symnames(n, nsubs):
    return [symnames[i] for i in range(n)] + [symnames[i]+symnames[j] for i in range(n) for j in range(i+1, n)] + [symnames[j]+subnames[i] for i in range(nsubs) for j in range(n)] + [subnames[i] for i in range(nsubs)] + [subnames[i]+subnames[j] for i in range(nsubs) for j in range(i+1, nsubs)] + ['']
  def get_ltx_form(c, labels):
    return "$" + ''.join(('{0:+}'.format(i)[0:1 if abs(i)==1 and lbl!='' else None] + lbl) if i!=0 else "" for i, lbl in zip(c, labels)) + "$"
  for i in range(256):
    if best[i] != 0:
      print("$" + str(i) + "$", "&", "$" + syms[i] + "$", "&", get_ltx_sub(encodings[i], best[i]), "&",
            get_ltx_form(encodings[i][best[i]], get_symnames(3, 0 if best[i] == 0 else 1)), "\\\\")

  import functools, operator
  for negationcount in range(4+1):
    print(
      "$" + binopnames[2].join([(negsymltx if 4-1-i<negationcount else "") + symnames[i] for i in range(4)]) + "$", "&",
      "$\\text{count}(" + ",".join([(negsymltx if 4-1-i<negationcount else "") + symnames[i] for i in range(4)]) + ")$",
      "&", get_ltx_form(ilp_ideal_qubo_encoding(lambda *args: functools.reduce(operator.or_, [1-x if 4-1-i<negationcount else x for i, x in enumerate(args)]), 4, [[lambda *args: get_nary_count_func(x)(*[1-z if 4-1-i<negationcount else z for i, z in enumerate(args)]) for x in cnf_linalg_solve(4)[0]]], None)[0], get_symnames(4,1)), "\\\\")
    
  for i in range(4, 16+1):
    covsets, coeffvar, coeffsubvar, coeffsub, coeffsubmix = cnf_linalg_solve(i)
    print('$' + str(i) + '$-CNF', '&', 'Count sets: $' + ','.join('\\{' + ','.join(str(z) for z in x) + '\\}' for x in covsets) + '$',
          "\\\\", '\\multicolumn{2}{c}{' + '$(' + str(coeffvar[0]) + ' + ' + '+'.join([str(x) + "s_" + str(i) for i, x in enumerate(coeffsubvar)]) + ")\\sum\\limits_{i \\in [1..n]} x_i + " + (str(coeffvar[1]) if coeffvar[1]!=1 else "") + "\\sum\\limits_{i,j \\in [1..n], i<j} x_ix_j + " +
          "+".join(str(x) + "s_" + str(i) for i, x in enumerate(coeffsub)) + " + " +
          '+'.join(str(x) + "s_" + str(ij[0]) + "s_" + str(ij[1]) for x, ij in zip(coeffsubmix, ((i, j) for i in range(len(coeffsub)) for j in range(i+1, len(coeffsub))))) + " + " +
          str(coeffvar[2]) + '$' + '}', "\\\\")
    #print(ilp_ideal_qubo_encoding(lambda *args: functools.reduce(operator.or_, args), i, [[get_nary_count_func(x) for x in cnf_linalg_solve(i)[0]]], None, i>=12))

  #print(badidxs, [syms[idx] for idx in badidxs])
  #print([[x, encodings[i][x]] for i, x in enumerate(best)])
  #validates 2-SAT encodings:
  #binary_ops = [lambda a, b: a or b, lambda a, b: a or (1-b), lambda a, b: (1-a) or (1-b)]
  #idxs = [sum(op(a,b)<<(4*a+2*b+c) for a,b,c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))) for op in binary_ops]
  #print([encodings[idx][best[idx]] for idx in idxs])
  #ab==s -> 3s+ab-2as-2bs
  #abc -> -b-ac+2
  ops = [lambda a, b, c: int((a and b) == c), lambda a, b, c: (1-a) or (1-b) or (1-c)]
  negsubst = ilp_ideal_qubo_encoding(ops[1], 3, [[x] for x in allbinarysubs], -1)
  bestnegsubst = max((i for i in range(len(allbinarysubs)) if not negsubst[i] is None), key=lambda x: np.count_nonzero(negsubst[x][:-1] == 0), default=0)
  print("Optimal negative substitution, normal substitution, optimal positive substitution")
  print("&", get_ltx_sub(negsubst, bestnegsubst), "&",
          get_ltx_form(negsubst[bestnegsubst], get_symnames(3, 1)), "\\\\")
  idxs = [nary_func_to_num(op, 3) for op in ops]
  for idx in idxs:
    print("&", get_ltx_sub(encodings[idx], best[idx]), "&",
          get_ltx_form(encodings[idx][best[idx]], get_symnames(3, 0 if best[idx] == 0 else 1)), "\\\\")

  print("Optimal 2-CNF Encodings")
  ops = [lambda a, b, c: a or b, lambda a, b, c: a or (1-b), lambda a, b, c: (1-a) or b, lambda a, b, c: (1-a) or (1-b)]
  negidxs = [(0, 0), (0, 1), (1, 0), (1, 1)]
  idxs=[nary_func_to_num(op, 3) for op in ops]
  for i, idx in enumerate(idxs):
    print("$" + (negsym if negidxs[i][0] else "") + symnames[0] + binopnamesltx[2] + (negsym if negidxs[i][1] else "") + symnames[1] + "$", "&",
          get_ltx_form(encodings[idx][best[idx]], get_symnames(3, 0 if best[idx] == 0 else 1)), "\\\\")
  print("Optimal Overall 3-CNF Encodings")
  idxs=[nary_func_to_num(op, 3) for op in allternarysat]
  negidxs = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
  for i, idx in enumerate(idxs):
    print("$" + (negsym if negidxs[i][0] else "") + symnames[0] + binopnamesltx[2] + (negsym if negidxs[i][1] else "") + symnames[1] + binopnamesltx[2] + (negsym if negidxs[i][2] else "") + symnames[2] + "$", "&",
          get_ltx_sub(encodings[idx], best[idx]), "&",
          get_ltx_form(encodings[idx][best[idx]], get_symnames(3, 1)), "\\\\")
  print("Best on Average Fixed Substitution 3-CNF Encodings")
  overallmax = [(i, np.sum([np.count_nonzero(encodings[idx][i][:-1] == 0) for idx in idxs])) for i in range(len(allbinarysubs)+1) if all(not encodings[idx][i] is None for idx in idxs)]
  overallidx = max(overallmax, key=lambda x: x[1])[0]
  for i, idx in enumerate(idxs):
    print("$" + (negsym if negidxs[i][0] else "") + symnames[0] + binopnamesltx[2] + (negsym if negidxs[i][1] else "") + symnames[1] + binopnamesltx[2] + (negsym if negidxs[i][2] else "") + symnames[2] + "$", "&",
          get_ltx_sub(encodings[idx], overallidx), "&",
          get_ltx_form(encodings[idx][overallidx], get_symnames(3, 1)), "\\\\")

#all_ternary_qubo = get_all_ternary_qubo_encoding()
def check_encodings():
  def check(validsub, correct, computed): return (correct == 0) == (computed == 0) if validsub else correct <= computed
  opt3, opt2m1_1, opt2m1_2, opt2m1_3, opt1m2_1, opt1m2_2, opt1m2_3, optm3 = [all_ternary_qubo[0][nary_func_to_num(ternsat, 3)][1:len(allbinarysubs)+1] for ternsat in allternarysat]
  for optidx in range(0, len(allbinarysubs)):
    for i, C in enumerate((opt3[optidx], opt2m1_1[optidx], opt2m1_2[optidx], opt2m1_3[optidx], opt1m2_1[optidx], opt1m2_2[optidx], opt1m2_3[optidx], optm3[optidx])):
      if C is None: continue
      c_0, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, c_10 = C.tolist()
      assert all([check(s == allbinarysubs[optidx](x_i, x_j, x_k), 1-allternarysat[i](x_i, x_j, x_k), c_0*x_i+c_1*x_j+c_2*x_k+c_3*x_i*x_j+c_4*x_i*x_k+c_5*x_j*x_k+c_6*x_i*s+c_7*x_j*s+c_8*x_k*s+c_9*s+c_10) for x_i, x_j, x_k, s in [(x_i,x_j,x_k,s) for s in (0, 1) for x_i, x_j, x_k in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1))]])
#all_ternary_qubo_encoding(); assert False
#check_encodings(); assert False
#print(find_ideal_qubo_encoding(lambda a, b, c: a or b or c, allbinarysubs))
#print(find_ideal_qubo_encoding(lambda a, b, c: a or b or (1-c), allbinarysubs + altbinarysubs))
#print(find_ideal_qubo_encoding(lambda a, b, c: a or (1-b) or (1-c), allbinarysubs + altbinarysubs))
#print(find_ideal_qubo_encoding(lambda a, b, c: (1-a) or (1-b) or (1-c), allbinarysubs))
#print(find_ideal_qubo_encoding(lambda a, b, c: 1-(a ^ (b and c))))
#https://arxiv.org/pdf/2302.03536.pdf
