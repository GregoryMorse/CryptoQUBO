import functools
import itertools
import math

from .cnf_tools import *

# ---------------------------------------------------------------------------
# Sieve of Atkin — O(n / log log n)
# ---------------------------------------------------------------------------
 
def sieve_of_atkin(limit: int) -> list[int]:
    """
    Return all primes up to and including `limit` using the Sieve of Atkin.
    Handles limit < 2 correctly (returns []).
    """
    if limit < 2:
        return []
    if limit == 2:
        return [2]
    if limit == 3:
        return [2, 3]
 
    # Start with 2 and 3 explicitly; sieve handles candidates >= 5
    sieve = bytearray(limit + 1)  # sieve[n] = 1 means prime candidate
 
    sqrt_limit = math.isqrt(limit)
 
    # Atkin's three quadratic forms — each flips the sieve bit
    # Form 1: 4x² + y² = n  →  n mod 12 in {1, 5}
    x = 1
    while 4 * x * x <= limit:
        y = 1
        while (n := 4 * x * x + y * y) <= limit:
            if n % 12 in (1, 5):
                sieve[n] ^= 1
            y += 2  # y odd only needed; but we check all y for correctness
            y -= 1
            y += 1
            # reset: iterate all y from 1
        # inner loop: all y >= 1
        x += 1
 
    # Redo inner loops properly (compact version above has a bug in y stepping)
    # Clear and redo correctly:
    sieve = bytearray(limit + 1)
 
    x = 1
    while (x2 := x * x) * 4 <= limit:
        y = 1
        while (n := 4 * x2 + y * y) <= limit:
            if n % 12 in (1, 5):
                sieve[n] ^= 1
            y += 1
        x += 1
 
    # Form 2: 3x² + y² = n  →  n mod 12 == 7
    x = 1
    while (x2 := x * x) * 3 <= limit:
        y = 1
        while (n := 3 * x2 + y * y) <= limit:
            if n % 12 == 7:
                sieve[n] ^= 1
            y += 1
        x += 1
 
    # Form 3: 3x² − y² = n  →  x > y, n mod 12 == 11
    x = 2
    while (x2 := x * x) * 3 - 1 <= limit:
        y = x - 1
        while y >= 1 and (n := 3 * x2 - y * y) <= limit:
            if n % 12 == 11:
                sieve[n] ^= 1
            y -= 1
        x += 1
 
    # Eliminate composites: for each prime p, mark p² multiples as composite
    for p in range(5, sqrt_limit + 1):
        if sieve[p]:
            p2 = p * p
            for k in range(p2, limit + 1, p2):
                sieve[k] = 0
 
    primes = [2, 3] + [n for n in range(5, limit + 1) if sieve[n]]
    return primes

#https://si2.epfl.ch/~demichel/publications/archive/2020/winston-exact.pdf
def circuit_min(fs, n, ssv=True, msv=False, ditt=False, rs=1):
  import itertools
  is_normal = [not bool(f(*([0]*n))) for f in fs]
  print(is_normal)
  def construct_circuit(r):
    outfuncs, Ar = [], []
    x, xk = [[(t&(1<<(n-1-i)))!=0 if i < n else make_sym(f'x_{i}_{t}') for t in range(1<<n)] for i in range(n+r)], None
    if ditt:
      xk = [[[make_sym(f'x_{i}_{t}_{k}') for k in range(2)] for t in range(1<<n)] for i in range(n, n+r)]
      s = [[[make_sym(f's_{i}_{j}_{k}') for k in range(2)] for j in range(i)] for i in range(n, n+r)]
    elif msv:
      s = [[make_sym(f's_{i}_{j}') for j in range(i)] for i in range(n, n+r)]
    else:
      s = [[[make_sym(f's_{i}_{j}_{k}') for k in range(i) if j < k] for j in range(i)] for i in range(n, n+r)]
    g = [[make_sym(f'g_{h}_{i}') for i in range(n, n+r)] for h in range(len(fs))]
    f = [[[False if p+q==0 else make_sym(f'f_{i}_{p}_{q}') for q in range(2)] for p in range(2)] for i in range(n, n+r)]
    for a, b, c in itertools.product((False, True), repeat=3):
      for t in range(1<<n):
        if ditt:
          outfuncs.extend([multi_input_reduce(any_([xor(x[i][t], a), xor(xk[i-n][t][0], b), xor(xk[i-n][t][1], c), xor(f[i-n][int(b)][int(c)], not_(a))])) for i in range(n, n+r) for k in range(i) for j in range(k)])
        elif msv:
          outfuncs.extend([multi_input_reduce(any_([not_(s[i-n][j]), not_(s[i-n][k]), xor(x[i][t], a), xor(x[j][t], b), xor(x[k][t], c), xor(f[i-n][int(b)][int(c)], not_(a))])) for i in range(n, n+r) for k in range(i) for j in range(k)])
        else:
          outfuncs.extend([multi_input_reduce(any_([not_(s[i-n][j][k-1-j]), xor(x[i][t], a), xor(x[j][t], b), xor(x[k][t], c), xor(f[i-n][int(b)][int(c)], not_(a))])) for i in range(n, n+r) for k in range(i) for j in range(k)])
    for t, b in enumerate(itertools.product((False, True), repeat=n)):
      outfuncs.extend([or_(not_(g[h][i-n]), xnor(x[i][t], fs[h](*b)))  for h in range(len(fs)) for i in range(n, n+r)])
    outfuncs.extend([multi_input_reduce(any_(g[h])) for h in range(len(fs))])
    if ditt:
      outfuncs.extend([implies(s[i-n][j][k], equal_(xk[i-n][t][k], x[j][t])) for t in range(1<<n) for i in range(n, n+r) for j in range(i) for k in range(2)])
      outfuncs.extend([any_([s[i-n][j][k] for j in range(i)]) for i in range(n, n+r) for k in range(2)])
      outfuncs.append(all_(or_(not_(s[i-n][j][0]), not_(s[i-n][jp][1])) for i in range(n, n+r) for j in range(i-1) for jp in range(j+1))) #step fanins are ordered
    elif msv:
      outfuncs.extend([multi_input_reduce(any_([not_(s[i-n][j]), not_(s[i-n][k]), not_(s[i-n][l])])) for i in range(n, n+r) for l in range(i) for k in range(l) for j in range(k)])
      outfuncs.extend([multi_input_reduce(any_(s[i-n][:k] + s[i-n][k+1:])) for i in range(n, n+r) for k in range(i)])
    else:
      outfuncs.extend([multi_input_reduce(any_(s[i-n][j][k-1-j] for k in range(i) for j in range(k))) for i in range(n, n+r)])
    Ar.extend([all_([any_([f[i-n][0][1], f[i-n][1][0], f[i-n][1][1]]), any_([f[i-n][0][1], not_(f[i-n][1][0]), not_(f[i-n][1][1])]), any_([not_(f[i-n][0][1]), f[i-n][1][0], not_(f[i-n][1][1])])]) for i in range(n, n+r)]) #only non-trivial operands
    if ditt: pass
    elif msv: pass
    elif ssv:
      Ar.extend([multi_input_reduce(any_([any_(g[k][i-n] for k in range(len(fs))), True if i==n+r-1 else any_(s[ip-n][j][i-1-j] for ip in range(i+1, n+r) for j in range(i)), True if i>=n+r-2 else any_(s[ip-n][i][j-1-i] for ip in range(i+1, n+r) for j in range(i+1, ip))])) for i in range(n, n+r)]) #use all steps
      Ar.extend([and_(or_(not_(s[i-n][j][k-1-j]), not_(s[ip-n][j][i-1-j])), or_(not_(s[i-n][j][k-1-j]), not_(s[ip-n][k][i-1-k]))) for i in range(n, n+r) for k in range(i) for j in range(k) for ip in range(i+1, n+r)]) #no reapplication of operands
      Ar.extend([or_(not_(s[i-n][j][k-1-j]), not_(s[i+1-n][jp][kp-1-jp])) for i in range(n, n+r-1) for k in range(i) for j in range(k) for kp in range(i) for jp in range(kp) if jp < j or kp < k]) #co-lexicographically ordered steps
      Ar.extend([implies(and_(s[i-n][j][k-1-j], s[i+1-n][j][k-1-j]), lt_cnf([f[i-n][p][q] for p in range(2) for q in range(2)], [f[i+1-n][p][q] for p in range(2) for q in range(2)])) for i in range(n, n+r-1) for k in range(i) for j in range(k)]) #co-lexicographically ordered operands
      #ordered symmetric variables
    return outfuncs, Ar, x, xk, g, s, f
  def check_circuit(r):
    outfuncs, Ar, x, xk, g, s, f = construct_circuit(r)
    cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_(outfuncs + Ar)))
    xorclauses = [([varmap[z[0][0]]] + [varmap[x] for x in z[1][1][1]], z[1][0]==MULTIXNOR) for z in submap if len(z[1])==2 and z[1][0] in (MULTIXOR, MULTIXNOR)]
    print(n, r, len(cnf), len(xorclauses), max(abs(x) for clause in cnf for x in clause))
    sat, sol = do_pycryptosat(cnf, xorclauses=xorclauses)
    return (sol, x, xk, g, s, f, varmap) if sat else None
  for r in range(rs, n*len(fs)):
    sat = check_circuit(r)
    print(sat)
    if not sat is None:
      sol, x, xk, g, s, f, varmap = sat
      print([[sol[varmap[z[0]]] for z in y] for y in x[n:]])
      operators = ['FALSE', 'CNIMPLY', 'NIMPLY', 'XOR', 'AND', 'RIGHT', 'LEFT', 'OR']
      operators = ['⊥', '↚ ', '↛ ', '⊕ ', '∧', '⊥∨', '∨⊥', '∨']
      if ditt:
        print([f'x_{i}=' + operators[sum((1<<(2*q+p-1))*sol[varmap[f[i-n][p][q][0]]] for p in range(2) for q in range(2) if p+q!=0)].join([f'x_{j}' for j in range(i) for k in range(2) if sol[varmap[s[i-n][j][k][0]]]]) for i in range(n, n+r)])
      elif msv:
        print([f'x_{i}=' + operators[sum((1<<(2*q+p-1))*sol[varmap[f[i-n][p][q][0]]] for p in range(2) for q in range(2) if p+q!=0)].join([f'x_{j}' for j in range(i) if sol[varmap[s[i-n][j][0]]]]) for i in range(n, n+r)])
      else:
        print([[z for z in [[f'x_{i}=x_{j}' + operators[sum((1<<(2*q+p-1))*sol[varmap[f[i-n][p][q][0]]] for p in range(2) for q in range(2) if p+q!=0)] + f'x_{k}' for k in range(i) if j < k and sol[varmap[s[i-n][j][k-1-j][0]]]] for j in range(i)] if z!=[]][0] for i in range(n, n+r)])
      print([[f'f_{h}=x_{i}' for i in range(n, n+r) if sol[varmap[g[h][i-n][0]]]][0] for h in range(len(fs))])
      #print(f'x_{i}=' + '&'.join(['⊕ '.join(f'x_{j}' for j in range(i) if sol[varmap[s[c][i-n][j][0]]]) for c in range(2)]))
      break
#circuit_min([lambda a,b,c: a^b^c, lambda a,b,c: a+b+c>=2], 3, ssv=False, msv=False, ditt=True); assert False
#circuit_min([lambda a,b,c: a^b^c, lambda a,b,c: a+b+c>=2], 3, ssv=False, msv=True); assert False
#circuit_min([lambda a,b,c: a^b^c, lambda a,b,c: a+b+c>=2], 3); assert False
#circuit_min([lambda a,b,c: (a^b)&(not c)], 3, ssv=False, msv=False, ditt=True); assert False
#https://eprint.iacr.org/2020/530.pdf
def xor_reduce(vals, use_multixor=False):
  vals = list(vals)
  if len(vals) == 0: return get_false()
  exp = functools.reduce(xor, vals)
  return multi_input_reduce(exp) if use_multixor else exp

def parity_clause_to_cnf(vars_, is_odd):
  clauses = []
  for bits in itertools.product((False, True), repeat=len(vars_)):
    if (sum(bits) & 1) == int(is_odd): continue
    clauses.append([(-v if bit else v) for v, bit in zip(vars_, bits)])
  return clauses

def xor_equiv_cnf(a, b, out):
  return [[a, b, -out], [-a, -b, -out], [-a, b, out], [a, -b, out]]

def parity_clause_to_tseitin_cnf(vars_, is_odd, next_var):
  vars_ = list(vars_)
  if len(vars_) == 0:
    return ([[]] if is_odd else []), next_var
  if len(vars_) == 1:
    return ([[vars_[0]] if is_odd else [-vars_[0]]]), next_var
  clauses = []
  cur = vars_[0]
  for nxt in vars_[1:-1]:
    next_var += 1
    clauses.extend(xor_equiv_cnf(cur, nxt, next_var))
    cur = next_var
  last = vars_[-1]
  if is_odd:
    clauses.extend([[cur, last], [-cur, -last]])
  else:
    clauses.extend([[cur, -last], [-cur, last]])
  return clauses, next_var

def extract_xorclauses(submap, varmap):
  return [([varmap[z[0][0]]] + [varmap[x] for x in z[1][1][1]], z[1][0]==MULTIXNOR)
          for z in submap if len(z[1])==2 and z[1][0] in (MULTIXOR, MULTIXNOR)]

def wff_to_cnf_safe(exp):
  if exp is True:
    return [], {}, [], []
  if exp is False:
    return [[]], {}, [], []
  if isinstance(exp, list) and len(exp) == 1:
    return [[1]], {exp[0]: 1}, [], []
  if isinstance(exp, list) and len(exp) == 2 and isinstance(exp[1], str):
    return [[-1]], {exp[1]: 1}, [], []
  return wff_to_cnf(exp)

class SolveUnknown(RuntimeError):
  pass

def do_pycryptosat_local(cnf, assumptions=None, guided=None, xorclauses=None,
                         threads=1, time_limit=None, confl_limit=None):
  from pycryptosat import Solver
  assumptions = [] if assumptions is None else assumptions
  guided = [] if guided is None else guided
  xorclauses = [] if xorclauses is None else xorclauses
  kwargs = {'threads': threads}
  if time_limit is not None:
    kwargs['time_limit'] = time_limit
  if confl_limit is not None:
    kwargs['confl_limit'] = confl_limit
  pycs = Solver(**kwargs)
  pycs.add_clauses(cnf)
  for xorclause, ispos in xorclauses:
    pycs.add_xor_clause(xorclause, ispos)
  if len(guided) != 0:
    while True:
      sat, solution = pycs.solve()
      if not sat: return sat, solution
      counterexample = next(iter(x for x in guided if solution[x]), None)
      if counterexample is None: return sat, solution
      pycs.add_clause([-counterexample])
  return pycs.solve(assumptions=assumptions)

def solve_cnf(cnf, xorclauses=None, guided=None, solver='pycryptosat',
              pysat_solver='glucose421', max_xor_cnf_width=4,
              pycryptosat_threads=1, pycryptosat_time_limit=None,
              pycryptosat_confl_limit=None):
  xorclauses = [] if xorclauses is None else xorclauses
  guided = [] if guided is None else guided
  if solver in ('pycryptosat', 'auto'):
    try:
      sat, sol = do_pycryptosat_local(cnf, guided=guided, xorclauses=xorclauses,
                                      threads=pycryptosat_threads,
                                      time_limit=pycryptosat_time_limit,
                                      confl_limit=pycryptosat_confl_limit)
      if sat is None:
        raise SolveUnknown('pycryptosat returned UNKNOWN')
      return sat, sol
    except (ModuleNotFoundError, ImportError) as exc:
      if isinstance(exc, ModuleNotFoundError) and exc.name != 'pycryptosat': raise
      if solver == 'pycryptosat': raise
  elif solver not in ('pysat', 'pycosat'):
    raise ValueError("solver must be 'pycryptosat', 'pysat', 'pycosat', or 'auto'")
  fallback_cnf = list(cnf)
  if len(xorclauses) != 0:
    max_xor = max(len(x[0]) for x in xorclauses)
    next_var = max(abs(x) for clause in fallback_cnf for x in clause)
    for vars_, is_odd in xorclauses:
      if len(vars_) <= max_xor_cnf_width:
        fallback_cnf.extend(parity_clause_to_cnf(vars_, is_odd))
      else:
        clauses, next_var = parity_clause_to_tseitin_cnf(vars_, is_odd, next_var)
        fallback_cnf.extend(clauses)
  if len(guided) != 0:
    raise RuntimeError('guided solving currently requires pycryptosat')
  if solver in ('pysat', 'auto'):
    try:
      sat, sol = do_pysat(fallback_cnf, solver=pysat_solver)
      if sat is None:
        raise SolveUnknown('pysat returned UNKNOWN')
      return sat, sol
    except ModuleNotFoundError as exc:
      if exc.name != 'pysat': raise
      if solver == 'pysat': raise
  try:
    return do_pycosat(fallback_cnf)
  except ModuleNotFoundError as exc:
    if exc.name != 'pycosat': raise
  raise RuntimeError('install pycryptosat, python-sat, or pycosat to solve the generated CNF')

def construct_xag(num_inputs, num_outputs, r, prefix='xag', use_multixor=False, p=None,
                  require_all_inputs=False, require_all_gates=True,
                  require_nonempty_linear=True, require_nonempty_fanins=None,
                  require_nonempty_outputs=None, order_fanins=True,
                  disjoint_fanins=False, no_subset_fanins=False,
                  subset_constraints=False, essential_inputs=None,
                  symmetric_input_pairs=(), p_count_outputs=True):
  Ar = []
  s = [[[make_sym(f'{prefix}_s_{c}_{i}_{j}') for j in range(i)]
        for i in range(num_inputs, num_inputs+r)] for c in range(2)]
  sout = [[make_sym(f'{prefix}_o_{i}_{j}') for j in range(num_inputs+r)]
          for i in range(num_outputs)]
  fanin_sets = [[s[c][i-num_inputs][j] for j in range(i)]
                for i in range(num_inputs, num_inputs+r) for c in range(2)]
  output_sets = [[sout[i][j] for j in range(num_inputs+r)]
                 for i in range(num_outputs)]
  S = fanin_sets + output_sets
  if require_nonempty_fanins is None:
    require_nonempty_fanins = require_nonempty_linear
  if require_nonempty_outputs is None:
    require_nonempty_outputs = require_nonempty_linear
  if require_nonempty_fanins:
    Ar.extend([multi_input_reduce(any_(Sl)) for Sl in fanin_sets])
  if require_nonempty_outputs:
    Ar.extend([multi_input_reduce(any_(Sl)) for Sl in output_sets])
  if order_fanins:
    Ar.extend([lt_cnf(s[0][i-num_inputs], s[1][i-num_inputs])
               for i in range(num_inputs, num_inputs+r)])
  if require_all_inputs or require_all_gates:
    required_inputs = (range(num_inputs) if require_all_inputs else
                       (() if essential_inputs is None else essential_inputs))
    for i in required_inputs:
      Ar.append(multi_input_reduce(any_(Sl[i] for Sl in S if i < len(Sl))))
    start = num_inputs
    Ar.extend([multi_input_reduce(any_(Sl[i] for Sl in S if i < len(Sl)))
               for i in range(start, num_inputs+r)])
  if disjoint_fanins:
    Ar.extend([all_(nand(s[0][i-num_inputs][j], s[1][i-num_inputs][j])
                    for j in range(i)) for i in range(num_inputs, num_inputs+r)])
  if no_subset_fanins:
    Ar.extend([
      and_(
        multi_input_reduce(any_(nimplies(s[0][i-num_inputs][j], s[1][i-num_inputs][j])
                                for j in range(i))),
        multi_input_reduce(any_(cnimplies(s[0][i-num_inputs][j], s[1][i-num_inputs][j])
                                for j in range(i))))
      for i in range(num_inputs, num_inputs+r)])
  for j, k in symmetric_input_pairs:
    for l, Sl in enumerate(S):
      if k < len(Sl):
        earlier_or_same_j = [S[m][j] for m in range(l + 1) if j < len(S[m])]
        Ar.append(implies(Sl[k], multi_input_reduce(any_(earlier_or_same_j))))
  if subset_constraints:
    Ar.extend([all_(implies(and_(Sl[i], all_(implies(Sl[j], and_(s[0][i-num_inputs][j], s[1][i-num_inputs][j])) for j in range(i))),
                            multi_input_reduce(all_(equal_(Sl[j], and_(s[0][i-num_inputs][j], s[1][i-num_inputs][j])) for j in range(i))))
                    for i in range(num_inputs, len(Sl))) for Sl in S if len(Sl)>num_inputs])
  if not p is None:
    tosum = [[s[c][i-num_inputs][j]]
             for i in range(num_inputs, num_inputs+r) for c in range(2)
             for j in range(i)]
    if p_count_outputs:
      tosum.extend([[sout[i][j]] for i in range(num_outputs)
                    for j in range(num_inputs+r)])
    while len(tosum) != 1:
      tosum = [addcarry(tosum[i], tosum[i+1]) for i in range(0, len(tosum)-1, 2)] + (tosum[-1:] if len(tosum)&1 else [])
    Ar.append(lte_cnf(tosum[0], integer_to_bits(p, len(tosum[0]))))
  return Ar, s, sout

def essential_variables(fs, n):
  essentials = []
  for bit in range(n):
    others = [i for i in range(n) if i != bit]
    for values in itertools.product((False, True), repeat=n-1):
      lo = [False] * n
      hi = [False] * n
      for idx, value in zip(others, values):
        lo[idx] = hi[idx] = value
      lo[bit] = False
      hi[bit] = True
      if any(bool(f(*lo)) != bool(f(*hi)) for f in fs):
        essentials.append(bit)
        break
  return tuple(essentials)

def symmetric_variable_pairs(fs, n):
  pairs = []
  for j in range(n):
    for k in range(j + 1, n):
      symmetric = True
      for values in itertools.product((False, True), repeat=n):
        swapped = list(values)
        swapped[j], swapped[k] = swapped[k], swapped[j]
        if any(bool(f(*values)) != bool(f(*swapped)) for f in fs):
          symmetric = False
          break
      if symmetric:
        pairs.append((j, k))
  return tuple(pairs)

def eval_xag(inputs, s, sout, use_multixor=False):
  funcs = list(inputs)
  r = len(s[0])
  num_inputs = len(inputs)
  for i in range(num_inputs, num_inputs+r):
    funcs.append(all_([xor_reduce((and_(s[c][i-num_inputs][j], funcs[j]) for j in range(i)), use_multixor)
                       for c in range(2)]))
  return [xor_reduce((and_(out[j], funcs[j]) for j in range(len(funcs))), use_multixor)
          for out in sout], funcs

def construct_xor_outputs(num_inputs, num_outputs, prefix='xor'):
  return [[make_sym(f'{prefix}_o_{i}_{j}') for j in range(num_inputs)]
          for i in range(num_outputs)]

def normalize_init_lutvars(init_lutvars, numluts, free_init_lutvars=True):
  if isinstance(init_lutvars, str):
    mode = init_lutvars
  elif init_lutvars is None:
    mode = 'free' if free_init_lutvars else 'alternating'
  else:
    return init_lutvars, 'custom'
  if mode == 'free':
    return [make_sym(f'init_lut_{i}') for i in range(numluts)], mode
  if mode == 'zero':
    return [get_false() for _ in range(numluts)], mode
  if mode == 'alternating':
    return [get_false() if i % 2 == 0 else get_true()
            for i in range(numluts)], mode
  raise ValueError("init_lutvars must be 'free', 'zero', 'alternating', or a sequence")

def lut2_selector_coefficients(xag_sout, num_regs, numluts, mux, logregs,
                               lut, port):
  width = logregs if mux == 'binary' else num_regs
  base = (lut * 6 + port) * width
  coeffs = []
  for row in xag_sout[base:base + width]:
    coeffs.extend(row)
  return coeffs

def lut2_address_port_order_constraints(xag_sout, num_regs, numluts, mux,
                                        logregs):
  return [
    lte_cnf(
      lut2_selector_coefficients(
        xag_sout, num_regs, numluts, mux, logregs, lut, 0),
      lut2_selector_coefficients(
        xag_sout, num_regs, numluts, mux, logregs, lut, 1))
    for lut in range(numluts)
  ]

def xag_gate_input_count(sol, varmap, s, num_inputs):
  return sum(sol[varmap[s[c][i-num_inputs][j][0]]]
             for i in range(num_inputs, num_inputs+len(s[0])) for c in range(2) for j in range(i))

def xag_used_gate_indices(sol, varmap, s, sout, num_inputs):
  used = set()
  stack = [j for out in sout for j in range(num_inputs+len(s[0]))
           if sol[varmap[out[j][0]]] and j >= num_inputs]
  while len(stack) != 0:
    gate = stack.pop()
    if gate in used:
      continue
    used.add(gate)
    for c in range(2):
      for j in range(gate):
        if sol[varmap[s[c][gate-num_inputs][j][0]]] and j >= num_inputs:
          stack.append(j)
  return tuple(sorted(used))

def format_xag_solution(sol, varmap, s, sout, input_prefix='x', output_prefix='f'):
  num_inputs = len(s[0][0]) if len(s[0]) != 0 else len(sout[0])
  lines = []
  for i in range(num_inputs, num_inputs+len(s[0])):
    parts = []
    for c in range(2):
      terms = [f'{input_prefix}_{j}' for j in range(i) if sol[varmap[s[c][i-num_inputs][j][0]]]]
      parts.append(' ^ '.join(terms) if len(terms) != 0 else '0')
    lines.append(f'{input_prefix}_{i}=({parts[0]}) & ({parts[1]})')
  for i, out in enumerate(sout):
    terms = [f'{input_prefix}_{j}' for j in range(len(out)) if sol[varmap[out[j][0]]]]
    lines.append(f'{output_prefix}_{i}=' + (' ^ '.join(terms) if len(terms) != 0 else '0'))
  return lines

def xag_solution_supports(sol, varmap, s, sout, num_inputs):
  gate_supports = []
  for i in range(num_inputs, num_inputs+len(s[0])):
    gate_supports.append(tuple(tuple(j for j in range(i) if sol[varmap[s[c][i-num_inputs][j][0]]])
                               for c in range(2)))
  output_supports = [tuple(j for j in range(num_inputs+len(s[0])) if sol[varmap[out[j][0]]])
                     for out in sout]
  return gate_supports, output_supports

def complete_xag_solution_vars(sol, varmap, s, sout):
  sol = list(sol)
  names = []
  for c in range(2):
    for gate in s[c]:
      names.extend(sym[0] for sym in gate)
  for out in sout:
    names.extend(sym[0] for sym in out)
  for name in sorted(set(names)):
    if name not in varmap:
      varmap[name] = len(sol)
      sol.append(False)
    elif varmap[name] >= len(sol):
      sol.extend([False] * (varmap[name] - len(sol) + 1))
  return sol

def eval_support_xor(funcs, support):
  v = False
  for j in support:
    v ^= bool(funcs[j])
  return v

def eval_xag_supports(inputs, gate_supports, output_supports):
  funcs = list(bool(x) for x in inputs)
  for left, right in gate_supports:
    funcs.append(eval_support_xor(funcs, left) and eval_support_xor(funcs, right))
  return [eval_support_xor(funcs, out) for out in output_supports]

def lut2_bool(a, b, c, d, e, f):
  return ([c, d, e, f][int(a)*2 + int(b)])

def trace_lut2_result(result, bits):
  if result['map_strategy'] not in ('xag', 'xor'):
    raise NotImplementedError('manual trace currently requires an XAG/XOR switch map result')
  n = result['n']
  numluts = result['numluts']
  lutlayer = [bool(x) for x in result['init_lutvars']]
  const_regs = [bool(x) for x in result.get('const_reg_values', ())]
  alllayers = []
  width = result['logregs'] if result['mux'] == 'binary' else result['num_regs']
  trace = []
  for ll in range(result['neededlayers']):
    regs = (list(bool(x) for x in bits[:n]) +
            [bool(x) for x in integer_to_bits(ll, result['counterbits'])] +
            lutlayer + const_regs)
    swouts = eval_xag_supports(regs, result['switch_gate_supports'], result['switch_output_supports'])
    nextlayer = []
    layer_trace = {'round': ll, 'registers': tuple(regs), 'luts': []}
    for i in range(numluts):
      ports = []
      selectors = []
      for j in range(6):
        sel = swouts[(i*6+j)*width:(i*6+j+1)*width]
        if result['mux'] == 'binary':
          idx = bits_to_integer(sel)
          assert idx < len(regs), (idx, len(regs), sel, regs)
          ports.append(regs[idx])
          selectors.append((tuple(sel), idx))
        else:
          idxs = [idx for idx, s in enumerate(sel) if s]
          assert len(idxs) == 1, (idxs, sel)
          ports.append(regs[idxs[0]])
          selectors.append((tuple(sel), idxs[0]))
      value = lut2_bool(*ports)
      nextlayer.append(value)
      layer_trace['luts'].append({'lut': i, 'selectors': tuple(selectors),
                                  'ports': tuple(ports), 'value': value})
    lutlayer = nextlayer
    alllayers.extend(lutlayer)
    trace.append(layer_trace)
  selected = [(idx, val) for idx, (val, ok) in enumerate(zip(alllayers, result['outputs'])) if ok]
  assert len(selected) != 0, result['outputs']
  return {'bits': tuple(bool(x) for x in bits[:n]), 'layers': tuple(trace),
          'lut_outputs': tuple(alllayers), 'selected_outputs': tuple(selected),
          'value': selected[0][1]}

def simulate_lut2_result(result, bits):
  return trace_lut2_result(result, bits)['value']

def verify_lut2_result(n, f, result):
  ok, _ = manual_validate_lut2_result(n, f, result)
  return ok

def manual_validate_lut2_result(n, f, result, collect_traces=False, stop_on_error=True):
  traces, failures = [], []
  for bits in itertools.product((False, True), repeat=n):
    expected = bool(f(*bits))
    try:
      trace = trace_lut2_result(result, bits)
      actual = trace['value']
    except AssertionError as exc:
      trace = {'bits': tuple(bool(x) for x in bits), 'error': repr(exc)}
      actual = None
    if collect_traces:
      traces.append(trace)
    if actual != expected:
      failure = {'bits': bits, 'expected': expected, 'actual': actual, 'trace': trace}
      failures.append(failure)
      if stop_on_error:
        return False, {'failures': failures, 'traces': traces}
  return len(failures) == 0, {'failures': failures, 'traces': traces}

def lut2_register_roles(n, counterbits, numluts, const_reg_values=()):
  roles = []
  idx = 0
  for bit in range(n):
    roles.append({'index': idx, 'name': f'r_{idx}', 'role': 'input',
                  'bit': bit, 'label': f'input_bit_{bit}'})
    idx += 1
  for bit in range(counterbits):
    roles.append({'index': idx, 'name': f'r_{idx}', 'role': 'counter',
                  'bit': bit, 'label': f'counter_bit_{bit}'})
    idx += 1
  for lut in range(numluts):
    roles.append({'index': idx, 'name': f'r_{idx}', 'role': 'lut_state',
                  'lut': lut, 'label': f'lut_{lut}_state'})
    idx += 1
  for const_idx, value in enumerate(const_reg_values):
    roles.append({'index': idx, 'name': f'r_{idx}', 'role': 'constant',
                  'constant': const_idx, 'value': bool(value),
                  'label': f'const_{int(bool(value))}'})
    idx += 1
  return roles

def lut2_register_summary(n, counterbits, numluts, const_reg_values=()):
  roles = lut2_register_roles(n, counterbits, numluts, const_reg_values)
  return {
    'input_little_endian': [f'r_{i}' for i in range(n)],
    'input_display_msb_first': [f'r_{i}' for i in reversed(range(n))],
    'counter_little_endian': [f'r_{n+i}' for i in range(counterbits)],
    'lut_state': [
      f"lut_{i}=r_{n + counterbits + i}" for i in range(numluts)
    ],
    'constants': [
      f"const_{int(bool(v))}=r_{n + counterbits + numluts + i}"
      for i, v in enumerate(const_reg_values)
    ],
    'roles': roles,
  }

def normalize_const_reg_values(include_const_regs=False, const_reg_values=None):
  if const_reg_values is None:
    return [get_false(), get_true()] if include_const_regs else []
  return [get_true() if bool(value) else get_false()
          for value in const_reg_values]

def xag_min(fs, n, rs=1, guided=True, use_multixor=False, verbose=True,
            care=None):
  import itertools
  is_normal = [not bool(f(*([0]*n))) for f in fs]
  if verbose:
    print(is_normal)
  if care is None:
    essential_inputs = essential_variables(fs, n)
    symmetric_pairs = symmetric_variable_pairs(fs, n)
  else:
    # Care-aware symmetry detection is possible but is not required for
    # correctness. Avoid imposing total-function symmetries on a partial map.
    essential_inputs = ()
    symmetric_pairs = ()
  def construct_xag(r, p=None):
    outfuncs, Ar = [], []
    s = [[[make_sym(f's_{c}_{i}_{j}') for j in range(i)] for i in range(n, n+r)] for c in range(2)]
    sout = [[make_sym(f's_{i}_{j}') for j in range(n+r)] for i in range(len(fs))]
    xor_reduce = multi_input_reduce if use_multixor else lambda x: x
    for x in itertools.product((False, True), repeat=n):
      funcs = list(x)
      for i in range(n, n+r):
        funcs.append(all_([xor_reduce(functools.reduce(xor, (and_(s[c][i-n][j], funcs[j]) for j in range(i)))) for c in range(2)]))
      outfuncs.append(all_(xor_reduce(equal_(bool(f(*x)), functools.reduce(xor, (and_(sout[i][j], funcs[j]) for j in range(n+r))))) for i, f in enumerate(fs)))
    S = [[s[c][i-n][j] for j in range(i)] for i in range(n, n+r) for c in range(2)] + [[sout[i][j] for j in range(n+r)] for i in range(len(fs))] # [[multi_input_reduce(any_(sout[i][j] for i in range(len(fs)))) for j in range(n+r)]]
    Ar.extend([multi_input_reduce(any_(Sl)) for Sl in S]) #all linear functions have at least one variable
    #commutativity
    #Ar.extend([knuth_lt_cnf(s[0][i-n], s[1][i-n], symname=f'aux_{i}') for i in range(n, n+r)])
    Ar.extend([lt_cnf(s[0][i-n], s[1][i-n]) for i in range(n, n+r)])
    #check for symmetric input variables in function?
    Ar.extend([multi_input_reduce(any_(Sl[i] for Sl in S if i < len(Sl))) for i in range(n+r)]) #all gates and all essential variables must be used
    #Ar.extend([and_(multi_input_reduce(any_(nimplies(s[0][i-n][j], s[1][i-n][j]) for j in range(i))), multi_input_reduce(any_(cnimplies(s[0][i-n][j], s[1][i-n][j]) for j in range(i)))) for i in range(n, n+r)]) #linear fan-ins are not subsets
    Ar.extend([all_(nand(s[0][i-n][j], s[1][i-n][j]) for j in range(i)) for i in range(n, n+r)]) #linear fan-ins are not overlapping, will not hold in general
    Ar.extend([all_(implies(and_(Sl[i], all_(implies(Sl[j], and_(s[0][i-n][j], s[1][i-n][j])) for j in range(i))), multi_input_reduce(all_(equal_(Sl[j], and_(s[0][i-n][j], s[1][i-n][j])) for j in range(i)))) for i in range(n, len(Sl))) for Sl in S if len(Sl)>n]) #multi-level subset relation
    if not p is None:
      tosum = [[s[c][i-n][j]] for i in range(n, n+r) for c in range(2) for j in range(i)] #+ [sout[i][j] for i in range(len(fs)) for j in range(n+r)]
      while len(tosum) != 1:
        tosum = [addcarry(tosum[i], tosum[i+1]) for i in range(0, len(tosum)-1, 2)] + (tosum[-1:] if len(tosum)&1 else [])
      Ar.append(lte_cnf(tosum[0], integer_to_bits(p, len(tosum[0]))))
    return outfuncs, Ar, s, sout
  def construct_xag_shared(r, p=None):
    outfuncs = []
    Ar, s, sout = globals()['construct_xag'](
      n, len(fs), r, prefix='xag', use_multixor=use_multixor, p=p,
      require_all_inputs=False, require_all_gates=True,
      require_nonempty_linear=True, order_fanins=True,
      disjoint_fanins=False, no_subset_fanins=True,
      subset_constraints=True, essential_inputs=essential_inputs,
      symmetric_input_pairs=symmetric_pairs)
    for x in itertools.product((False, True), repeat=n):
      if care is not None and not care(*x):
        continue
      outs, _ = eval_xag(x, s, sout, use_multixor=use_multixor)
      eqs = [equal_(bool(f(*x)), outs[i]) for i, f in enumerate(fs)]
      outfuncs.append(all_([multi_input_reduce(eq) if use_multixor else eq for eq in eqs]))
    return outfuncs, Ar, s, sout
  construct_xag = construct_xag_shared
  """
  def check_xag_guided(r, p=None):
    Fidx = []
    while True:
      outfuncs, Ar, s, sout = construct_xag(r, p)
      print(n, r, p, len(cnf), max(abs(x) for clause in cnf for x in clause), Fidx)
      cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_([outfuncs[i] for i in Fidx]+Ar)))
      sat, sol = do_pycryptosat(cnf)
      if not sat: return None
      for k, x in enumerate(itertools.product((False, True), repeat=n)):
        funcs = list(x)
        for i in range(n, n+r):
          funcs.append(all_([functools.reduce(xor, (and_(sol[varmap[s[c][i-n][j][0]]], funcs[j]) for j in range(i))) for c in range(2)]))
        if not all_(equal_(bool(f(*x)), functools.reduce(xor, (and_(sol[varmap[sout[i][j][0]]], funcs[j]) for j in range(n+r)))) for i, f in enumerate(fs)):
          Fidx.append(k)
          break
      else: return (sol, s, sout, varmap)
  """
  def check_xag_guided(r, p=None):
    outfuncs, Ar, s, sout = construct_xag(r, p)
    care_inputs = tuple(
      x for x in itertools.product((False, True), repeat=n)
      if care is None or care(*x)
    )
    guideorder = sorted(
      enumerate(care_inputs),
      reverse=True,
      key=lambda x: sum([bool(f(*x[1])) for f in fs]),
    )
    exclude = [True if i==0 else make_sym(f'g_{i}') for i in range(len(outfuncs))]
    cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_(binary_apply(or_, exclude, outfuncs)+Ar)))
    xorclauses = extract_xorclauses(submap, varmap)
    if verbose:
      print(n, r, p, len(cnf), len(xorclauses),
            max(abs(x) for clause in cnf for x in clause))
    sat, sol = solve_cnf(cnf, guided=[varmap[exclude[x[0]][0]] for x in guideorder if x[0]!=0], xorclauses=xorclauses)
    return (sol, s, sout, varmap) if sat else None
  def check_xag(r, p=None):
    outfuncs, Ar, s, sout = construct_xag(r, p)
    cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_(outfuncs + Ar)))
    xorclauses = extract_xorclauses(submap, varmap)
    if verbose:
      print(n, r, p, len(cnf), len(xorclauses),
            max(abs(x) for clause in cnf for x in clause))
    sat, sol = solve_cnf(cnf, xorclauses=xorclauses)
    return (sol, s, sout, varmap) if sat else None
  for r in range(rs, n*len(fs)):
    sat = check_xag_guided(r) if guided else check_xag(r) #p=2*r
    if not sat is None:
      sol, s, sout, varmap = sat
      p = (
        sum(
          sol[varmap[s[c][i-n][j][0]]]
          for i in range(n, n+r) for c in range(2) for j in range(i)
        )
        + sum(
          sol[varmap[sout[i][j][0]]]
          for i in range(len(fs)) for j in range(n+r)
        )
      )
      while p > 0:
        sat = check_xag(r, p-1)
        if not sat is None:
          sol, s, sout, varmap = sat
          p = (
            sum(
              sol[varmap[s[c][i-n][j][0]]]
              for i in range(n, n+r) for c in range(2) for j in range(i)
            )
            + sum(
              sol[varmap[sout[i][j][0]]]
              for i in range(len(fs)) for j in range(n+r)
            )
          )
        else: break
      sol = complete_xag_solution_vars(sol, varmap, s, sout)
      gate_supports, output_supports = xag_solution_supports(
        sol, varmap, s, sout, n
      )
      if verbose:
        print(varmap, sol, r, p)
        for line in format_xag_solution(sol, varmap, s, sout):
          print(line)
      return {
        'input_count': n,
        'output_count': len(fs),
        'gate_count': r,
        'linear_input_count': p,
        'gate_supports': tuple(gate_supports),
        'output_supports': tuple(output_supports),
      }
  return None
#xag_min([lambda *args,j=j: mul_gf2_2_funcs(j, *args) for j in range(2)], 4); assert False
#xag_min([lambda *args,j=j: modinv_gf2_4_funcs(j, *args) for j in range(4)], 4); assert False
#for j in range(4):
#  xag_min([lambda *args,j=j: 1 if [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]][sum(x<<i for i, x in enumerate(args[:4]))][sum(x<<i for i, x in enumerate(args[4:]))]&(1<<j) else 0], 8, rs=1, guided=True)
#xag_min([lambda *args,j=j: 1 if [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]][sum(x<<i for i, x in enumerate(args[:4]))][sum(x<<i for i, x in enumerate(args[4:]))]&(1<<j) else 0 for j in range(4)], 8, rs=8, guided=True); assert False
#for j in range(8):
#  xag_min([lambda *args,j=j: 1 if [0, 1, 141, 246, 203, 82, 123, 209, 232, 79, 41, 192, 176, 225, 229, 199, 116, 180, 170, 75, 153, 43, 96, 95, 88, 63, 253, 204, 255, 64, 238, 178, 58, 110, 90, 241, 85, 77, 168, 201, 193, 10, 152, 21, 48, 68, 162, 194, 44, 69, 146, 108, 243, 57, 102, 66, 242, 53, 32, 111, 119, 187, 89, 25, 29, 254, 55, 103, 45, 49, 245, 105, 167, 100, 171, 19, 84, 37, 233, 9, 237, 92, 5, 202, 76, 36, 135, 191, 24, 62, 34, 240, 81, 236, 97, 23, 22, 94, 175, 211, 73, 166, 54, 67, 244, 71, 145, 223, 51, 147, 33, 59, 121, 183, 151, 133, 16, 181, 186, 60, 182, 112, 208, 6, 161, 250, 129, 130, 131, 126, 127, 128, 150, 115, 190, 86, 155, 158, 149, 217, 247, 2, 185, 164, 222, 106, 50, 109, 216, 138, 132, 114, 42, 20, 159, 136, 249, 220, 137, 154, 251, 124, 46, 195, 143, 184, 101, 72, 38, 200, 18, 74, 206, 231, 210, 98, 12, 224, 31, 239, 17, 117, 120, 113, 165, 142, 118, 61, 189, 188, 134, 87, 11, 40, 47, 163, 218, 212, 228, 15, 169, 39, 83, 4, 27, 252, 172, 230, 122, 7, 174, 99, 197, 219, 226, 234, 148, 139, 196, 213, 157, 248, 144, 107, 177, 13, 214, 235, 198, 14, 207, 173, 8, 78, 215, 227, 93, 80, 30, 179, 91, 35, 56, 52, 104, 70, 3, 140, 221, 156, 125, 160, 205, 26, 65, 28][sum(x<<i for i, x in enumerate(args))]&(1<<j) else 0], 8, rs=1, guided=False)
#xag_min([lambda *args,j=j: 1 if [0, 1, 141, 246, 203, 82, 123, 209, 232, 79, 41, 192, 176, 225, 229, 199, 116, 180, 170, 75, 153, 43, 96, 95, 88, 63, 253, 204, 255, 64, 238, 178, 58, 110, 90, 241, 85, 77, 168, 201, 193, 10, 152, 21, 48, 68, 162, 194, 44, 69, 146, 108, 243, 57, 102, 66, 242, 53, 32, 111, 119, 187, 89, 25, 29, 254, 55, 103, 45, 49, 245, 105, 167, 100, 171, 19, 84, 37, 233, 9, 237, 92, 5, 202, 76, 36, 135, 191, 24, 62, 34, 240, 81, 236, 97, 23, 22, 94, 175, 211, 73, 166, 54, 67, 244, 71, 145, 223, 51, 147, 33, 59, 121, 183, 151, 133, 16, 181, 186, 60, 182, 112, 208, 6, 161, 250, 129, 130, 131, 126, 127, 128, 150, 115, 190, 86, 155, 158, 149, 217, 247, 2, 185, 164, 222, 106, 50, 109, 216, 138, 132, 114, 42, 20, 159, 136, 249, 220, 137, 154, 251, 124, 46, 195, 143, 184, 101, 72, 38, 200, 18, 74, 206, 231, 210, 98, 12, 224, 31, 239, 17, 117, 120, 113, 165, 142, 118, 61, 189, 188, 134, 87, 11, 40, 47, 163, 218, 212, 228, 15, 169, 39, 83, 4, 27, 252, 172, 230, 122, 7, 174, 99, 197, 219, 226, 234, 148, 139, 196, 213, 157, 248, 144, 107, 177, 13, 214, 235, 198, 14, 207, 173, 8, 78, 215, 227, 93, 80, 30, 179, 91, 35, 56, 52, 104, 70, 3, 140, 221, 156, 125, 160, 205, 26, 65, 28][sum(x<<i for i, x in enumerate(args))]&(1<<j) else 0 for j in range(8)], 8, rs=29, guided=False); assert False


def lut2_min(n, numluts, lutlayers=1, f=None, map_strategy='xag',
             switch_xag_ands=0, mux='binary', use_counter=False,
             use_multixor=True, enforce_selector_range=True,
             init_lutvars=None, require_all_xag_ands=True,
             free_init_lutvars=True, include_const_regs=False,
             const_reg_values=None,
             switch_xag_disjoint_fanins=False,
             switch_xag_no_subset_fanins=False,
             switch_xag_subset_constraints=False,
             order_address_ports=False,
             canonical_output_lut=False,
             output_layer='any',
             print_formulae=True, solver='auto',
             pysat_solver='glucose421', max_xor_cnf_width=4,
             pycryptosat_threads=1,
             minterms=None, max_clauses=None, max_vars=None,
             max_xorclauses=None, pycryptosat_time_limit=None,
             pycryptosat_confl_limit=None):
  if f is None:
    raise ValueError('lut2_min now expects an explicit target function f')
  if map_strategy not in ('xag', 'xor', 'direct'):
    raise ValueError("map_strategy must be 'xag', 'xor', or 'direct'")
  if map_strategy == 'xor' and switch_xag_ands != 0:
    raise ValueError('map_strategy="xor" requires switch_xag_ands=0')
  if mux not in ('binary', 'onehot'):
    raise ValueError("mux must be 'binary' or 'onehot'")
  if output_layer not in ('any', 'final'):
    raise ValueError("output_layer must be 'any' or 'final'")
  def lut2func(a, b, c, d, e, f): return any_([all_([not_(a), not_(b), c]), all_([not_(a), b, d]), all_([a, not_(b), e]), all_([a, b, f])])
  def binarymux(sel, vals):
    return any_(and_(v, all_(x if i & (1<<j) else not_(x) for j, x in enumerate(sel))) for i, v in enumerate(vals))
  def onehotmux(sel, vals):
    return any_(and_(s, v) for s, v in zip(sel, vals))
  init_lutvars, init_lutvars_mode = normalize_init_lutvars(
    init_lutvars, numluts, free_init_lutvars)
  if canonical_output_lut and init_lutvars_mode == 'alternating' and numluts > 1:
    raise ValueError('canonical_output_lut requires symmetric LUT init state')
  counterbits = (lutlayers-1).bit_length() if use_counter else 0
  const_reg_values = normalize_const_reg_values(
    include_const_regs, const_reg_values)
  include_const_regs = len(const_reg_values) != 0
  actual_num_regs = n + counterbits + len(const_reg_values) + numluts
  num_regs = actual_num_regs
  logregs = max(1, (num_regs-1).bit_length())
  switch_outputs = numluts * 6 * (logregs if mux == 'binary' else num_regs)
  ports_per_layer = numluts * 6
  xag_Ar, xag_s, xag_sout = [], None, None
  if map_strategy == 'xag':
    xag_Ar, xag_s, xag_sout = construct_xag(
      num_regs, switch_outputs, switch_xag_ands, prefix='sw',
      use_multixor=use_multixor, require_all_inputs=False,
      require_all_gates=require_all_xag_ands,
      require_nonempty_fanins=True, require_nonempty_outputs=False,
      order_fanins=True,
      disjoint_fanins=switch_xag_disjoint_fanins,
      no_subset_fanins=switch_xag_no_subset_fanins,
      subset_constraints=switch_xag_subset_constraints)
  elif map_strategy == 'xor':
    xag_s = [[], []]
    xag_sout = construct_xor_outputs(num_regs, switch_outputs, prefix='sw')
  else:
    mapsets = [[[[make_sym(f'm_{i}_{j}_{k}_{l}') for l in range(1<<n)]
                 for k in range(logregs)] for j in range(6)]
               for i in range(numluts)]
  symmetry_constraints = []
  if order_address_ports and map_strategy in ('xag', 'xor'):
    symmetry_constraints.extend(lut2_address_port_order_constraints(
      xag_sout, num_regs, numluts, mux, logregs))
  def switch_slice(outputs, i, j):
    width = logregs if mux == 'binary' else num_regs
    base = (i * 6 + j) * width
    return outputs[base:base+width]
  input_points = list(itertools.product((False, True), repeat=n)) if minterms is None else [tuple(bool(z) for z in x) for x in minterms]
  checksols, rangeconds = [], []
  for l, x in enumerate(input_points):
    lutlayer = list(init_lutvars)
    alllayers = []
    for ll in range(lutlayers):
      regs = (list(x) + integer_to_bits(ll, counterbits) +
              lutlayer + const_reg_values)
      if map_strategy in ('xag', 'xor'):
        swouts, _ = eval_xag(regs, xag_s, xag_sout, use_multixor=use_multixor)
      mapping = []
      for i in range(numluts):
        ports = []
        for j in range(6):
          if map_strategy in ('xag', 'xor'):
            sel = switch_slice(swouts, i, j)
          else:
            sel = [binarymux(list(x), mapsets[i][j][k]) for k in range(logregs)]
          if mux == 'binary':
            if enforce_selector_range and num_regs != (1 << logregs):
              rangeconds.append(lt_cnf(sel, integer_to_bits(num_regs, logregs)))
            ports.append(binarymux(sel, regs))
          else:
            rangeconds.append(any_(sel))
            rangeconds.extend(nand(sel[a], sel[b]) for b in range(len(sel)) for a in range(b))
            ports.append(onehotmux(sel, regs))
        mapping.append(ports)
      lutlayer = [lut2func(*mapping[i]) for i in range(numluts)]
      alllayers.extend(lutlayer)
    checksols.append(binary_apply_one(equal_, alllayers, bool(f(*x))))
  layersols = [all_(z) for z in zip(*checksols)]
  checkvars = [make_sym(f'c_{i}') for i in range(len(layersols))]
  allowed_outputs = (
    range(numluts * (lutlayers - 1), numluts * lutlayers)
    if output_layer == 'final' else
    range(len(layersols)))
  if canonical_output_lut and numluts > 1:
    allowed_outputs = [idx for idx in allowed_outputs if idx % numluts == 0]
  allowed_outputs = tuple(allowed_outputs)
  hassolution = all_([any_(layersols[i] for i in allowed_outputs),
                      *binary_apply(equal_, checkvars, layersols),
                      *rangeconds, *xag_Ar, *symmetry_constraints])
  hassolution = multi_input_reduce(hassolution)
  if hassolution is False:
    return None
  cnf, varmap, submap, formmaps = wff_to_cnf(hassolution)
  xorclauses = extract_xorclauses(submap, varmap)
  num_vars = max(abs(x) for clause in cnf for x in clause)
  stats = {'n': n, 'numluts': numluts, 'lutlayers': lutlayers,
           'switch_xag_ands': switch_xag_ands, 'strategy': map_strategy,
           'switch_xag_disjoint_fanins': switch_xag_disjoint_fanins,
           'switch_xag_no_subset_fanins': switch_xag_no_subset_fanins,
           'switch_xag_subset_constraints': switch_xag_subset_constraints,
           'order_address_ports': order_address_ports,
           'canonical_output_lut': canonical_output_lut,
           'use_counter': use_counter,
           'output_layer': output_layer,
           'free_init_lutvars': free_init_lutvars,
           'include_const_regs': include_const_regs,
           'mux': mux, 'minterms': len(input_points),
           'actual_num_regs': actual_num_regs,
           'logregs': logregs,
           'switch_outputs_per_eval': switch_outputs,
           'ports_per_layer': ports_per_layer,
           'port_evaluations': len(input_points) * lutlayers * ports_per_layer,
           'selector_bit_evaluations': len(input_points) * lutlayers * switch_outputs,
           'range_constraints': (
             len(input_points) * lutlayers * ports_per_layer
             if mux == 'binary' and enforce_selector_range and num_regs != (1 << logregs)
             else 0),
           'binary_address_codes': (1 << logregs) if mux == 'binary' else None,
           'binary_unused_address_codes': (
             (1 << logregs) - num_regs if mux == 'binary' else None),
           'binary_register_order_bias': (
             'binary selector codes are assigned to the fixed register order: '
             'inputs, counter bits, LUT state, then constants'
             if mux == 'binary' else None),
           'clauses': len(cnf),
           'xorclauses': len(xorclauses), 'vars': num_vars}
  print('lut2_min', {'n': n, 'numluts': numluts, 'lutlayers': lutlayers,
                     'switch_xag_ands': switch_xag_ands, 'strategy': map_strategy,
                     'mux': mux, 'minterms': len(input_points),
                     'port_evaluations': stats['port_evaluations'],
                     'selector_bit_evaluations': stats['selector_bit_evaluations'],
                     'clauses': len(cnf), 'xorclauses': len(xorclauses),
                     'vars': num_vars}, flush=True)
  if ((max_clauses is not None and len(cnf) > max_clauses) or
      (max_vars is not None and num_vars > max_vars) or
      (max_xorclauses is not None and len(xorclauses) > max_xorclauses)):
    print('lut2_min budget exceeded', stats, flush=True)
    return None
  sat, sol = solve_cnf(cnf, xorclauses=xorclauses, solver=solver,
                       pysat_solver=pysat_solver,
                       max_xor_cnf_width=max_xor_cnf_width,
                       pycryptosat_threads=pycryptosat_threads,
                       pycryptosat_time_limit=pycryptosat_time_limit,
                       pycryptosat_confl_limit=pycryptosat_confl_limit)
  if not sat: return None
  if map_strategy in ('xag', 'xor'):
    sol = complete_xag_solution_vars(sol, varmap, xag_s, xag_sout)
  raw_solloc = [sol[varmap[c[0]]] for c in checkvars]
  solloc = [ok and idx in allowed_outputs for idx, ok in enumerate(raw_solloc)]
  neededlayers = min(i+1 for i in range(lutlayers) for j in range(numluts) if solloc[i*numluts+j])
  solved_init_lutvars = [
    bool(sol[varmap[x[0]]]) if isinstance(x, list) and x[0] in varmap else bool(x)
    for x in init_lutvars
  ]
  result = {
    'n': n,
    'numluts': numluts,
    'outputs': solloc[:numluts*neededlayers],
    'neededlayers': neededlayers,
    'actual_num_regs': actual_num_regs,
    'num_regs': num_regs,
    'max_selector_index': num_regs - 1,
    'counterbits': counterbits,
    'use_counter': use_counter,
    'output_layer': output_layer,
    'allowed_outputs': allowed_outputs,
    'free_init_lutvars': free_init_lutvars,
    'init_lutvars_mode': init_lutvars_mode,
    'include_const_regs': include_const_regs,
    'const_reg_values': tuple(bool(x) for x in const_reg_values),
    'register_roles': lut2_register_roles(
      n, counterbits, numluts, const_reg_values),
    'register_summary': lut2_register_summary(
      n, counterbits, numluts, const_reg_values),
    'logregs': logregs,
    'init_lutvars': solved_init_lutvars,
    'mux': mux,
    'map_strategy': map_strategy,
    'minterms': tuple(input_points),
    'cnf_stats': stats,
  }
  if map_strategy in ('xag', 'xor'):
    result['switch_xag_ands'] = switch_xag_ands
    result['switch_xag_disjoint_fanins'] = switch_xag_disjoint_fanins
    result['switch_xag_no_subset_fanins'] = switch_xag_no_subset_fanins
    result['switch_xag_subset_constraints'] = switch_xag_subset_constraints
    result['order_address_ports'] = order_address_ports
    result['canonical_output_lut'] = canonical_output_lut
    result['switch_xag_gate_inputs'] = xag_gate_input_count(sol, varmap, xag_s, num_regs)
    result['switch_xag_used_gates'] = xag_used_gate_indices(sol, varmap, xag_s, xag_sout, num_regs)
    result['switch_xag_used_ands'] = len(result['switch_xag_used_gates'])
    result['switch_gate_supports'], result['switch_output_supports'] = xag_solution_supports(sol, varmap, xag_s, xag_sout, num_regs)
    result['switch_outputs'] = [(i, j, k) for i in range(numluts) for j in range(6)
                                for k in range(logregs if mux == 'binary' else num_regs)]
    result['switch_formulae'] = format_xag_solution(sol, varmap, xag_s, xag_sout,
                                                    input_prefix='r', output_prefix='sw')
    if print_formulae:
      print('switch XAG:' if map_strategy == 'xag' else 'switch XOR:')
      for line in result['switch_formulae']:
        print(line)
      print('outputs:', [idx for idx, ok in enumerate(result['outputs']) if ok])
  else:
    result['lutvals'] = [[[[f'{l}' for l in range(1<<n)
                            if mapsets[i][j][k][l][0] in varmap and sol[varmap[mapsets[i][j][k][l][0]]]]
                           for k in range(logregs)] for j in range(6)] for i in range(numluts)]
  return result

def lut2_result_minterm_ints(result):
  return [bits_to_integer(bits) for bits in result.get('minterms', ())]

def lut2_result_switch_equation_rows(result):
  if result.get('map_strategy') not in ('xag', 'xor'):
    return []
  gate_count = result.get('switch_xag_ands', 0)
  formulae = list(result.get('switch_formulae', ()))
  output_formulae = formulae[gate_count:]
  rows = []
  for idx, equation in enumerate(output_formulae):
    lut, port, bit = result['switch_outputs'][idx]
    rows.append({
      'index': idx,
      'lut': lut,
      'port': port,
      'selector_bit': bit,
      'equation': equation,
    })
  return rows

def lut2_mux_model_notes(result):
  mux = result.get('mux')
  numluts = result.get('numluts', 0)
  neededlayers = result.get('neededlayers', 0)
  ports = numluts * 6
  if mux == 'binary':
    return {
      'hidden_decoder': True,
      'decoder_and_cost_counted_in_switch_xag_ands': False,
      'selector_bits_per_port': result.get('logregs'),
      'addressable_regs': result.get('num_regs'),
      'ports_per_round': ports,
      'port_evaluations': ports * neededlayers,
      'note': (
        'binary mux mode gives each port a free address decoder; '
        'switch_xag_ands only counts the address-bit XAG, not the '
        'decoder/mux nonlinearities'),
    }
  if mux == 'onehot':
    return {
      'hidden_decoder': False,
      'decoder_and_cost_counted_in_switch_xag_ands': True,
      'selector_bits_per_port': result.get('num_regs'),
      'addressable_regs': result.get('num_regs'),
      'ports_per_round': ports,
      'port_evaluations': ports * neededlayers,
      'note': (
        'onehot mux mode exposes selector rails directly; exactly-one '
        'constraints are part of the SAT model and decoder structure is '
        'not hidden inside the mux'),
    }
  return {}

def lut2_result_artifact(result):
  selected_outputs = [
    {'index': idx, 'value': bool(value)}
    for idx, value in enumerate(result.get('outputs', ())) if value
  ]
  return {
    'n': result['n'],
    'numluts': result['numluts'],
    'neededlayers': result['neededlayers'],
    'map_strategy': result['map_strategy'],
    'mux': result['mux'],
    'actual_num_regs': result['actual_num_regs'],
    'num_regs': result['num_regs'],
    'max_selector_index': result.get('max_selector_index', result['num_regs'] - 1),
    'counterbits': result['counterbits'],
    'use_counter': result.get('use_counter', result.get('counterbits', 0) != 0),
    'output_layer': result.get('output_layer', 'any'),
    'allowed_outputs': list(result.get('allowed_outputs', ())),
    'free_init_lutvars': result.get('free_init_lutvars'),
    'init_lutvars_mode': result.get('init_lutvars_mode'),
    'include_const_regs': result.get('include_const_regs'),
    'const_reg_values': list(result.get('const_reg_values', ())),
    'register_roles': result.get('register_roles', ()),
    'register_summary': result.get('register_summary', {}),
    'mux_model_notes': lut2_mux_model_notes(result),
    'logregs': result['logregs'],
    'init_lutvars': [bool(x) for x in result['init_lutvars']],
    'selected_outputs': selected_outputs,
    'minterms': lut2_result_minterm_ints(result),
    'cnf_stats': result.get('cnf_stats', {}),
    'switch_xag_ands': result.get('switch_xag_ands'),
    'switch_xag_used_ands': result.get('switch_xag_used_ands'),
    'switch_xag_gate_inputs': result.get('switch_xag_gate_inputs'),
    'switch_xag_used_gates': list(result.get('switch_xag_used_gates', ())),
    'switch_xag_disjoint_fanins': result.get('switch_xag_disjoint_fanins'),
    'switch_xag_no_subset_fanins': result.get('switch_xag_no_subset_fanins'),
    'switch_xag_subset_constraints': result.get('switch_xag_subset_constraints'),
    'order_address_ports': result.get('order_address_ports'),
    'canonical_output_lut': result.get('canonical_output_lut'),
    'switch_gate_supports': [
      [list(side) for side in gate]
      for gate in result.get('switch_gate_supports', ())
    ],
    'switch_output_supports': [
      list(out) for out in result.get('switch_output_supports', ())
    ],
    'switch_formulae': list(result.get('switch_formulae', ())),
    'switch_equations': lut2_result_switch_equation_rows(result),
  }

def lut2_min_auto(n, f, max_luts=None, max_layers=None, max_switch_xag_ands=None,
                  map_strategy='xag', **kwargs):
  max_luts = n if max_luts is None else max_luts
  max_layers = n if max_layers is None else max_layers
  max_switch_xag_ands = n if max_switch_xag_ands is None else max_switch_xag_ands
  for numluts in range(1, max_luts+1):
    for lutlayers in range(1, max_layers+1):
      and_range = range(0, max_switch_xag_ands+1) if map_strategy == 'xag' else (0,)
      for switch_xag_ands in and_range:
        print(numluts, lutlayers, switch_xag_ands)
        res = lut2_min(n, numluts, lutlayers=lutlayers, f=f,
                       map_strategy=map_strategy,
                       switch_xag_ands=switch_xag_ands, **kwargs)
        if not res is None: return numluts, lutlayers, switch_xag_ands, res

def primality_func(nbits):
  primes = set(sieve_of_atkin((1 << nbits) - 1))
  return lambda *bits: bits_to_integer(bits) in primes

def int_minterm(i, nbits):
  return tuple(((i >> bit) & 1) != 0 for bit in range(nbits))

def bit_reverse_int(value, nbits):
  out = 0
  for bit in range(nbits):
    out = (out << 1) | ((value >> bit) & 1)
  return out

def gray_int(value):
  return value ^ (value >> 1)

def minterm_order_ints(nbits, strategy='bit-reversal'):
  size = 1 << nbits
  if strategy in ('numeric', 'integer'):
    return list(range(size))
  if strategy in ('bit-reversal', 'bit_reversal', 'product'):
    return [bit_reverse_int(i, nbits) for i in range(size)]
  if strategy in ('gray', 'gray-code', 'gray_code'):
    return [gray_int(i) for i in range(size)]
  if strategy in ('bit-reversed-gray', 'bit_reversed_gray'):
    return [bit_reverse_int(gray_int(i), nbits) for i in range(size)]
  raise ValueError("unknown minterm order strategy: %r" % (strategy,))

def ordered_minterms(nbits, strategy='bit-reversal', limit=None):
  ints = minterm_order_ints(nbits, strategy)
  if limit is not None:
    ints = ints[:limit]
  return [int_minterm(i, nbits) for i in ints]

def primality_initial_minterms(nbits):
  limit = (1 << nbits) - 1
  primes = set(sieve_of_atkin(limit))
  seeds = {0, 1, limit, max(0, limit - 1), 2, 3, 4, 5, 6, 7}
  seeds.update(p for p in sorted(primes)[:8])
  seeds.update(p for p in sorted(primes)[-8:])
  seeds.update(q for p in sorted(primes)[:8] for q in (p * p, p * p + p)
               if q <= limit)
  seeds.update(1 << k for k in range(nbits))
  seeds.update((1 << k) - 1 for k in range(1, nbits + 1))
  return [int_minterm(i, nbits) for i in sorted(seeds) if 0 <= i <= limit]

def lut2_prime_min(nbits, max_luts=None, max_layers=None, max_switch_xag_ands=None, **kwargs):
  return lut2_min_auto(nbits, primality_func(nbits), max_luts=max_luts,
                       max_layers=max_layers,
                       max_switch_xag_ands=max_switch_xag_ands, **kwargs)

LUT2_PRIME_SOLUTION_KWARGS = {
  nbits: {
    'numluts': 1,
    'lutlayers': 1,
    'switch_xag_ands': 0,
    'mux': 'binary',
    'include_const_regs': True,
    'free_init_lutvars': True,
  }
  for nbits in range(1, 7)
}

def lut2_prime_known_solution(nbits, **kwargs):
  if nbits not in LUT2_PRIME_SOLUTION_KWARGS:
    raise KeyError(
      f'no LUT2 primality solution kwargs recorded for n={nbits}')
  solution_kwargs = LUT2_PRIME_SOLUTION_KWARGS[nbits]
  call_kwargs = dict(solution_kwargs)
  call_kwargs.update(kwargs)
  call_kwargs.setdefault('print_formulae', False)
  return lut2_min(nbits, f=primality_func(nbits), **call_kwargs)

def _lut2_incremental_model(n, f, numluts, lutlayers=1, switch_xag_ands=0,
                            map_strategy='xag', mux='binary',
                            use_counter=False, use_multixor=True,
                            enforce_selector_range=True, init_lutvars=None,
                            require_all_xag_ands=True,
                            free_init_lutvars=True, include_const_regs=False,
                            const_reg_values=None,
                            switch_xag_disjoint_fanins=False,
                            switch_xag_no_subset_fanins=False,
                            switch_xag_subset_constraints=False,
                            order_address_ports=False,
                            canonical_output_lut=False,
                            output_layer='any', print_formulae=True):
  if map_strategy not in ('xag', 'xor'):
    raise ValueError('incremental LUT2 CEGAR currently requires map_strategy="xag" or "xor"')
  if map_strategy == 'xor' and switch_xag_ands != 0:
    raise ValueError('map_strategy="xor" requires switch_xag_ands=0')
  if mux not in ('binary', 'onehot'):
    raise ValueError("mux must be 'binary' or 'onehot'")
  if output_layer not in ('any', 'final'):
    raise ValueError("output_layer must be 'any' or 'final'")
  def lut2func(a, b, c, d, e, f): return any_([all_([not_(a), not_(b), c]), all_([not_(a), b, d]), all_([a, not_(b), e]), all_([a, b, f])])
  def binarymux(sel, vals):
    return any_(and_(v, all_(x if i & (1<<j) else not_(x) for j, x in enumerate(sel))) for i, v in enumerate(vals))
  def onehotmux(sel, vals):
    return any_(and_(s, v) for s, v in zip(sel, vals))
  init_lutvars, init_lutvars_mode = normalize_init_lutvars(
    init_lutvars, numluts, free_init_lutvars)
  if canonical_output_lut and init_lutvars_mode == 'alternating' and numluts > 1:
    raise ValueError('canonical_output_lut requires symmetric LUT init state')
  counterbits = (lutlayers-1).bit_length() if use_counter else 0
  const_reg_values = normalize_const_reg_values(
    include_const_regs, const_reg_values)
  include_const_regs = len(const_reg_values) != 0
  actual_num_regs = n + counterbits + len(const_reg_values) + numluts
  num_regs = actual_num_regs
  logregs = max(1, (num_regs-1).bit_length())
  switch_outputs = numluts * 6 * (logregs if mux == 'binary' else num_regs)
  ports_per_layer = numluts * 6
  if map_strategy == 'xag':
    xag_Ar, xag_s, xag_sout = construct_xag(
      num_regs, switch_outputs, switch_xag_ands, prefix='sw',
      use_multixor=use_multixor, require_all_inputs=False,
      require_all_gates=require_all_xag_ands,
      require_nonempty_fanins=True, require_nonempty_outputs=False,
      order_fanins=True, disjoint_fanins=switch_xag_disjoint_fanins,
      no_subset_fanins=switch_xag_no_subset_fanins,
      subset_constraints=switch_xag_subset_constraints)
  else:
    xag_Ar = []
    xag_s = [[], []]
    xag_sout = construct_xor_outputs(num_regs, switch_outputs, prefix='sw')
  symmetry_constraints = []
  if order_address_ports:
    symmetry_constraints.extend(lut2_address_port_order_constraints(
      xag_sout, num_regs, numluts, mux, logregs))
  checkvars = [make_sym(f'c_{i}') for i in range(numluts * lutlayers)]
  allowed_outputs = (
    range(numluts * (lutlayers - 1), numluts * lutlayers)
    if output_layer == 'final' else
    range(numluts * lutlayers))
  if canonical_output_lut and numluts > 1:
    allowed_outputs = [idx for idx in allowed_outputs if idx % numluts == 0]
  allowed_outputs = tuple(allowed_outputs)
  base_formula = multi_input_reduce(all_([
    any_(checkvars[i] for i in allowed_outputs),
    *xag_Ar,
    *symmetry_constraints]))
  base_formula = all_([
    base_formula,
    or_(checkvars[allowed_outputs[0]], not_(checkvars[allowed_outputs[0]]))])
  base_cnf, varmap, submap, _ = wff_to_cnf_safe(base_formula)
  base_xorclauses = extract_xorclauses(submap, varmap)
  known_symbols = set()
  for group in (init_lutvars, checkvars):
    for sym in group:
      if isinstance(sym, list):
        known_symbols.add(sym[0])
  for c in range(2):
    for gate in xag_s[c]:
      for sym in gate:
        known_symbols.add(sym[0])
  for out in xag_sout:
    for sym in out:
      known_symbols.add(sym[0])

  def switch_slice(outputs, i, j):
    width = logregs if mux == 'binary' else num_regs
    base = (i * 6 + j) * width
    return outputs[base:base+width]

  def minterm_formula(bits):
    lutlayer = list(init_lutvars)
    alllayers, rangeconds = [], []
    for ll in range(lutlayers):
      regs = (list(bits) + integer_to_bits(ll, counterbits) +
              lutlayer + const_reg_values)
      swouts, _ = eval_xag(regs, xag_s, xag_sout, use_multixor=use_multixor)
      mapping = []
      for i in range(numluts):
        ports = []
        for j in range(6):
          sel = switch_slice(swouts, i, j)
          if mux == 'binary':
            if enforce_selector_range and num_regs != (1 << logregs):
              rangeconds.append(lt_cnf(sel, integer_to_bits(num_regs, logregs)))
            ports.append(binarymux(sel, regs))
          else:
            rangeconds.append(any_(sel))
            rangeconds.extend(nand(sel[a], sel[b]) for b in range(len(sel)) for a in range(b))
            ports.append(onehotmux(sel, regs))
        mapping.append(ports)
      lutlayer = [lut2func(*mapping[i]) for i in range(numluts)]
      alllayers.extend(lutlayer)
    expected = bool(f(*bits))
    output_checks = [
      implies(checkvars[i], equal_(alllayers[i], expected))
      for i in allowed_outputs]
    return multi_input_reduce(all_([*rangeconds, *output_checks]))

  return {
    'n': n, 'f': f, 'numluts': numluts, 'lutlayers': lutlayers,
    'switch_xag_ands': switch_xag_ands, 'map_strategy': map_strategy,
    'mux': mux, 'use_counter': use_counter, 'use_multixor': use_multixor,
    'enforce_selector_range': enforce_selector_range,
    'init_lutvars': init_lutvars, 'require_all_xag_ands': require_all_xag_ands,
    'free_init_lutvars': free_init_lutvars,
    'init_lutvars_mode': init_lutvars_mode,
    'include_const_regs': include_const_regs,
    'switch_xag_disjoint_fanins': switch_xag_disjoint_fanins,
    'switch_xag_no_subset_fanins': switch_xag_no_subset_fanins,
    'switch_xag_subset_constraints': switch_xag_subset_constraints,
    'order_address_ports': order_address_ports,
    'canonical_output_lut': canonical_output_lut,
    'output_layer': output_layer, 'print_formulae': print_formulae,
    'counterbits': counterbits, 'const_reg_values': const_reg_values,
    'actual_num_regs': actual_num_regs, 'num_regs': num_regs,
    'logregs': logregs, 'switch_outputs': switch_outputs,
    'ports_per_layer': ports_per_layer, 'xag_s': xag_s,
    'xag_sout': xag_sout, 'checkvars': checkvars,
    'allowed_outputs': allowed_outputs, 'base_cnf': base_cnf,
    'base_xorclauses': base_xorclauses, 'varmap': varmap,
    'next_var': max(varmap.values()) if varmap else 0,
    'known_symbols': known_symbols, 'minterm_formula': minterm_formula,
  }

def _remap_incremental_formula(formula, model):
  local_cnf, local_varmap, local_submap, _ = wff_to_cnf_safe(formula)
  local_xorclauses = extract_xorclauses(local_submap, local_varmap)
  local_names = {idx: name for name, idx in local_varmap.items()}
  global_varmap = model['varmap']
  next_var = model.get('next_var', max(global_varmap.values()) if global_varmap else 0)
  aux_map = {}
  def map_lit(lit):
    nonlocal next_var
    local_idx = abs(lit)
    name = local_names[local_idx]
    if name in model['known_symbols']:
      if name not in global_varmap:
        next_var += 1
        global_varmap[name] = next_var
      mapped = global_varmap[name]
    else:
      if local_idx not in aux_map:
        next_var += 1
        aux_map[local_idx] = next_var
      mapped = aux_map[local_idx]
    return -mapped if lit < 0 else mapped
  cnf = [[map_lit(lit) for lit in clause] for clause in local_cnf]
  xorclauses = [([map_lit(lit) for lit in vars_], ispos)
                for vars_, ispos in local_xorclauses]
  model['next_var'] = next_var
  return cnf, xorclauses

def _lut2_result_from_incremental_solution(model, sol, active_minterms,
                                           clause_count, xorclause_count):
  n = model['n']
  numluts = model['numluts']
  lutlayers = model['lutlayers']
  varmap = model['varmap']
  sol = complete_xag_solution_vars(sol, varmap, model['xag_s'], model['xag_sout'])
  checkvars = model['checkvars']
  allowed_outputs = model['allowed_outputs']
  raw_solloc = [sol[varmap[c[0]]] if c[0] in varmap else False
                for c in checkvars]
  solloc = [ok and idx in allowed_outputs for idx, ok in enumerate(raw_solloc)]
  neededlayers = min(i+1 for i in range(lutlayers) for j in range(numluts)
                     if solloc[i*numluts+j])
  solved_init_lutvars = [
    bool(sol[varmap[x[0]]]) if isinstance(x, list) and x[0] in varmap else bool(x)
    for x in model['init_lutvars']
  ]
  stats = {'n': n, 'numluts': numluts, 'lutlayers': lutlayers,
           'switch_xag_ands': model['switch_xag_ands'],
           'strategy': model['map_strategy'],
           'switch_xag_disjoint_fanins': model['switch_xag_disjoint_fanins'],
           'switch_xag_no_subset_fanins': model['switch_xag_no_subset_fanins'],
           'switch_xag_subset_constraints': model['switch_xag_subset_constraints'],
           'order_address_ports': model['order_address_ports'],
           'canonical_output_lut': model['canonical_output_lut'],
           'use_counter': model['use_counter'],
           'output_layer': model['output_layer'],
           'free_init_lutvars': model['free_init_lutvars'],
           'include_const_regs': model['include_const_regs'],
           'mux': model['mux'], 'minterms': len(active_minterms),
           'incremental_cegar': True,
           'actual_num_regs': model['actual_num_regs'],
           'logregs': model['logregs'],
           'switch_outputs_per_eval': model['switch_outputs'],
           'ports_per_layer': model['ports_per_layer'],
           'port_evaluations': len(active_minterms) * lutlayers * model['ports_per_layer'],
           'selector_bit_evaluations': len(active_minterms) * lutlayers * model['switch_outputs'],
           'range_constraints': (
             len(active_minterms) * lutlayers * model['ports_per_layer']
             if model['mux'] == 'binary' and model['enforce_selector_range'] and
             model['num_regs'] != (1 << model['logregs']) else 0),
           'binary_address_codes': (1 << model['logregs']) if model['mux'] == 'binary' else None,
           'binary_unused_address_codes': (
             (1 << model['logregs']) - model['num_regs'] if model['mux'] == 'binary' else None),
           'clauses': clause_count, 'xorclauses': xorclause_count,
           'vars': max(varmap.values()) if varmap else 0}
  result = {
    'n': n, 'numluts': numluts, 'outputs': solloc[:numluts*neededlayers],
    'neededlayers': neededlayers,
    'actual_num_regs': model['actual_num_regs'],
    'num_regs': model['num_regs'],
    'max_selector_index': model['num_regs'] - 1,
    'counterbits': model['counterbits'],
    'use_counter': model['use_counter'],
    'output_layer': model['output_layer'],
    'allowed_outputs': allowed_outputs,
    'free_init_lutvars': model['free_init_lutvars'],
    'init_lutvars_mode': model['init_lutvars_mode'],
    'include_const_regs': model['include_const_regs'],
    'const_reg_values': tuple(bool(x) for x in model['const_reg_values']),
    'register_roles': lut2_register_roles(
      n, model['counterbits'], numluts, model['const_reg_values']),
    'register_summary': lut2_register_summary(
      n, model['counterbits'], numluts, model['const_reg_values']),
    'logregs': model['logregs'],
    'init_lutvars': solved_init_lutvars,
    'mux': model['mux'],
    'map_strategy': model['map_strategy'],
    'minterms': tuple(active_minterms),
    'cnf_stats': stats,
    'switch_xag_ands': model['switch_xag_ands'],
    'switch_xag_disjoint_fanins': model['switch_xag_disjoint_fanins'],
    'switch_xag_no_subset_fanins': model['switch_xag_no_subset_fanins'],
    'switch_xag_subset_constraints': model['switch_xag_subset_constraints'],
    'order_address_ports': model['order_address_ports'],
    'canonical_output_lut': model['canonical_output_lut'],
  }
  xag_s, xag_sout = model['xag_s'], model['xag_sout']
  result['switch_xag_gate_inputs'] = xag_gate_input_count(
    sol, varmap, xag_s, model['num_regs'])
  result['switch_xag_used_gates'] = xag_used_gate_indices(
    sol, varmap, xag_s, xag_sout, model['num_regs'])
  result['switch_xag_used_ands'] = len(result['switch_xag_used_gates'])
  result['switch_gate_supports'], result['switch_output_supports'] = (
    xag_solution_supports(sol, varmap, xag_s, xag_sout, model['num_regs']))
  result['switch_outputs'] = [
    (i, j, k) for i in range(numluts) for j in range(6)
    for k in range(model['logregs'] if model['mux'] == 'binary' else model['num_regs'])]
  result['switch_formulae'] = format_xag_solution(
    sol, varmap, xag_s, xag_sout, input_prefix='r', output_prefix='sw')
  if model['print_formulae']:
    print('switch XAG:')
    for line in result['switch_formulae']:
      print(line)
    print('outputs:', [idx for idx, ok in enumerate(result['outputs']) if ok])
  return result

def lut2_min_cegar_incremental(n, f, numluts, lutlayers=1, switch_xag_ands=0,
                               initial_minterms=None, max_iterations=64,
                               counterexample_batch=4, max_minterms=None,
                               counterexample_strategy='spread',
                               return_unknown_state=False,
                               progress_callback=None,
                               pycryptosat_threads=1,
                               pycryptosat_time_limit=None,
                               pycryptosat_confl_limit=None,
                               **kwargs):
  from pycryptosat import Solver
  all_minterms = list(itertools.product((False, True), repeat=n))
  if initial_minterms is None:
    initial_minterms = [all_minterms[0], all_minterms[-1]]
    for bits in all_minterms:
      if bool(f(*bits)) != bool(f(*initial_minterms[0])):
        initial_minterms.append(bits)
        break
  minterms = {tuple(bool(z) for z in bits) for bits in initial_minterms}
  model = _lut2_incremental_model(
    n, f, numluts, lutlayers=lutlayers,
    switch_xag_ands=switch_xag_ands, **kwargs)
  solver_kwargs = {'threads': pycryptosat_threads}
  if pycryptosat_time_limit is not None:
    solver_kwargs['time_limit'] = pycryptosat_time_limit
  if pycryptosat_confl_limit is not None:
    solver_kwargs['confl_limit'] = pycryptosat_confl_limit
  pycs = Solver(**solver_kwargs)
  pycs.add_clauses(model['base_cnf'])
  for xorclause, ispos in model['base_xorclauses']:
    pycs.add_xor_clause(xorclause, ispos)
  clause_count = len(model['base_cnf'])
  xorclause_count = len(model['base_xorclauses'])
  added_to_solver = set()
  if progress_callback is not None:
    progress_callback({
      'status': 'start',
      'iteration': 0,
      'minterms': tuple(sorted(minterms, key=bits_to_integer)),
      'numluts': numluts,
      'neededlayers': lutlayers,
      'switch_xag_ands': switch_xag_ands,
    })
  for iteration in range(max_iterations):
    for bits in sorted(minterms - added_to_solver, key=bits_to_integer):
      cnf, xorclauses = _remap_incremental_formula(
        model['minterm_formula'](bits), model)
      pycs.add_clauses(cnf)
      for xorclause, ispos in xorclauses:
        pycs.add_xor_clause(xorclause, ispos)
      clause_count += len(cnf)
      xorclause_count += len(xorclauses)
      added_to_solver.add(bits)
    print('cegar incremental', {'iteration': iteration + 1,
                                'minterms': len(minterms),
                                'clauses': clause_count,
                                'xorclauses': xorclause_count,
                                'vars': max(model['varmap'].values())},
          flush=True)
    sat, sol = pycs.solve()
    if sat is None:
      reason = 'pycryptosat returned UNKNOWN'
      print('cegar unknown', {'iteration': iteration + 1,
                              'minterms': len(minterms),
                              'reason': reason}, flush=True)
      if return_unknown_state:
        return {
          'status': 'unknown',
          'unknown_reason': reason,
          'cegar_iterations': iteration + 1,
          'cegar_minterms': tuple(sorted(minterms, key=bits_to_integer)),
          'numluts': numluts,
          'neededlayers': lutlayers,
          'switch_xag_ands': switch_xag_ands,
        }
      return None
    if not sat:
      return None
    res = _lut2_result_from_incremental_solution(
      model, sol, tuple(sorted(minterms, key=bits_to_integer)),
      clause_count, xorclause_count)
    ok, details = manual_validate_lut2_result(n, f, res, stop_on_error=False)
    if ok:
      res['cegar_iterations'] = iteration + 1
      res['cegar_minterms'] = tuple(sorted(minterms, key=bits_to_integer))
      return res
    candidates = []
    seen_candidates = set()
    for failure in details['failures']:
      bits = tuple(bool(z) for z in failure['bits'])
      if bits not in minterms and bits not in seen_candidates:
        candidates.append(bits)
        seen_candidates.add(bits)
    if counterexample_strategy == 'first':
      selected = candidates[:counterexample_batch]
    elif counterexample_strategy in (
        'numeric', 'integer', 'bit-reversal', 'bit_reversal',
        'gray', 'gray-code', 'gray_code',
        'bit-reversed-gray', 'bit_reversed_gray'):
      rank = {value: rank for rank, value in enumerate(
        minterm_order_ints(n, counterexample_strategy))}
      candidates = sorted(candidates, key=lambda bits: rank[bits_to_integer(bits)])
      selected = candidates[:counterexample_batch]
    elif counterexample_strategy == 'spread':
      selected = []
      if len(candidates) != 0:
        candidates = sorted(candidates, key=bits_to_integer)
        count = min(counterexample_batch, len(candidates))
        for i in range(count):
          idx = 0 if count == 1 else round(i * (len(candidates) - 1) / (count - 1))
          selected.append(candidates[idx])
    else:
      raise ValueError("counterexample_strategy must be 'first' or 'spread'")
    added = 0
    for bits in selected:
      if bits not in minterms:
        minterms.add(bits)
        added += 1
    if progress_callback is not None:
      progress_callback({
        'status': 'progress',
        'iteration': iteration + 1,
        'added': added,
        'selected': tuple(selected),
        'minterms': tuple(sorted(minterms, key=bits_to_integer)),
        'numluts': numluts,
        'neededlayers': lutlayers,
        'switch_xag_ands': switch_xag_ands,
      })
    if max_minterms is not None and len(minterms) > max_minterms:
      return None
    if added == 0:
      raise AssertionError(details['failures'][:1])
  return None

def lut2_min_cegar(n, f, numluts, lutlayers=1, switch_xag_ands=0,
                   initial_minterms=None, max_iterations=64,
                   counterexample_batch=4, max_minterms=None,
                   counterexample_strategy='spread',
                   return_unknown_state=False, progress_callback=None,
                   incremental=True,
                   **kwargs):
  if incremental and kwargs.get('solver', 'pycryptosat') in ('pycryptosat', 'auto'):
    incremental_kwargs = dict(kwargs)
    for unsupported in (
        'solver', 'pysat_solver', 'max_xor_cnf_width', 'max_clauses',
        'max_vars', 'max_xorclauses', 'minterms'):
      incremental_kwargs.pop(unsupported, None)
    return lut2_min_cegar_incremental(
      n, f, numluts, lutlayers=lutlayers,
      switch_xag_ands=switch_xag_ands,
      initial_minterms=initial_minterms,
      max_iterations=max_iterations,
      counterexample_batch=counterexample_batch,
      max_minterms=max_minterms,
      counterexample_strategy=counterexample_strategy,
      return_unknown_state=return_unknown_state,
      progress_callback=progress_callback,
      **incremental_kwargs)
  all_minterms = list(itertools.product((False, True), repeat=n))
  if initial_minterms is None:
    initial_minterms = [all_minterms[0], all_minterms[-1]]
    for bits in all_minterms:
      if bool(f(*bits)) != bool(f(*initial_minterms[0])):
        initial_minterms.append(bits)
        break
  minterms = {tuple(bool(z) for z in bits) for bits in initial_minterms}
  if progress_callback is not None:
    progress_callback({
      'status': 'start',
      'iteration': 0,
      'minterms': tuple(sorted(minterms, key=bits_to_integer)),
      'numluts': numluts,
      'neededlayers': lutlayers,
      'switch_xag_ands': switch_xag_ands,
    })
  for iteration in range(max_iterations):
    try:
      res = lut2_min(n, numluts, lutlayers=lutlayers, f=f,
                     switch_xag_ands=switch_xag_ands,
                     minterms=sorted(minterms, key=bits_to_integer), **kwargs)
    except SolveUnknown as exc:
      print('cegar unknown', {'iteration': iteration + 1,
                              'minterms': len(minterms),
                              'reason': str(exc)}, flush=True)
      if return_unknown_state:
        return {
          'status': 'unknown',
          'unknown_reason': str(exc),
          'cegar_iterations': iteration + 1,
          'cegar_minterms': tuple(sorted(minterms, key=bits_to_integer)),
          'numluts': numluts,
          'neededlayers': lutlayers,
          'switch_xag_ands': switch_xag_ands,
        }
      return None
    if res is None:
      return None
    ok, details = manual_validate_lut2_result(n, f, res, stop_on_error=False)
    if ok:
      res['cegar_iterations'] = iteration + 1
      res['cegar_minterms'] = tuple(sorted(minterms, key=bits_to_integer))
      return res
    candidates = []
    seen_candidates = set()
    for failure in details['failures']:
      bits = tuple(bool(z) for z in failure['bits'])
      if bits not in minterms and bits not in seen_candidates:
        candidates.append(bits)
        seen_candidates.add(bits)
    if counterexample_strategy == 'first':
      selected = candidates[:counterexample_batch]
    elif counterexample_strategy in (
        'numeric', 'integer', 'bit-reversal', 'bit_reversal',
        'gray', 'gray-code', 'gray_code',
        'bit-reversed-gray', 'bit_reversed_gray'):
      rank = {value: rank for rank, value in enumerate(
        minterm_order_ints(n, counterexample_strategy))}
      candidates = sorted(candidates, key=lambda bits: rank[bits_to_integer(bits)])
      selected = candidates[:counterexample_batch]
    elif counterexample_strategy == 'spread':
      selected = []
      if len(candidates) != 0:
        candidates = sorted(candidates, key=bits_to_integer)
        count = min(counterexample_batch, len(candidates))
        for i in range(count):
          idx = 0 if count == 1 else round(i * (len(candidates) - 1) / (count - 1))
          selected.append(candidates[idx])
    else:
      raise ValueError("counterexample_strategy must be 'first' or 'spread'")
    added = 0
    for bits in selected:
      if bits not in minterms:
        minterms.add(bits)
        added += 1
    if progress_callback is not None:
      progress_callback({
        'status': 'progress',
        'iteration': iteration + 1,
        'added': added,
        'selected': tuple(selected),
        'minterms': tuple(sorted(minterms, key=bits_to_integer)),
        'numluts': numluts,
        'neededlayers': lutlayers,
        'switch_xag_ands': switch_xag_ands,
      })
    if max_minterms is not None and len(minterms) > max_minterms:
      return None
    if added == 0:
      raise AssertionError(details['failures'][:1])
  return None

def lut2_prime_min_cegar(nbits, numluts=1, lutlayers=1, switch_xag_ands=0, **kwargs):
  if 'initial_minterms' not in kwargs or kwargs['initial_minterms'] is None:
    kwargs['initial_minterms'] = primality_initial_minterms(nbits)
  return lut2_min_cegar(nbits, primality_func(nbits), numluts,
                        lutlayers=lutlayers,
                        switch_xag_ands=switch_xag_ands, **kwargs)

def lut2_min_auto_cegar(n, f, max_luts=None, max_layers=None,
                        max_switch_xag_ands=None, **kwargs):
  max_luts = n if max_luts is None else max_luts
  max_layers = n if max_layers is None else max_layers
  max_switch_xag_ands = n if max_switch_xag_ands is None else max_switch_xag_ands
  for numluts in range(1, max_luts + 1):
    for lutlayers in range(1, max_layers + 1):
      for switch_xag_ands in range(0, max_switch_xag_ands + 1):
        print('cegar', numluts, lutlayers, switch_xag_ands, flush=True)
        res = lut2_min_cegar(n, f, numluts, lutlayers=lutlayers,
                             switch_xag_ands=switch_xag_ands, **kwargs)
        if res is not None:
          return numluts, lutlayers, switch_xag_ands, res
  return None

def lut2_shape_cost(numluts, lutlayers, switch_xag_ands, mode='time_area'):
  if mode == 'product':
    return lutlayers * numluts * max(1, switch_xag_ands)
  if mode == 'time_area':
    return lutlayers * (numluts + switch_xag_ands)
  if mode == 'lex':
    return (lutlayers, numluts, switch_xag_ands)
  if callable(mode):
    return mode(numluts, lutlayers, switch_xag_ands)
  raise ValueError("mode must be 'time_area', 'product', 'lex', or a callable")

def lut2_search_shapes(max_luts, max_layers, max_switch_xag_ands,
                       cost_mode='time_area', include_zero_and=True):
  shapes = []
  and_start = 0 if include_zero_and else 1
  for numluts in range(1, max_luts + 1):
    for lutlayers in range(1, max_layers + 1):
      for switch_xag_ands in range(and_start, max_switch_xag_ands + 1):
        cost = lut2_shape_cost(numluts, lutlayers, switch_xag_ands, mode=cost_mode)
        shapes.append((cost, lutlayers, numluts, switch_xag_ands))
  return [(numluts, lutlayers, switch_xag_ands, cost)
          for cost, lutlayers, numluts, switch_xag_ands in sorted(shapes)]

def lut2_min_cost_search_cegar(n, f, max_luts, max_layers,
                               max_switch_xag_ands, cost_mode='time_area',
                               include_zero_and=True, **kwargs):
  for numluts, lutlayers, switch_xag_ands, cost in lut2_search_shapes(
      max_luts, max_layers, max_switch_xag_ands,
      cost_mode=cost_mode, include_zero_and=include_zero_and):
    print('cost-cegar', {'cost': cost, 'luts': numluts,
                         'layers': lutlayers, 'ands': switch_xag_ands},
          flush=True)
    res = lut2_min_cegar(n, f, numluts, lutlayers=lutlayers,
                         switch_xag_ands=switch_xag_ands, **kwargs)
    if res is not None:
      res['search_cost'] = cost
      res['search_cost_mode'] = cost_mode
      return numluts, lutlayers, switch_xag_ands, cost, res
  return None

def lut2_prime_min_auto_cegar(nbits, max_luts=None, max_layers=None,
                              max_switch_xag_ands=None, **kwargs):
  if 'initial_minterms' not in kwargs or kwargs['initial_minterms'] is None:
    kwargs['initial_minterms'] = primality_initial_minterms(nbits)
  return lut2_min_auto_cegar(nbits, primality_func(nbits),
                             max_luts=max_luts, max_layers=max_layers,
                             max_switch_xag_ands=max_switch_xag_ands,
                             **kwargs)

def lut2_prime_min_cost_search_cegar(nbits, max_luts, max_layers,
                                     max_switch_xag_ands,
                                     cost_mode='time_area',
                                     include_zero_and=True, **kwargs):
  if 'initial_minterms' not in kwargs or kwargs['initial_minterms'] is None:
    kwargs['initial_minterms'] = primality_initial_minterms(nbits)
  return lut2_min_cost_search_cegar(
    nbits, primality_func(nbits), max_luts, max_layers,
    max_switch_xag_ands, cost_mode=cost_mode,
    include_zero_and=include_zero_and, **kwargs)

def test_lut2_product_xor_manual_validation(**kwargs):
  target = lambda a,b,c,d,e,g: (a & b) ^ (c & d) ^ (e & g)
  search = lut2_min_auto(6, target, **kwargs)
  assert not search is None
  ok, details = manual_validate_lut2_result(6, target, search[3])
  assert ok, details['failures'][:1]
  return search

def test_lut2_prime_min_range(start=3, stop=8, **kwargs):
  results = {}
  for nbits in range(start, stop + 1):
    target = primality_func(nbits)
    search = lut2_prime_min(nbits, **kwargs)
    assert not search is None, nbits
    ok, details = manual_validate_lut2_result(nbits, target, search[3])
    assert ok, (nbits, details['failures'][:1])
    results[nbits] = search
  return results

def test_lut2_prime_known_solutions(**kwargs):
  results = {}
  runtime_kwargs = {'solver': 'pycryptosat', 'pycryptosat_threads': 1}
  runtime_kwargs.update(kwargs)
  for nbits in sorted(LUT2_PRIME_SOLUTION_KWARGS):
    target = primality_func(nbits)
    result = lut2_prime_known_solution(nbits, **runtime_kwargs)
    assert result is not None, nbits
    ok, details = manual_validate_lut2_result(nbits, target, result,
                                              stop_on_error=False)
    assert ok, (nbits, details['failures'][:1])
    results[nbits] = result
  return results

def test_lut2_nary_function_sweep(nbits=4, limit=None, **kwargs):
  def get_nary_func_local(val, n):
    return lambda *args: (val & (1 << bits_to_integer(args[:n]))) != 0
  results = {}
  total = 1 << (1 << nbits)
  for fnnum in range(total if limit is None else min(limit, total)):
    target = get_nary_func_local(fnnum, nbits)
    search = lut2_min_auto(nbits, f=target, **kwargs)
    if search is None:
      continue
    ok, details = manual_validate_lut2_result(nbits, target, search[3])
    assert ok, (fnnum, details['failures'][:1])
    results[fnnum] = search
  return results
