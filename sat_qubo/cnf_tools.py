from .bool_exp import *

import functools
if BOOL_SYS != WFF:
  def implies(a, b): return or_(not_(a), b)
  def cimplies(a, b): return or_(a, not_(b))
  def nimplies(a, b): return and_(a, not_(b))
  def cnimplies(a, b): return and_(not_(a), b)
  def xnor(a, b): return not_(xor(a, b))
  def nand(a, b): return not_(and_(a, b))
  def nor(a, b): return not_(or_(a, b))
def var_to_bits(sym, num):
    #return [BoolExp(BoolExp.VAR, [sym + str(i)]) for i in range(num)]
    return [make_sym(sym + str(i)) for i in range(num)]
def integer_to_bits(n, l=None):
    return [get_true() if (n & (1<<i)) != 0 else get_false() for i in range(n.bit_length() if l is None else l)]
    #return [True if (n & (1<<i)) != 0 else False for i in range(n.bit_length())]
def bits_to_integer(b):
    return sum(int(x)*(1<<i) for i, x in enumerate(b))
def all_(a): return functools.reduce(and_, a)
def any_(a): return functools.reduce(or_, a)
def equal_(a, b): #XNOR=a&b|-a&-b in DNF
    return xnor(a, b) #and_(or_(a, not_(b)), or_(not_(a), b))
def unary_apply(func, a):
    return [func(ai) for ai in a]
def binary_apply(func, a, b):
    return [func(ai, bi) for ai, bi in zip(a, b)]
def binary_apply_one(func, a, b):
    return [func(ai, b) for ai in a]
#assert lt_cnf(integer_to_bits(i, 3), integer_to_bits(j, 3)) == (i < j)
def lt_cnf(val1, val2): #val1 < val2
  f = cnimplies(val1[0], val2[0])
  for x, y in zip(val1[1:], val2[1:]):
    f = or_(cnimplies(x, y), and_(xnor(x, y), f))
  return f
#assert lte_cnf(integer_to_bits(i, 3), integer_to_bits(j, 3)) == (i <= j)
def lte_cnf(val1, val2): #val1 <= val2
  f = implies(val1[0], val2[0])
  for x, y in zip(val1[1:], val2[1:]):
    f = or_(cnimplies(x, y), and_(xnor(x, y), f))
  return f
#assert (knuth_lte_cnf(integer_to_bits(i, 3), integer_to_bits(j, 3)) != False) == (i <= j)
def knuth_lte_cnf(val1, val2, symname='aux'):
  assert len(val1) == len(val2)
  n = len(val1)
  a = [True if i==n-1 else make_sym(f'{symname}_{i}') for i in range(n)]
  return and_(all_(all_([multi_input_reduce(any_([not_(val1[k]), val2[k], not_(a[k])])), multi_input_reduce(any_([not_(val1[k]), a[k-1], not_(a[k])])), multi_input_reduce(any_([val2[k], a[k-1], not_(a[k])]))]) for k in range(n-1,0,-1)), multi_input_reduce(any_([not_(val1[0]), val2[0], not_(a[0])])))
#assert (knuth_lt_cnf(integer_to_bits(i, 3), integer_to_bits(j, 3)) != False) == (i < j)
def knuth_lt_cnf(val1, val2, symname='aux'):
  assert len(val1) == len(val2)
  n = len(val1)
  a = [True if i==n-1 else make_sym(f'{symname}_{i}') for i in range(n)]
  return all_([all_(all_([multi_input_reduce(any_([not_(val1[k]), val2[k], not_(a[k])])), multi_input_reduce(any_([not_(val1[k]), a[k-1], not_(a[k])])), multi_input_reduce(any_([val2[k], a[k-1], not_(a[k])]))]) for k in range(n-1,0,-1)), or_(not_(val1[0]), not_(a[0])), or_(val2[0], not_(a[0]))])

def adder(a, b, cin, issub=False):
    c = cnimplies(a, b) if issub else and_(a, b)
    xab = xor(a, b) #(a & ~b) | (~a & b)
    #xab = or_(c, nimplies(a, b)) if issub else cnimplies(c, nor(a, b))
    #and_(not_(a), b)==cnimplies(a, b)
    if cin is None: return xab, c #half adder
    c2 = cnimplies(xab, cin) if issub else and_(xab, cin)
    return xor(xab, cin), or_(c, c2) #full adder
def addcarry(a, b, issub=False):
    l = max(len(a), len(b))
    c = []
    carry = None
    for i in range(l):
        if i >= len(b):
            s, carry = adder(a[i], get_false(), carry, issub)
        elif i >= len(a):
            s, carry = adder(get_false(), b[i], carry, issub)
        else:
            s, carry = adder(a[i], b[i], carry, issub)
        c.append(s)
    if not carry is None: c.append(carry)
    return c
def gradeschool_mul(p, q):
    pq = []
    for i, qi in enumerate(q):
        pq = addcarry(pq, [get_false()]*i+binary_apply_one(and_, p, qi)) #binary multiplication
    return pq
def multiply_to_cnf(p, q, n):
    pq = gradeschool_mul(p, q)
    return all_(binary_apply(equal_, pq, n)) # + subconds)
def montgomery_bound_cnf(T, N):
  res = addcarry(T, N, issub=True)
  isneg = res[-1] #borrow on high bit indicates comparison < 0 vs >= 0
  return binary_apply(or_, binary_apply_one(and_, T, isneg), binary_apply_one(nimplies, res[:-1], isneg)) #binary_apply_one(and_, res[:-1], not_(isneg))
def montgomery_mul_eff_cnf(T0, T1, B, N):
  x = []
  for i in range(B):
    if i < len(T0): x = addcarry(x, binary_apply_one(and_, T1, T0[i]))[:B]
    x = addcarry(x, binary_apply_one(and_, N, x[0]))[1:B+1]
  return montgomery_bound_cnf(x, N)
def diff_squares_to_cnf(p, q, N):
  B = len(N)
  pmod = montgomery_mul_eff_cnf(p, p, B, N)
  qmod = montgomery_mul_eff_cnf(q, q, B, N)
  return nimplies(and_(any_(pmod), all_(binary_apply(equal_, pmod, qmod))), all_(binary_apply(equal_, p, q)))
#multiple literals handled by using set for clauses
def cleanup_solvedvars(clauses, mp, solvedvars, negvars):
  for x in solvedvars:
    for c in mp[x]: #delete satisfied clauses
      for y in c:
        if y == x: continue
        mp[y].remove(c)
        if len(mp[y]) == 0 and len(mp[-y]) == 0 and not (y in solvedvars or -y in solvedvars): #this is silently deleting a pure literal...
          del mp[y]; del mp[-y]
      clauses.remove(c)
    for c in mp[-x]: #remove -x from clauses
      newc = frozenset(c - negvars)
      clauses.remove(c)
      clauses.add(newc)
      for y in c:
        if y == -x: continue
        mp[y].remove(c)
      for y in newc: mp[y].add(newc)
    del mp[x]
    del mp[-x]  
#unit propogation
def unit_prop(clauses, mp, probe=None): #if a clause=={var} then remove all clauses containing var and delete -var from all clauses containing it
  solvedvars, negvars = set(), set()
  visitstack = {next(iter(c)) for c in clauses if len(c) == 1} if probe is None else probe
  while len(visitstack) != 0:
    v = visitstack.pop()
    solvedvars.add(v)
    negvars.add(-v)
    for c in mp[-v]:
      if len(solvedvars.intersection(c)) != 0: continue
      newc = c - negvars
      if len(newc) == 0: return None #UNSAT
      elif len(newc) == 1: visitstack.add(next(iter(newc)))
  if probe is None: cleanup_solvedvars(clauses, mp, solvedvars, negvars)
  return solvedvars
def failed_literal(clauses, mp):
  solvedvars = set()
  for x in mp:
    if unit_prop(clauses, mp, {x}) is None:
      if x in solvedvars: return None #UNSAT
      solvedvars.add(-x)
  cleanup_solvedvars(clauses, mp, solvedvars, {-x for x in solvedvars})
  return solvedvars
#to not change logical equivalence, treat as a bounded variable elimination
def pure_literal(clauses, mp): #if -var never occurs in clauses, add {var} clause
  elimvars = [m for m in mp if len(mp[m]) != 0 and len(mp[-m]) == 0]
  #preserves SAT or UNSAT but does not preserve unique solutions
  #clause = frozenset((-v,))
  #clauses.add(clause)
  #mp[-v].add(clause)
  for v in elimvars:
    for c in mp[v]:
      clauses.remove(c)
      for x in c:
        if x != v: mp[x].remove(c)
    del mp[v]; del mp[-v]
  return elimvars
def bounded_variable_elimination(clauses, mp, no_bve=set()):
  elimvars = set()
  for m in mp:
    if abs(m) in no_bve: continue
    if len(mp[m]) == 0 or len(mp[-m]) == 0: continue #pure literals are handled as a special case
    #this wont work, nor is it a good idea to handle, since if a unit clause occurs, unit propogation is the proper advantageous method
    if any(len(x) == 1 for x in mp[m]) or any(len(x) == 1 for x in mp[-m]): continue
    #tautologies are not allowed here either
    if len(mp[m]) == 1 or len(mp[m]) <= 4 and len(mp[-m]) <= 4: #guaranteed to produce fewer clauses      
      newclauses = set()
      for c in mp[m]:
        negc = {-z for z in c}
        for x in mp[-m]:
          if len(negc & x) == 1: #must eliminate tautology immediately to continue BVE
            newclauses.add(frozenset((x | c) - {m, -m}))
      #print(m, len(mp[m]), len(mp[-m]), len(newclauses))
      if len(mp[m]) + len(mp[-m]) < len(newclauses): continue
      for c in mp[m]:
        for x in c:
          if x != m: mp[x].remove(c)
        clauses.remove(c)
      for x in mp[-m]:
        clauses.remove(x)
        for z in x:
          if z != -m: mp[z].remove(x)
      for newx in newclauses:
        #if len(newx) == 0: continue
        clauses.add(newx)
        for z in newx:
          mp[z].add(newx)
      mp[m].clear(); mp[-m].clear()
      elimvars.add(m)
  for m in elimvars:
    del mp[m]; del mp[-m]
  return elimvars
#https://stackoverflow.com/questions/14106121/efficient-algorithm-for-finding-all-maximal-subsets
def removesubsets(clauses, mp): #backward subsumption, self-subsuming resolution needs to go here
  import operator, functools
  delclauses = set()
  selfsubsumed = {}
  for clause in clauses:
    sups = set(functools.reduce(operator.and_, (mp[x] for x in clause))) #backward subsumption
    if len(sups) != 1:
      sups.remove(clause)
      delclauses |= sups
      #print("subsumption", clause, sups)
    if len(clause) == 1: continue
    for x in clause:
      sups = set(functools.reduce(operator.and_, (mp[y] for y in clause if x!=y))) #self-subsuming resolution
      for sup in sups:
        if -x in sup:
          if not sup in selfsubsumed: selfsubsumed[sup] = set()
          selfsubsumed[sup].add(-x)
          #print("self subsump", clause, sup, x, selfsubsumed[sup])
  for sup in selfsubsumed:
    if sup in delclauses: continue
    for z in sup: mp[z].remove(sup)
    clauses.remove(sup)
    for x in selfsubsumed[sup]:
      newc = frozenset(sup - {x})
      for z in newc: mp[z].add(newc)
      clauses.add(newc)
      #break #also can just eliminate a single literal and move on, rather than adding extra clauses for all possible
    #print("self subsumption", sup, newc, selfsubsumed[sup])
    #if any(clause.issuperset(c) for c in clauses if not clause is c): #this is n^2 in best case, cannot be used practically speaking
    #  delclauses.append(clause)
  for clause in delclauses:
    clauses.remove(clause)
    for x in clause:
      mp[x].remove(clause)
def tautology(clauses, mp):
  for m in mp:
    if m < 0: continue
    for c in mp[m] & mp[-m]:
      clauses.remove(c)
      for y in c:
        mp[y].remove(c)
  #for m in (m for m in mp if m > 0):
  #  if len(mp[m]) == 0 and len(mp[-m]) == 0:
  #    del mp[m]; del mp[-m]
def getsatmap(clauses):
  mp = dict()
  for clause in clauses:
    for x in clause:
      if not x in mp: mp[x] = set()
      if not -x in mp: mp[-x] = set()
      mp[x].add(clause)
  return mp
def sat_to_tsat_clauses(clauses, parsimonius=True):
  newclauses = []
  #number of new variables and clauses is s where
  #s = sum(len(c) - 3 for c in clauses if len(c) > 3, 0)
  #if we replace every pair of variables for clauses with more than 3 variables
  #x0 or x1 == y === not((x0 or x1) xor y) === not((x0 or x1) and not y or not (x0 or x1) and y)
  #not((x0 or x1) and not y) and not(not (x0 or x1) and y)
  #(not x0 and not x1 or y) and (x0 or x1) or not y
  #(not x0 or y) and (not x1 or y) and (x0 or x1 or not y)
  vs = {abs(y) for x in clauses for y in x}
  nxt = max(vs)+1
  for c in clauses:
    if len(c) == 0: return None
    #elif len(c) == 1: newclauses.append([c[0], c[0], c[0]])
    #elif len(c) == 2: newclauses.append([c[0], c[0], c[1]])
    elif len(c) <= 3: newclauses.append(c)
    else: #transform to conjunction of n-2 clauses
      newclauses.append((c[0], c[1], nxt))
      if parsimonius: newclauses.append((-c[0], -nxt)); newclauses.append((-c[1], -nxt))
      for x in range(len(c)-2-2):
        if parsimonius: newclauses.append((nxt, -nxt-1)); newclauses.append((-c[2+x], -nxt-1))
        newclauses.append((-nxt, c[2+x], nxt+1)); nxt += 1
      newclauses.append((-nxt, c[-2], c[-1])); nxt += 1
  return newclauses #, lambda sat: [x for x in sat if x in vs or -x in vs], lambda sol: check_sat(clauses, sol)
def check_sat(clauses, solution):
  s = frozenset(solution)
  return all(any(c in s for c in clause) for clause in clauses)
LEFTPAREN, RIGHTPAREN, NOTOP, BINARYOP, VARLIT, MARKEROP = 1, 2, 3, 4, 5, 6 #tokens in a well-formed boolean expression
def tokenize(exp): #depth first search of a tree
  S = [(True, exp)] #recursion too slow and deep, so using a stack
  while len(S) != 0:
    isexp, exp = S.pop()
    if not isexp: yield exp
    elif len(exp) == 2:
      yield (NOTOP, exp)
      S.append((True, exp[1]))
    elif len(exp) == 3:
      yield (LEFTPAREN, None) #crucial or NOTOP interference!!!
      S.append((False, (RIGHTPAREN, exp)))
      S.append((True, exp[2]))
      S.append((False, (BINARYOP, exp[1])))
      S.append((True, exp[0]))
    elif len(exp) == 4:
      yield (LEFTPAREN, None) #crucial or NOTOP interference!!!
      S.append((False, (MARKEROP, exp)))
      for x in reversed(exp[3]):
        S.append((True, x))
    else: yield (VARLIT, exp[0])
  """
  if len(exp) == 2:
    yield NOTOP
    yield from tokenize(exp[1])
  elif len(exp) == 3:
    yield LEFTPAREN
    yield from tokenize(exp[0])
    yield exp[1]
    yield from tokenize(exp[2])
    yield RIGHTPAREN
  else: yield exp
  """
def logic_minimizer_to_cnf(exprs): #avoid Tseitin transformation in cases that can be done more efficiently
  from pyeda.inter import espresso_exprs, exprvar, Not, And, Or, Xor, Xnor, Nand, Nor, Implies
  def to_pyeda(exp):
    res = []
    S = [(True, exp, res, [])] #recursion too slow and deep, so using a stack
    while len(S) != 0:
      isexp, exp, par, child = S.pop()
      if not isexp:
        if len(exp) == 2: par.append(Not(child[0]))
        elif len(exp) == 3:
          if exp[1] == AND: par.append(And(child[0], child[1]))
          elif exp[1] == OR: par.append(Or(child[0], child[1]))
          elif exp[1] == XOR: par.append(Xor(child[0], child[1]))
          elif exp[1] == XNOR: par.append(Xnor(child[0], child[1]))
          elif exp[1] == NAND: par.append(Nand(child[0], child[1]))
          elif exp[1] == NOR: par.append(Nor(child[0], child[1]))
          elif exp[1] == IMPLY: par.append(Implies(child[0], child[1]))
          elif exp[1] == NIMPLY: par.append(Not(Implies(child[0], child[1])))
          elif exp[1] == CIMPLY: par.append(Implies(child[1], child[0]))
          elif exp[1] == CNIMPLY: par.append(Not(Implies(child[1], child[0])))
      elif len(exp) == 2:
        l = []
        S.append((False, exp, par, l))
        S.append((True, exp[1], l, []))
      elif len(exp) == 3:
        l = []
        S.append((False, exp, par, l))
        S.append((True, exp[2], l, []))
        S.append((True, exp[0], l, []))
      else: par.append(exprvar(exp[0]))
    return res[0]  
  dnfs = [to_pyeda(not_(exp)).to_dnf() for exp in exprs]
  print(dnfs)
  res = espresso_exprs(*dnfs)
  return [[[-z for z in clause] for clause in pyeda_two_level_to_dnf(x)] for x in res]
def pyeda_two_level_to_dnf(form):
  tup = form.to_ast()
  if tup[0] == 'or':
    assert all(x[0] == 'and' and all(z[0] == 'lit' for z in x[1:]) or x[0] == 'lit' for x in tup[1:])
    return [[z[1] for z in x[1:]] if x[0] == 'and' else [x[1]] for x in tup[1:]]
  elif tup[0] == 'and':
    assert all(x[0] == 'lit' for x in tup[1:])
    return [[x[1] for x in tup[1:]]]
  elif tup[0] == 'lit': return [[tup[1]]]
  #elif tup[0] == 'const': return [] #[True if tup[1] else False]
  else: assert False
from functools import lru_cache
@lru_cache(maxsize=None)
def num_funcs_to_formula(vals, n):
  #print(vals, n, nary_func_to_num(lambda a, b, c, d: a^b^c==d, 4), nary_func_to_num(lambda a, b, c, d: (1-a)^(1-b)^(1-c)==d, 4), nary_func_to_num(lambda a, b, c, d, e: a^b^c^d == e, 5))
  import operator
  from pyeda.inter import espresso_exprs, exprvar
  syms = tuple([exprvar(chr(ord('a')+i)) for i in range(n)])
  #to get cnf, we simply apply NOT before and again after by toggling from val & (1<<i)) != 0 here
  fs = [functools.reduce(operator.or_, (functools.reduce(operator.and_, (syms[n-1-j] if (i & (1<<j)) != 0 else ~syms[n-1-j] for j in range(n))) for i in range(1<<n) if (val & (1<<i)) == 0)) for val in vals]
  simp = espresso_exprs(*(f.to_dnf() for f in fs))
  #assert all(x.inputs == syms for x in simp)
  assert [x.uniqid for x in syms] == list(range(1, n+1))
  return [[[-z for z in clause] for clause in pyeda_two_level_to_dnf(x)] for x in simp] #negate back to CNF
#print(logic_minimizer_to_cnf([xor(xor(and_(make_sym('a'), make_sym('b')), and_(make_sym('c'), make_sym('d'))), and_(make_sym('e'), make_sym('f')))])); assert False
#print(logic_minimizer_to_cnf([and_(*[xnor(x, y) for x, y in zip((make_sym('d'), make_sym('e')), adder(make_sym('a'), make_sym('b'), make_sym('c')))])])); assert False
#http://gauss.ececs.uc.edu/Courses/c626/lectures/BDD/st.pdf
#uses efficient Tseitin transformation to translate directly to 3SAT form for any well-formed formula (WFF) with NOT and any binary operators but no double NOTs!
#ratio of symbols of original formula is maximally 14+3/m<17 where m is number of binary operators 
def wff_to_cnf(exp):
  phi = tokenize(exp)
  s = next(phi, None)
  S, i, L, Lrev = [], 0, [], {}
  varmap = {}
  while not s is None:
    if s[0] == VARLIT and len(S) != 0 and S[-1][0] == NOTOP:
      fixexp = S[-1][1]
      if (s[1],) in Lrev:
        S[-1] = (VARLIT, Lrev[(s[1],)])
      else:
        if not s[1] in varmap: varmap[s[1]] = len(varmap)+1
        S[-1] = (VARLIT, make_sym("x" + str(i))[0]); i += 1
        varmap[S[-1][1]] = len(varmap) + 1
        L.append((S[-1][1], (s[1],))); Lrev[(s[1],)] = S[-1][1]
      fixexp.clear(); fixexp.append(Lrev[(s[1],)])
      s = next(phi, None)
    elif s[0] == RIGHTPAREN:
      fixexp = s[1]
      v, O, w = S[-3:]; del S[-3:]
      v, O, w = v[1], O[1], w[1]
      assert S.pop()[0] == LEFTPAREN #also remove LEFTPAREN
      if (O, v, w) in Lrev:
        s = (VARLIT, Lrev[(O, v, w)])
      else:
        if not O in (ALWAYSFALSE, ALWAYSTRUE):
          if not v in varmap and not O in (ALWAYSRIGHT, ALWAYSNOTRIGHT): varmap[v] = len(varmap)+1
          if not w in varmap and not O in (ALWAYSLEFT, ALWAYSNOTLEFT): varmap[w] = len(varmap)+1
        s = (VARLIT, make_sym("x" + str(i))[0]); i += 1
        varmap[s[1]] = len(varmap)+1
        L.append((s[1], (O, v, w))); Lrev[(O, v, w)] = s[1]
      fixexp.clear(); fixexp.append(Lrev[(O, v, w)])
    elif s[0] == MARKEROP:
      fixexp = s[1]
      inpvars = S[-len(fixexp[3]):]; del S[-len(fixexp[3]):]
      assert S.pop()[0] == LEFTPAREN #also remove LEFTPAREN
      inpvars = [v[1] for v in inpvars]
      formulae = fixexp[2]
      if fixexp[0] in (MULTIAND, MULTIOR, MULTIXOR, MULTIXNOR):
        numoutput = 1 #multi input gate
        h = {} #sometimes multi input couldnt reduce on object reference due to duplications
        for x in inpvars:
          if not x in h: h[x] = 0
          h[x] += 1
        inpvars = [x for x in h] if fixexp[0] in (MULTIAND, MULTIOR) else [x for x in h if h[x]&1]
      elif fixexp[0] == QUBOLOGICMARKER: #qubo logic marker
        coeffs, subfuncs, outfuncs = formulae
        numoutput = len(outfuncs)
      elif fixexp[0] == AFFINEOUTPUTBASIS:
        source_masks, source_constants, equation_basis = formulae
        if not (
          len(source_masks) == len(source_constants) == len(equation_basis)
        ):
          raise ValueError("malformed affine output-basis marker")
        numoutput = len(source_masks)
      else: #heuristic logic minimizer marker
        numoutput = len(formulae)
      if fixexp[0] in (MULTIXOR, MULTIXNOR):
        inpvars = tuple(inpvars)
        lookup_key = (fixexp[0], (tuple(formulae), frozenset(inpvars)))
      else:
        inpvars = tuple(inpvars)
        lookup_key = (fixexp[0], (tuple(formulae), inpvars))
      k = (fixexp[0], (tuple(formulae), inpvars))
      if lookup_key in Lrev:
        s = (VARLIT, Lrev[lookup_key][fixexp[1]])
      else:
        for v in inpvars:
          if not v in varmap: varmap[v]=len(varmap)+1
        formsubst = [(VARLIT, make_sym("x" + str(i+j))[0]) for j in range(numoutput)]; i += numoutput
        s = formsubst[fixexp[1]]
        formsubst = tuple([x[1] for x in formsubst])
        for x in formsubst: varmap[x] = len(varmap)+1
        L.append((formsubst, k))
        Lrev[lookup_key] = formsubst
      fixexp.clear(); fixexp.append(s[1])
    else: S.append(s); s = next(phi, None)
  psi = [[varmap[S.pop()[1]]]]
  formmaps = []
  for x, psiq in L:
    if len(psiq) == 2:
      if psiq[0] in (
        QUBOLOGICMARKER,
        MULTIXOR,
        MULTIXNOR,
        AFFINEOUTPUTBASIS,
      ): continue
      elif psiq[0] == MULTIAND: #z==AND(x0...) a XOR b == (a OR b) and (not a OR not b) not z OR AND(x0...) and z OR not AND(x0...) 
        x, psiq = varmap[x[0]], psiq[1]
        psi.extend([[varmap[z], -x] for z in psiq[1]] + [[-varmap[z] for z in psiq[1]] + [x]])
        continue
      elif psiq[0] == MULTIOR:
        x, psiq = varmap[x[0]], psiq[1]
        psi.extend([[-varmap[z], x] for z in psiq[1]] + [[varmap[z] for z in psiq[1]] + [-x]])
        continue
      psiq = psiq[1]
      #formulae = num_funcs_to_formula([nary_func_to_num(lambda *args: 1-(get_nary_func(z, len(psiq[1]))(*args[:len(psiq[1])]) ^ args[len(psiq[1])+j]), len(psiq[1])+len(x)) for j, z in enumerate(psiq[0])], len(psiq[1])+len(x))
      import operator, functools
      formulae = num_funcs_to_formula(tuple([nary_func_to_num(lambda *args: functools.reduce(operator.and_, (1-(get_nary_func(z, len(psiq[1]))(*args[:len(psiq[1])]) ^ args[len(psiq[1])+j]) for j, z in enumerate(psiq[0]))), len(psiq[1])+len(x))]), len(psiq[1])+len(x))
      formmap = {j+1: varmap[z] for j, z in enumerate(psiq[1] + x)}
      psi.extend([[-formmap[-v] if v < 0 else formmap[v] for v in clause] for formula in formulae for clause in formula])      
      #print(formmap, psiq, x, [[-formmap[-v] if v < 0 else formmap[v] for v in clause] for formula in formulae for clause in formula])
      formmaps.append({varmap[z] for z in psiq[1] + x})
      continue
    x = varmap[x]
    if len(psiq) == 1:
      s = varmap[psiq[0]]
      psi.extend([[x, s], [-x, -s]])
    else:
      op, l, r = psiq
      if not op in (ALWAYSFALSE, ALWAYSTRUE): l, r = varmap[l] if not op in (ALWAYSRIGHT, ALWAYSNOTRIGHT) else None, varmap[r] if not op in (ALWAYSLEFT, ALWAYSNOTLEFT) else None
      if op == ALWAYSFALSE: psi.append([-x])
      elif op == ALWAYSTRUE: psi.append([x])
      elif op == ALWAYSLEFT: psi.extend([[l, -x], [-l, x]])
      elif op == ALWAYSNOTLEFT: psi.extend([[l, x], [-l, -x]])
      elif op == ALWAYSRIGHT: psi.extend([[r, -x], [-r, x]])
      elif op == ALWAYSNOTRIGHT: psi.extend([[r, x], [-r, -x]])
      elif op == AND:     psi.extend([[l, -x], [r, -x], [-l, -r, x]])
      elif op == NAND:    psi.extend([[l, x], [r, x], [-l, -r, -x]])
      elif op == CNIMPLY:  psi.extend([[-l, -x], [r, -x], [l, -r, x]]) #reversed with NIMPLY in paper
      elif op == IMPLY:   psi.extend([[l, x], [-r, x], [-l, r, -x]])
      elif op == NIMPLY: psi.extend([[l, -x], [-r, -x], [-l, r, x]]) #reversed with CNIMPLY in paper
      elif op == CIMPLY:  psi.extend([[-l, x], [r, x], [l, -r, -x]])
      elif op == NOR:     psi.extend([[-l, -x], [-r, -x], [l, r, x]])
      elif op == OR:      psi.extend([[-l, x], [-r, x], [l, r, -x]])
      elif op == XNOR:    psi.extend([[l, -r, -x], [-l, r, -x], [-l, -r, x], [l, r, x]])
      elif op == XOR:     psi.extend([[-l, r, x], [l, -r, x], [l, r, -x], [-l, -r, -x]])
      else: assert False
  return psi, varmap, L, formmaps
def wff_outputs_to_cnf(outputs, values, constrain=True):
  """Encode a list of WFF outputs fixed to Boolean values without wrapper auxiliaries.

  Building ``AND(output == value, ...)`` naively introduces a unary Tseitin
  variable for every false output and one more variable for the aggregate AND.
  Traverse that wrapper to name the underlying circuit outputs, remove only
  the wrapper definitions, and constrain the circuit-output literals directly.
  """
  outputs = [multi_input_reduce(output) for output in outputs]
  values = tuple(bool(value) for value in values)
  if len(outputs) != len(values):
    raise ValueError("outputs and values must have the same length")
  if len(outputs) < 2:
    raise ValueError("at least two fixed outputs are required")

  signed_outputs = [
    output if value else not_(output)
    for output, value in zip(outputs, values)
  ]
  wrapper = multi_input_reduce(all_(signed_outputs))
  cnf, varmap, submap, formmaps = wff_to_cnf(wrapper)

  root_outputs, root_definition = submap[-1]
  if (
    len(root_outputs) != 1
    or len(root_definition) != 2
    or root_definition[0] != MULTIAND
  ):
    raise AssertionError("fixed-output wrapper was not encoded as a multi-input AND")
  root_symbol = root_outputs[0]
  root_inputs = tuple(root_definition[1][1])
  root_var = varmap[root_symbol]

  def remove_clause(clause):
    frozen = frozenset(clause)
    for index, existing in enumerate(cnf):
      if frozenset(existing) == frozen:
        cnf.pop(index)
        return
    raise AssertionError(("missing fixed-output wrapper clause", frozen))

  for input_symbol in root_inputs:
    remove_clause((varmap[input_symbol], -root_var))
  remove_clause(tuple(-varmap[input_symbol] for input_symbol in root_inputs) + (root_var,))
  remove_clause((root_var,))
  submap.pop()

  unary_by_source = {
    definition[0]: (index, output)
    for index, (output, definition) in enumerate(submap)
    if isinstance(output, str) and len(definition) == 1
  }
  remove_submap_indices = []
  for output, value in zip(outputs, values):
    if output is True or output is False:
      if bool(output) != value:
        raise ValueError("fixed outputs are inconsistent")
      continue
    if len(output) != 1:
      raise AssertionError(("circuit output was not reduced to a literal", output))
    source_symbol = output[0]
    if value:
      if source_symbol not in root_inputs:
        raise AssertionError(("positive output missing from wrapper", source_symbol))
    else:
      index, negated_symbol = unary_by_source[source_symbol]
      if negated_symbol not in root_inputs:
        raise AssertionError(("negative output missing from wrapper", source_symbol))
      negated_var, source_var = varmap[negated_symbol], varmap[source_symbol]
      remove_clause((negated_var, source_var))
      remove_clause((-negated_var, -source_var))
      remove_submap_indices.append(index)
    if constrain:
      cnf.append([varmap[source_symbol] if value else -varmap[source_symbol]])

  for index in sorted(remove_submap_indices, reverse=True):
    submap.pop(index)
  if constrain:
    return cnf, varmap, submap, formmaps
  return cnf, varmap, submap, formmaps, tuple(outputs)
def wff_outputs_to_cnf_unconstrained(outputs):
  """Traverse a circuit and expose its existing output literals symbolically.

  A temporary multi-input AND makes all output cones reachable by the Tseitin
  traversal.  Removing that AND's definition and root unit leaves the circuit
  relations intact without adding a duplicate result-variable/equality layer.
  """
  outputs = [multi_input_reduce(output) for output in outputs]
  if len(outputs) < 2:
    raise ValueError("at least two symbolic outputs are required")
  wrapper = multi_input_reduce(all_(outputs))
  cnf, varmap, submap, formmaps = wff_to_cnf(wrapper)

  root_outputs, root_definition = submap[-1]
  if (
    len(root_outputs) != 1
    or len(root_definition) != 2
    or root_definition[0] != MULTIAND
  ):
    raise AssertionError("symbolic-output wrapper was not encoded as a multi-input AND")
  root_symbol = root_outputs[0]
  root_inputs = tuple(root_definition[1][1])
  root_var = varmap[root_symbol]

  def remove_clause(clause):
    frozen = frozenset(clause)
    for index, existing in enumerate(cnf):
      if frozenset(existing) == frozen:
        cnf.pop(index)
        return
    raise AssertionError(("missing symbolic-output wrapper clause", frozen))

  for input_symbol in root_inputs:
    remove_clause((varmap[input_symbol], -root_var))
  remove_clause(tuple(-varmap[input_symbol] for input_symbol in root_inputs) + (root_var,))
  remove_clause((root_var,))
  submap.pop()

  result_bits = []
  for output in outputs:
    if output is True or output is False:
      result_bits.append(output)
      continue
    if len(output) != 1 or output[0] not in root_inputs:
      raise AssertionError(("circuit output was not exposed as a literal", output))
    result_bits.append(output)
  return cnf, varmap, submap, formmaps, tuple(result_bits)
def wff_submap_to_sol(solmap, submap):
  import functools, operator
  for x, psiq in submap:
    if len(psiq) == 2:
      if psiq[0] == QUBOLOGICMARKER:
        psiq = psiq[1]
        coeffs, subfuncs, outfuncs = psiq[0]
        for i, z in enumerate(x):
          if outfuncs[i][0] == SUMFUNC: solmap[z] = sumfunc(*outfuncs[i][1:], *(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == TERNARYSELECTION: solmap[z] = ternaryselection(*(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == MAJORITY: solmap[z] = majority(*(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == XORCIMPLY: solmap[z] = xorcimply(*(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == MUL_GF2_2: solmap[z] = mul_gf2_2_funcs(*outfuncs[i][1:], *(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == MODINV_GF2_4: solmap[z] = modinv_gf2_4_funcs(*outfuncs[i][1:], *(int(solmap[y]) for y in psiq[1]))
          elif outfuncs[i][0] == TRUTHTABLE:
            truth_index = 0
            for input_variable in psiq[1]:
              truth_index = (
                (truth_index << 1) | int(solmap[input_variable])
              )
            solmap[z] = bool((outfuncs[i][1] >> truth_index) & 1)
          else: assert False
      elif psiq[0] == AFFINEOUTPUTBASIS:
        specification, inputs = psiq[1]
        source_masks, source_constants, equation_basis = specification
        if len(x) != len(source_masks):
          raise AssertionError("affine output marker has the wrong arity")
        for index, output in enumerate(x):
          solmap[output] = bool(source_constants[index] ^ (
            sum(
              int(solmap[inputs[position]])
              for position in range(len(inputs))
              if source_masks[index] & (1 << position)
            ) & 1
          ))
      elif psiq[0] == MULTIAND:
        psiq = psiq[1]
        solmap[x[0]] = True if functools.reduce(operator.and_, (int(solmap[y]) for y in psiq[1])) else False
      elif psiq[0] == MULTIOR:
        psiq = psiq[1]
        solmap[x[0]] = True if functools.reduce(operator.or_, (int(solmap[y]) for y in psiq[1])) else False       
      elif psiq[0] == MULTIXOR:
        psiq = psiq[1]
        solmap[x[0]] = True if functools.reduce(operator.xor, (int(solmap[y]) for y in psiq[1])) else False
      elif psiq[0] == MULTIXNOR:
        psiq = psiq[1]
        solmap[x[0]] = False if functools.reduce(operator.xor, (int(solmap[y]) for y in psiq[1])) else True
      else:
        psiq = psiq[1]
        for fn, z in zip(psiq[0], x):
          solmap[z] = True if get_nary_func(fn, len(psiq[1]))(*(int(solmap[y]) for y in psiq[1])) else False
    elif len(psiq) == 1:
      solmap[x] = not solmap[psiq[0]]
    else:
      op, l, r = psiq
      if op == AND: solmap[x] = and_(solmap[l], solmap[r])
      elif op == NAND: solmap[x] = nand(solmap[l], solmap[r])
      elif op == CNIMPLY: solmap[x] = cnimplies(solmap[l], solmap[r])
      elif op == IMPLY: solmap[x] = implies(solmap[l], solmap[r])
      elif op == NIMPLY: solmap[x] = nimplies(solmap[l], solmap[r])
      elif op == CIMPLY: solmap[x] = cimplies(solmap[l], solmap[r])
      elif op == NOR: solmap[x] = nor(solmap[l], solmap[r])
      elif op == OR: solmap[x] = or_(solmap[l], solmap[r])
      elif op == XNOR: solmap[x] = xnor(solmap[l], solmap[r])
      elif op == XOR: solmap[x] = xor(solmap[l], solmap[r])
      else: assert False
  return solmap
def sympy_tseitin_cnf():
  print([num_funcs_to_formula((nary_func_to_num(lambda a, b, c: (1-get_nary_func(i, 2)(a, b) ^ c), 3),), 3) for i in range(16)])
  from sympy import Symbol, false, true
  from sympy.logic.boolalg import to_cnf, And, Or, Not, Xor, Nand, Nor, Xnor, Implies, Xnor, Equivalent
  x, l, r = Symbol('x'), Symbol('l'), Symbol('r')
  print([to_cnf(Equivalent(x, False)), to_cnf(Equivalent(x, True)),
    to_cnf(Equivalent(x, l)), to_cnf(Equivalent(x, Not(l))),
    to_cnf(Equivalent(x, r)), to_cnf(Equivalent(x, Not(r))),
    to_cnf(Equivalent(x, And(l, r))), to_cnf(Equivalent(x, Nand(l, r))),
    to_cnf(Equivalent(x, Not(Implies(l, r)))), to_cnf(Equivalent(x, Implies(l, r))),
    to_cnf(Equivalent(x, Not(Implies(r, l)))), to_cnf(Equivalent(x, Implies(r, l))),
    to_cnf(Equivalent(x, Nor(l, r))), to_cnf(Equivalent(x, Or(l, r))),
    to_cnf(Equivalent(x, Xnor(l, r))), to_cnf(Equivalent(x, Xor(l, r)))])
def eval_wff(exp, varmap):
  res = []
  S = [(True, exp, res, [])] #recursion too slow and deep, so using a stack
  while len(S) != 0:
    isexp, exp, par, child = S.pop()
    if not isexp:
      if len(exp) == 2: par.append(not child[0])
      elif len(exp) == 3:
        if exp[1] == AND: par.append(and_(child[0], child[1]))
        elif exp[1] == OR: par.append(or_(child[0], child[1]))
        elif exp[1] == XOR: par.append(xor(child[0], child[1]))
        elif exp[1] == XNOR: par.append(xnor(child[0], child[1]))
        elif exp[1] == NAND: par.append(nand(child[0], child[1]))
        elif exp[1] == NOR: par.append(nor(child[0], child[1]))
        elif exp[1] == IMPLY: par.append(implies(child[0], child[1]))
        elif exp[1] == NIMPLY: par.append(nimplies(child[0], child[1]))
        elif exp[1] == CIMPLY: par.append(cimplies(child[0], child[1]))
        elif exp[1] == CNIMPLY: par.append(cnimplies(child[0], child[1]))
    elif len(exp) == 2:
      l = []
      S.append((False, exp, par, l))
      S.append((True, exp[1], l, []))
    elif len(exp) == 3:
      l = []
      S.append((False, exp, par, l))
      S.append((True, exp[2], l, []))
      S.append((True, exp[0], l, []))
    else: par.append(varmap[exp[0]])
  return res[0]
def do_ortoolscpsat(cnf):
  import functools, operator
  from ortools.sat.python import cp_model
  model = cp_model.CpModel()
  numvars = max(abs(x) for clause in cnf for x in clause)
  vs = [model.NewBoolVar('x' + str(i)) for i in range(numvars)]
  for clause in cnf:
    model.AddBoolOr(*(vs[-x-1].Not() if x < 0 else vs[x-1] for x in clause))
  solver = cp_model.CpSolver()
  solver.parameters.num_search_workers = 80
  status = solver.Solve(model)
  if status == cp_model.OPTIMAL or status == cp_model.FEASIBLE:
    return True, [None] + [solver.Value(x) for x in vs]
  else: return False, None
def do_pycryptosat(cnf, assumptions=[], guided=[], xorclauses=[]):
    from pycryptosat import Solver
    pycs = Solver(threads=80)
    pycs.add_clauses(cnf)
    for xorclause, ispos in xorclauses:
      pycs.add_xor_clause(xorclause, ispos)
    if len(guided) != 0:
      while True:
        sat, solution = pycs.solve()
        if not sat: return sat, solution
        print(len([x for x in guided if not solution[x]]))
        counterexample = next(iter(x for x in guided if solution[x]), None)
        if counterexample is None: return sat, solution
        pycs.add_clause([-counterexample])
    sat, solution = pycs.solve(assumptions=assumptions)
    return sat, solution
def do_pysat(cnf, solver='glucose421'): #cadical153, gluecard41, lingeling, maplechrono, maplecm, maplesat, mergesat30, minicard, minisat22, minsat-gh
  from pysat.solvers import Solver
  s = Solver(name=solver)
  for clause in cnf:
    s.add_clause(clause)
  sat = s.solve()
  res = [None] + [False if x < 0 else True for x in s.get_model()] if sat else None
  s.delete()
  return sat, res
def do_pycosat(cnf):
  import pycosat
  return pycosat.solve(cnf)
def test_wff_to_cnf():
  v0, v1, v2, v3, v4 = make_sym("v0"), make_sym("v1"), make_sym("v2"), make_sym("v3"), make_sym("v4")  
  testformula = xnor(v0, and_(and_(xnor(not_(v0), or_(v1, not_(v2))), or_(v1, not_(v2))), implies(implies(not_(v2), not_(v3)), v4)))
  print(testformula)
  import itertools
  tt = [eval_wff(testformula, {x[0]: bool(y) for x, y in zip((v0,v1,v2,v3,v4), comb)}) for comb in itertools.product((0, 1), repeat=5)]
  cnf, varmap, _, _ = wff_to_cnf(testformula)
  checktt = [do_pycryptosat(cnf, [y*varmap[x[0]] for x, y in zip((v0,v1,v2,v3,v4), comb)])[0] for comb in itertools.product((-1, 1), repeat=5)]
  assert checktt == tt
#test_wff_to_cnf(); assert False
def get_low_bits_p_q(n):
  from sympy import Symbol, false, true
  from sympy.logic.boolalg import to_cnf, Xnor
  from sympy.logic.inference import satisfiable
  def half_full_adder(a, b, cin):
    xab = a ^ b
    if cin is None: return xab, a & b #half adder
    return xab ^ cin, (a & b) | (cin & xab) #full adder
  qbits = n.bit_length()//2
  pbits = n.bit_length()-qbits
  if n.bit_length() & 1: qbits += 1
  psyms = ["p" + str(i) for i in range(pbits)]
  qsyms = ["q" + str(i) for i in range(qbits)]
  symbols = {sym: Symbol(sym) for sym in psyms}
  symbols.update({sym: Symbol(sym) for sym in qsyms})
  solved = {}
  carries = []
  for i in range(n.bit_length()):
    nextcarries = []
    sm = false
    for j in range(i+1):
      if j >= len(psyms) or i - j >= len(qsyms): continue
      cin = carries.pop() if len(carries) != 0 else None
      sm, carry = half_full_adder(sm, symbols[psyms[j]] & symbols[qsyms[i-j]], cin)
      nextcarries.append(to_cnf(carry, simplify=True))
    while len(carries) != 0:
      sm, carry = half_full_adder(sm, carries.pop(), None)
      nextcarries.append(to_cnf(carry, simplify=True))
    carries = nextcarries
    formula = to_cnf(Xnor(sm, true if (n >> i) & 1 != 0 else false), simplify=True)
    #print(formula, carries, true if (n >> i) & 1 != 0 else false)
    models = list(satisfiable(formula, all_models=True))
    #print(models)
    if len(models) == 1: #AND yields single values
      subs = models[0]
      solved.update({str(x): bool(subs[x]) for x in subs})
      carries = [c.subs(models[0]) for c in carries]
      for sym in subs: symbols[str(sym)] = subs[sym]
    elif len(models) == 2: #XOR/XNOR yields x==1-y or x==y
      k1, k2 = models[0]
      assert models[0][k1] != models[1][k1] and models[0][k2] != models[1][k2]
      if models[0][k1] == models[0][k2] and models[1][k1] == models[1][k2]:
        subs = {k1: k2}
      elif models[0][k1] != models[0][k2] and models[1][k1] != models[1][k2]:
        subs = {k1: ~k2}
      solved.update({str(x): (subs[x] != k2, str(k2)) for x in subs})
      carries = [c.subs(subs) for c in carries]
      for sym in subs: symbols[str(sym)] = subs[sym]
    else: break
  return solved
  #determined_bits = []
  #p0q0 == 1
  #if n & 1 != 0:
  #determined_bits.extend([('p0', 1), ('q0', 1)])
  #p0q1+p1q0=q1+p1 -> q1=!p1,c1=0 if (n>>1)&1 else q1=p1=c1
  #p0q2+p1q1+p2q0+c1=q2+q1p1+p2+c1 -> q2=!p2,c2= if (n>>2)&1 else q2=p2,c2=
#for j in range(1025, 1024+32, 2): print(j % 32, get_low_bits_p_q(j))
#assert False
def renumber_sat(cnf, varmap, formmaps=None):
  values = sorted(list({abs(x) for x in frozenset.union(*cnf)}))
  old_to_new = {} #, new_to_old = {}, {}
  for i, v in enumerate(values):
    old_to_new[v] = i+1; old_to_new[-v] = -i-1
    #new_to_old[i+1] = v; new_to_old[-i-1] = -v
  return {frozenset(old_to_new[x] for x in clause) for clause in cnf}, {x: old_to_new[varmap[x]] for x in varmap if varmap[x] in old_to_new}, None if formmaps is None else [{old_to_new[x] for x in formmap if x in old_to_new} for formmap in formmaps]
def reduce_sat(cnf, no_bve=set()):
  cnf = {frozenset(c) for c in cnf}
  mp = getsatmap(cnf)
  l = len(cnf)
  solved_vars, elimvars = [], []
  while True:
    tautology(cnf, mp)
    removesubsets(cnf, mp)
    elimvars.extend(pure_literal(cnf, mp))
    solved_vars.extend(failed_literal(cnf, mp))
    solved_vars.extend(unit_prop(cnf, mp))
    elimvars.extend(bounded_variable_elimination(cnf, mp, no_bve))
    if l == len(cnf): break
    l = len(cnf)
  return solved_vars, elimvars, cnf
def check_unsat_relations(cnf):
  pass
def recover_sat_factors(num1, num2, cnfvarmap, solution):
  if cnfvarmap is None:
    p = sum([(1<<i) if solution[var] else 0 for i, var in enumerate(num1)])
    q = sum([(1<<i) if solution[var] else 0 for i, var in enumerate(num2)])
  else:
    p = sum([(1<<i) if solution[cnfvarmap[var]] else 0 for i, var in enumerate(num1)])
    q = sum([(1<<i) if solution[cnfvarmap[var]] else 0 for i, var in enumerate(num2)])
  return p, q
def max_one_sat_qubo(clause, varmap, bqm, const):
  i, = clause
  if i > 0: #1-x_i
    add_bqm(bqm, (varmap[i], varmap[i]), -1)
    const += 1
  else: #x_i
    add_bqm(bqm, (varmap[-i], varmap[-i]), 1)
  return bqm, const
#https://arxiv.org/ftp/arxiv/papers/1811/1811.11538.pdf
def max_two_sat_qubo(clause, varmap, bqm, const):
  i, j = clause
  if i > 0 and j > 0: #1-x_i-x_j+x_i*x_j
    add_bqm(bqm, (varmap[i], varmap[j]), 1)
    add_bqm(bqm, (varmap[i], varmap[i]), -1)
    add_bqm(bqm, (varmap[j], varmap[j]), -1)
    const += 1
  elif i < 0 and j < 0: #x_i*x_j
    add_bqm(bqm, (varmap[-i], varmap[-j]), 1)
  elif i < 0: #x_i-x_i*x_j
    add_bqm(bqm, (varmap[-i], varmap[j]), -1)
    add_bqm(bqm, (varmap[-i], varmap[-i]), 1)
  elif j < 0: #x_j-x_i*x_j
    add_bqm(bqm, (varmap[i], varmap[-j]), -1)
    add_bqm(bqm, (varmap[-j], varmap[-j]), 1)
  return bqm, const
def add_bqm(bqm, idx, val):
  if idx[0] > idx[1]: idx = (idx[1], idx[0])
  if not idx in bqm: bqm[idx] = 0
  bqm[idx] += val
  if bqm[idx] == 0: del bqm[idx]
def all_ternary_funcs():
  import operator
  def imply(a, b): return not a or b
  def nimply(a, b): return a and not b
  def cimply(a, b): return a or not b
  def cnimply(a, b): return not a and b
  def nand(a, b): return not (a and b)
  def nor(a, b): return not (a or b)
  UNARY, NOTUNARY = 0, 1
  binoperators = [operator.and_, operator.or_, operator.xor, operator.eq, imply, cimply, nimply, cnimply, nand, nor]
  ternfuncs = [None]*256
  ternfuncs[sum(0<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (0, ALWAYSFALSE)
  ternfuncs[sum(1<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (0, ALWAYSTRUE)
  ternfuncs[sum(a<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, UNARY, 0)
  ternfuncs[sum(b<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, UNARY, 1)
  ternfuncs[sum(c<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, UNARY, 2)
  ternfuncs[sum((1-a)<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, NOTUNARY, 0)
  ternfuncs[sum((1-b)<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, NOTUNARY, 1)
  ternfuncs[sum((1-c)<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))] = (1, NOTUNARY, 2)
  import itertools
  for i, op1 in enumerate(binoperators):
    val = sum(int(op1(a, b))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
    if ternfuncs[val] is None: ternfuncs[val] = (2, i, (0, 1))
    val = sum(int(op1(b, c))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
    if ternfuncs[val] is None: ternfuncs[val] = (2, i, (1, 2))
    val = sum(int(op1(a, c))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
    if ternfuncs[val] is None: ternfuncs[val] = (2, i, (0, 2))
  def ternary(a, b, c): return b if a else c
  def combmap(a, b, c, val): return (a, b, c) if val==0 else ((a, c, b) if val==1 else ((b, a, c) if val==2 else ((b, c, a) if val==3 else (c, a, b) if val==4 else (c, b, a))))
  def negmap(a, b, c, val): return (a if (val & 4) == 0 else 1-a, b if (val & 2) == 0 else 1-b, c if (val & 1) == 0 else 1-c)
  for comb in range(6):
    for negation in range(8):
      val = sum(ternary(*negmap(*combmap(a, b, c, comb), negation))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
      if ternfuncs[val] is None: ternfuncs[val] = (3, (comb, negation))
  for i, op1 in enumerate(binoperators):
    for j, op2 in enumerate(binoperators):
      val = sum(int(op2(int(op1(a, b)), c))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
      if ternfuncs[val] is None: ternfuncs[val] = (4, (i, j))
      val = sum(int(op1(a, int(op2(b, c))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
      if ternfuncs[val] is None: ternfuncs[val] = (5, (i, j))
      val = sum(int(op2(int(op1(a, c)), b))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
      if ternfuncs[val] is None: ternfuncs[val] = (6, (i, j))
      val = sum(int(op1(b, int(op2(a, c))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
      if ternfuncs[val] is None: ternfuncs[val] = (7, (i, j))
  for i, op1 in enumerate(binoperators):
    for j, op2 in enumerate(binoperators):
      for k, op3 in enumerate(binoperators):
        val = sum(int(op3(int(op1(a, b)), int(op2(b, c))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
        if ternfuncs[val] is None: ternfuncs[val] = (8, (i, j, k))
        val = sum(int(op3(int(op1(a, b)), int(op2(a, c))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
        if ternfuncs[val] is None: ternfuncs[val] = (9, (i, j, k))
  for i, op1 in enumerate(binoperators):
    for j, op2 in enumerate(binoperators):
      for k, op3 in enumerate(binoperators):
        for l, op4 in enumerate(binoperators):
          val = sum(int(op4(int(op1(a, b)), int(op3(a, int(op2(b, c))))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
          if ternfuncs[val] is None: ternfuncs[val] = (10, (i, j, k, l))
          val = sum(int(op4(int(op1(a, c)), int(op3(b, int(op2(a, c))))))<<(4*a+2*b+c) for a, b, c in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0),(1,0,1),(1,1,0),(1,1,1)))
          if ternfuncs[val] is None: ternfuncs[val] = (11, (i, j, k, l))
  assert sum(1 for x in ternfuncs if x is None) == 0
  sym = [None] * 256
  symnames = ("a", "b", "c")
  binopnames = ("∧", "∨", "⊕ ", "↔", "→", "←", "⇏ ", "⇍ ", "⊼", "⊽")
  binopnamesltx = ("\\wedge ", "\\vee ", "\\oplus ", "\\leftrightarrow ", "\\implies ", "\\leftarrow ", "\\nrightarrow ", "\\nleftarrow ", "\\barwedge ", "\\barvee ")
  negsym = "¬"
  negsymltx = "\\neg "
  alwayssym = ("⊤", "⊥")
  alwayssymltx = ("\\top", "\\bot")
  binopnames, negsym, alwayssym = binopnamesltx, negsymltx, alwayssymltx
  for i, ternfunc in enumerate(ternfuncs):
    if ternfunc[0] == 0:
      sym[i] = (alwayssym[0] if ternfunc[1] == ALWAYSTRUE else alwayssym[1])
    elif ternfunc[0] == 1:
      sym[i] = ("" if ternfunc[1] == UNARY else negsym) + symnames[ternfunc[2]]
    elif ternfunc[0] == 2:
      sym[i] = symnames[ternfunc[2][0]] + binopnames[ternfunc[1]] + symnames[ternfunc[2][1]]
    elif ternfunc[0] == 3:
      comb = combmap(*symnames, ternfunc[1][0])
      sym[i] = ("" if (ternfunc[1][1] & 4) == 0 else negsym) + comb[0] + "?" + ("" if (ternfunc[1][1] & 2) == 0 else negsym) + comb[1] + ":" + ("" if (ternfunc[1][1] & 1) == 0 else negsym) + comb[2]
    elif ternfunc[0] == 4:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[1] + ")" + binopnames[ternfunc[1][1]] + symnames[2]
    elif ternfunc[0] == 5:
      sym[i] = symnames[0] + binopnames[ternfunc[1][0]] + "(" + symnames[1] + binopnames[ternfunc[1][1]] + symnames[2] + ")"
    elif ternfunc[0] == 6:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[2] + ")" + binopnames[ternfunc[1][1]] + symnames[1]
    elif ternfunc[0] == 7:
      sym[i] = symnames[1] + binopnames[ternfunc[1][0]] + "(" + symnames[0] + binopnames[ternfunc[1][1]] + symnames[2] + ")"
    elif ternfunc[0] == 8:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[1] + ")" + binopnames[ternfunc[1][2]] + "(" + symnames[1] + binopnames[ternfunc[1][1]] + symnames[2] + ")"
    elif ternfunc[0] == 9:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[1] + ")" + binopnames[ternfunc[1][2]] + "(" + symnames[0] + binopnames[ternfunc[1][1]] + symnames[2] + ")"
    elif ternfunc[0] == 10:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[1] + ")" + binopnames[ternfunc[1][3]] + "(" + symnames[0] + binopnames[ternfunc[1][2]] + "(" + symnames[1] + binopnames[ternfunc[1][1]] + symnames[2] + "))"
    elif ternfunc[0] == 11:
      sym[i] = "(" + symnames[0] + binopnames[ternfunc[1][0]] + symnames[2] + ")" + binopnames[ternfunc[1][3]] + "(" + symnames[1] + binopnames[ternfunc[1][2]] + "(" + symnames[0] + binopnames[ternfunc[1][1]] + symnames[2] + "))"
  return sym

def smt_to_sat(smtfile):
  from z3 import Solver, parse_smt2_file, CheckSatResult, Z3_L_TRUE, BoolSortRef, ArithSortRef, ExprRef, Z3_OP_ADD, Z3_OP_SUB, Z3_OP_ANUM, Z3_OP_AND, Z3_OP_OR, Z3_OP_NOT, Z3_OP_EQ, Z3_OP_LE, Z3_OP_GE, Z3_OP_LT, Z3_OP_GT, Z3_OP_INTERNAL, Z3_OP_UNINTERPRETED
  varmap = {}
  bound = 3
  def assertion_to_bound(assertion): #must convert unbounded Int/Real/RealInt to bounded bitvectors
    if isinstance(assertion, ExprRef):
      f = assertion.decl().name()
    else: assert False
  def assertion_to_sat(assertion):
    if isinstance(assertion, ExprRef):
      f = assertion.decl().kind()
      childformulae = [assertion_to_sat(assertion.arg(i)) for i in range(assertion.num_args())]
      if f == Z3_OP_AND: return [functools.reduce(and_, [x[0] for x in childformulae])]
      elif f == Z3_OP_OR: return [functools.reduce(or_, [x[0] for x in childformulae])]
      elif f == Z3_OP_NOT: assert len(childformulae) == 1; return [not_(childformulae[0][0])]
      elif f == Z3_OP_INTERNAL and assertion.decl().name() == "abs":
        assert len(childformulae) == 1 #assume signed integer
        return binary_apply(xor, binary_apply_one(and_, addcarry(unary_apply(not_, childformulae[0][:-1]), [get_true()]), childformulae[0][-1]),
                            binary_apply_one(nimplies, childformulae[0][:-1], childformulae[0][-1]))
      elif f == Z3_OP_ADD: assert len(childformulae) == 2; return addcarry(*childformulae)
      elif f == Z3_OP_SUB: assert len(childformulae) == 2; return addcarry(*childformulae, issub=True)
      elif f == Z3_OP_EQ:
        assert len(childformulae) == 2; return [all_(binary_apply(xnor, *childformulae))]
      elif f == Z3_OP_LT: return [lt_cnf(*childformulae)]
      elif f == Z3_OP_LE: return [lte_cnf(*childformulae)]
      elif f == Z3_OP_GT: return [lt_cnf(*reversed(childformulae))]
      elif f == Z3_OP_GE: return [lte_cnf(*reversed(childformulae))]
      elif f == Z3_OP_ANUM:
        val = int(assertion.decl().params()[0])
        return integer_to_bits(val, bound) #val.bit_length())
      elif f == Z3_OP_UNINTERPRETED and assertion.num_args() == 0:
        f = assertion.decl().name()
        if not f in varmap:
          if isinstance(assertion.decl().range(), BoolSortRef):
            varmap[f] = [make_sym(f)]
          elif isinstance(assertion.decl().range(), ArithSortRef):
            varmap[f] = var_to_bits(f, bound)
        return varmap[f]
      else: assert False, f
    else: assert False
  s = Solver()
  m = parse_smt2_file(smtfile) #AstVector
  wffs = []
  for assertion in m: #AstRef
    s.add(assertion)
    wffs.append(assertion_to_sat(assertion)[0])
  cnf, varmapsat, _, _ = wff_to_cnf(all_(wffs))
  sat, sol = do_pycryptosat(cnf)
  print(varmap, varmapsat, cnf, sat, sol)
  print({f: bits_to_integer([sol[varmapsat[x[0]]] for x in varmap[f]]) for f in varmap})
  if sat: #ban solution to prove uniqueness by UNSAT
    print([-i if v else i for i, v in enumerate(sol) if i != 0])
    print(do_pycryptosat(cnf, [-i if v else i for i, v in enumerate(sol) if i != 0]))
  if s.check() == CheckSatResult(Z3_L_TRUE):
    print(s.model())
#smt_to_sat("QuboTests/example.smt"); assert False
