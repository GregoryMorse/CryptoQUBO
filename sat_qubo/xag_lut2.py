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
def xag_min(fs, n, rs=1, guided=True, use_multixor=False):
  import itertools
  is_normal = [not bool(f(*([0]*n))) for f in fs]
  print(is_normal)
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
    guideorder = sorted(enumerate(itertools.product((False, True), repeat=n)), reverse=True, key=lambda x: sum([bool(f(*x[1])) for f in fs]))
    exclude = [True if i==0 else make_sym(f'g_{i}') for i in range(len(outfuncs))]
    cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_(binary_apply(or_, exclude, outfuncs)+Ar)))
    xorclauses = [([varmap[z[0][0]]] + [varmap[x] for x in z[1][1][1]], z[1][0]==MULTIXNOR) for z in submap if len(z[1])==2 and z[1][0] in (MULTIXOR, MULTIXNOR)]
    print(n, r, p, len(cnf), len(xorclauses), max(abs(x) for clause in cnf for x in clause))
    sat, sol = do_pycryptosat(cnf, guided=[varmap[exclude[x[0]][0]] for x in guideorder if x[0]!=0], xorclauses=xorclauses)
    return (sol, s, sout, varmap) if sat else None
  def check_xag(r, p=None):
    outfuncs, Ar, s, sout = construct_xag(r, p)
    cnf, varmap, submap, formmaps = wff_to_cnf(multi_input_reduce(all_(outfuncs + Ar)))
    xorclauses = [([varmap[z[0][0]]] + [varmap[x] for x in z[1][1][1]], z[1][0]==MULTIXNOR) for z in submap if len(z[1])==2 and z[1][0] in (MULTIXOR, MULTIXNOR)]
    print(n, r, p, len(cnf), len(xorclauses), max(abs(x) for clause in cnf for x in clause))
    sat, sol = do_pycryptosat(cnf, xorclauses=xorclauses)
    return (sol, s, sout, varmap) if sat else None
  for r in range(rs, n*len(fs)):
    sat = check_xag_guided(r) if guided else check_xag(r) #p=2*r
    if not sat is None:
      sol, s, sout, varmap = sat
      p = sum([sol[varmap[s[c][i-n][j][0]]] for i in range(n, n+r) for c in range(2) for j in range(i)]) #+ sum([sol[varmap[sout[i][j][0]]] for i in range(len(fs)) for j in range(n+r)])
      while True:
        sat = check_xag(r, p-1)
        if not sat is None:
          sol, s, sout, varmap = sat
          p = sum([sol[varmap[s[c][i-n][j][0]]] for i in range(n, n+r) for c in range(2) for j in range(i)])
        else: break
      print(varmap, sol, r, p)
      for i in range(n, n+r):
        print(f'x_{i}=' + '&'.join(['⊕ '.join(f'x_{j}' for j in range(i) if sol[varmap[s[c][i-n][j][0]]]) for c in range(2)]))
      for i in range(len(fs)):
        print(f'f_{i}(x)=' + '⊕ '.join(f'x_{j}' for j in range(n+r) if sol[varmap[sout[i][j][0]]]))
      break
#xag_min([lambda *args,j=j: mul_gf2_2_funcs(j, *args) for j in range(2)], 4); assert False
#xag_min([lambda *args,j=j: modinv_gf2_4_funcs(j, *args) for j in range(4)], 4); assert False
#for j in range(4):
#  xag_min([lambda *args,j=j: 1 if [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]][sum(x<<i for i, x in enumerate(args[:4]))][sum(x<<i for i, x in enumerate(args[4:]))]&(1<<j) else 0], 8, rs=1, guided=True)
#xag_min([lambda *args,j=j: 1 if [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]][sum(x<<i for i, x in enumerate(args[:4]))][sum(x<<i for i, x in enumerate(args[4:]))]&(1<<j) else 0 for j in range(4)], 8, rs=8, guided=True); assert False
#for j in range(8):
#  xag_min([lambda *args,j=j: 1 if [0, 1, 141, 246, 203, 82, 123, 209, 232, 79, 41, 192, 176, 225, 229, 199, 116, 180, 170, 75, 153, 43, 96, 95, 88, 63, 253, 204, 255, 64, 238, 178, 58, 110, 90, 241, 85, 77, 168, 201, 193, 10, 152, 21, 48, 68, 162, 194, 44, 69, 146, 108, 243, 57, 102, 66, 242, 53, 32, 111, 119, 187, 89, 25, 29, 254, 55, 103, 45, 49, 245, 105, 167, 100, 171, 19, 84, 37, 233, 9, 237, 92, 5, 202, 76, 36, 135, 191, 24, 62, 34, 240, 81, 236, 97, 23, 22, 94, 175, 211, 73, 166, 54, 67, 244, 71, 145, 223, 51, 147, 33, 59, 121, 183, 151, 133, 16, 181, 186, 60, 182, 112, 208, 6, 161, 250, 129, 130, 131, 126, 127, 128, 150, 115, 190, 86, 155, 158, 149, 217, 247, 2, 185, 164, 222, 106, 50, 109, 216, 138, 132, 114, 42, 20, 159, 136, 249, 220, 137, 154, 251, 124, 46, 195, 143, 184, 101, 72, 38, 200, 18, 74, 206, 231, 210, 98, 12, 224, 31, 239, 17, 117, 120, 113, 165, 142, 118, 61, 189, 188, 134, 87, 11, 40, 47, 163, 218, 212, 228, 15, 169, 39, 83, 4, 27, 252, 172, 230, 122, 7, 174, 99, 197, 219, 226, 234, 148, 139, 196, 213, 157, 248, 144, 107, 177, 13, 214, 235, 198, 14, 207, 173, 8, 78, 215, 227, 93, 80, 30, 179, 91, 35, 56, 52, 104, 70, 3, 140, 221, 156, 125, 160, 205, 26, 65, 28][sum(x<<i for i, x in enumerate(args))]&(1<<j) else 0], 8, rs=1, guided=False)
#xag_min([lambda *args,j=j: 1 if [0, 1, 141, 246, 203, 82, 123, 209, 232, 79, 41, 192, 176, 225, 229, 199, 116, 180, 170, 75, 153, 43, 96, 95, 88, 63, 253, 204, 255, 64, 238, 178, 58, 110, 90, 241, 85, 77, 168, 201, 193, 10, 152, 21, 48, 68, 162, 194, 44, 69, 146, 108, 243, 57, 102, 66, 242, 53, 32, 111, 119, 187, 89, 25, 29, 254, 55, 103, 45, 49, 245, 105, 167, 100, 171, 19, 84, 37, 233, 9, 237, 92, 5, 202, 76, 36, 135, 191, 24, 62, 34, 240, 81, 236, 97, 23, 22, 94, 175, 211, 73, 166, 54, 67, 244, 71, 145, 223, 51, 147, 33, 59, 121, 183, 151, 133, 16, 181, 186, 60, 182, 112, 208, 6, 161, 250, 129, 130, 131, 126, 127, 128, 150, 115, 190, 86, 155, 158, 149, 217, 247, 2, 185, 164, 222, 106, 50, 109, 216, 138, 132, 114, 42, 20, 159, 136, 249, 220, 137, 154, 251, 124, 46, 195, 143, 184, 101, 72, 38, 200, 18, 74, 206, 231, 210, 98, 12, 224, 31, 239, 17, 117, 120, 113, 165, 142, 118, 61, 189, 188, 134, 87, 11, 40, 47, 163, 218, 212, 228, 15, 169, 39, 83, 4, 27, 252, 172, 230, 122, 7, 174, 99, 197, 219, 226, 234, 148, 139, 196, 213, 157, 248, 144, 107, 177, 13, 214, 235, 198, 14, 207, 173, 8, 78, 215, 227, 93, 80, 30, 179, 91, 35, 56, 52, 104, 70, 3, 140, 221, 156, 125, 160, 205, 26, 65, 28][sum(x<<i for i, x in enumerate(args))]&(1<<j) else 0 for j in range(8)], 8, rs=29, guided=False); assert False


def lut2_min(n, numluts, lutlayers=1, f=None):
  import itertools, math
  if f is None:
    p = 1 << n
    m = p if n <= 3 else math.comb(n, 3)*(2**3)
    allcombs = [list(range(n))] if n <= 3 else list(itertools.combinations(range(n), 3))
    choice = [make_sym(f's_{i}') for i in range(m)]
    #vs = [make_sym(f'v_{i}') for i in range(n)]
    #print([all_(or_(not_(choice[j]), any_(True if k in allcombs[j>>3] and ((i & (1<<k))!=0)^((j & (1<<allcombs[j>>3].index(k)))!=0) else False for k in range(n))) for j in range(m)) for i in range(p)])
    #DNF form of SAT solver: 2x1, 4x1, 8x1, 16x4, 32x10 #2^n x (n choose 3)
    issat = any_(all_(or_(not_(choice[j]), any_(True if k in allcombs[j>>3] and ((i & (1<<k))!=0)^((j & (1<<allcombs[j>>3].index(k)))!=0) else False for k in range(n))) for j in range(m)) for i in range(p))
    print(issat)
  else: m = n
  def lut2func(a, b, c, d, e, f): return any_([all_([not_(a), not_(b), c]), all_([not_(a), b, d]), all_([a, not_(b), e]), all_([a, b, f])])
  def binarymux(sel, vals):
    return any_(and_(v, all_(x if i & (1<<j) else not_(x) for j, x in enumerate(sel))) for i, v in enumerate(vals))
  def onehotmux(sel, vals):
    return any_(and_(s, v) for s, v in zip(sel, vals))
  #corrected model has switches taking all registers, namely: problem inputs + counter + LUT outputs
  #outputs are assigned to the first LUTs after counter iterations, early termination possible but not necessary unless for complexity computation
  lutvars = [get_false() if i % 2 == 0 else get_true() for i in range(numluts)]
  counterbits = 0 #(lutlayers-1).bit_length()
  loglutvars = (n+counterbits+numluts-1).bit_length()
  mapsets = [[[[make_sym(f'm_{i}_{j}_{k}_{l}') for l in range(1<<(n))] for k in range(loglutvars)] for j in range(6)] for i in range(numluts)]
  #print(mapsets)
  lutlayer = lutvars
  if f is None:
    alllayers = []
    for _ in range(lutlayers):
      mapping = [[binarymux([all_(binary_apply(xor, choice, mapsets[i][j][k])) for k in range(loglutvars)], lutlayer) for j in range(6)] for i in range(numluts)]
      lutlayer = [lut2func(*mapping[i]) for i in range(numluts)]
      alllayers.extend(lutlayer)
    hassolution = any_(binary_apply_one(equal_, alllayers, issat))
  else:
    checksols, rangeconds = [], []
    for l, x in enumerate(itertools.product((False, True), repeat=m)):
      alllayers = []
      for ll in range(lutlayers):
        choice = list(x)+integer_to_bits(ll, counterbits)+lutlayer
        mapping = [[binarymux([binarymux(list(x), mapsets[i][j][k]) for k in range(loglutvars)], choice) for j in range(6)] for i in range(numluts)]
        #mapping = [[binarymux([mapsets[i][j][k][l] for k in range(loglutvars)], lutlayer) for j in range(6)] for i in range(numluts)]        
        lutlayer = [lut2func(*mapping[i]) for i in range(numluts)]
        alllayers.extend(lutlayer)
      checksols.append(binary_apply_one(equal_, alllayers, bool(f(*x))))
      #rangeconds.extend([lt_cnf([all_(binary_apply(xor, x, mapsets[i][j][k])) for k in range(loglutvars)], integer_to_bits(numluts, loglutvars)) for j in range(6) for i in range(numluts)])
      #rangeconds.extend([lt_cnf([mapsets[i][j][k][l] for k in range(loglutvars)], integer_to_bits(numluts, loglutvars)) for j in range(6) for i in range(numluts)])
    layersols = [all_(z) for z in zip(*checksols)]
    checkvars = [make_sym(f'c_{i}') for i in range(len(layersols))]
    hassolution = all_([any_(layersols), *binary_apply(equal_, checkvars, layersols)])
    #if 1<<loglutvars != len(lutvars):
    #  hassolution = and_(hassolution, all_(rangeconds))
  blocked = []
  cnf, varmap, submap, formmaps = wff_to_cnf(hassolution) #wff_to_cnf(not_(issat))
  while True:
    sat, sol = do_pycryptosat(cnf + blocked)
    #print(sat, sol)
    if sat:
      if f is None:
        blocked.append([-varmap[c[0]] if sol[varmap[c[0]]] else varmap[c[0]] for c in choice])
        print(sat, sol, [sol[varmap[c[0]]] for c in choice])
      else:
        solloc, lutvals = (#init = [sol[varmap[c[0]]] for c in lutvars],
            [sol[varmap[c[0]]] for c in checkvars],
            [[[[f'{l}' for l in range(1<<n) if sol[varmap[mapsets[i][j][k][l][0]]]] for k in range(loglutvars)] for j in range(6)] for i in range(numluts)])
        neededlayers = min(i+1 for i in range(lutlayers) for j in range(numluts) if solloc[i*numluts+j])
        return solloc[:numluts*neededlayers], lutvals
      break
    else: break
def lut2_min_auto(n, f):
  for numluts in range(2, n):
    for lutlayers in range(1, n):
      print(numluts, lutlayers)
      res = lut2_min(n, numluts, lutlayers=lutlayers, f=f)
      if not res is None: return numluts, lutlayers, res
    #res = lut2_min(n, numluts, lutlayers=n, f=f)
    #if not res is None: return numluts, len(res[1])//numluts, res
#print(lut2_min_auto(4, f=lambda a,b,c,d: a&b^c&d)); assert False
if __name__ == '__main__':
    print(lut2_min_auto(6, f=lambda a,b,c,d,e,f: a&b^c&d^e&f)); assert False
#lut2_min(2, 2, f=lambda a,b: a^b); assert False
#for n in range(1<<(1<<5)):
#  res = lut2_min_auto(5, f=get_nary_func(n, 5))
#  if not res is None: print(n, res[:2], num_func_to_formula(n, 5) if n != 0 else False)
#for n in range(1<<(1<<4)):
#  res = lut2_min_auto(4, f=get_nary_func(n, 4))
#  if not res is None: print(n, res[:2], num_func_to_formula(n, 4) if n != 0 else False)
#assert False 
#lut2_min(1, 1); lut2_min(2, 2); lut2_min(3, 2); lut2_min(4, 2); assert False