from .aes_qubo import *

def hash_md5(M):
  import hashlib
  m = hashlib.md5()
  m.update(M)
  return m.hexdigest()
def hash_sha1(M):
  import hashlib
  m = hashlib.sha1()
  m.update(M)
  return m.hexdigest()
def hash_sha256(M):
  import hashlib
  m = hashlib.sha256()
  m.update(M)
  return m.hexdigest()
def leftrotate(x, s): return ((x<<s)|(x>>(32-s)))&0xFFFFFFFF
def rightrotate(x, s): return ((x>>s)|(x<<(32-s)))&0xFFFFFFFF
def get_md5_params():
  s = [7, 12, 17, 22,  7, 12, 17, 22,  7, 12, 17, 22,  7, 12, 17, 22,
      5,  9, 14, 20,  5,  9, 14, 20,  5,  9, 14, 20,  5,  9, 14, 20,
      4, 11, 16, 23,  4, 11, 16, 23,  4, 11, 16, 23,  4, 11, 16, 23,
      6, 10, 15, 21,  6, 10, 15, 21,  6, 10, 15, 21,  6, 10, 15, 21]
  K = [0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee,
       0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
       0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be,
       0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
       0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa,
       0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
       0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed,
       0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
       0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c,
       0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
       0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05,
       0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
       0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039,
       0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
       0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1,
       0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391]
  a0, b0, c0, d0 = 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476
  return s, K, a0, b0, c0, d0
def md5(M):
  s, K, a0, b0, c0, d0 = get_md5_params()
  origlen = len(M)*8
  M.append(0x80) #append the 1 bit
  rem = (56-len(M)) % 64
  while rem != 0:
    M.append(0); rem-=1
  M += origlen.to_bytes(8, 'little')
  chunks = len(M) // 64
  for chunk in range(chunks):
    A, B, C, D = a0, b0, c0, d0
    for i in range(64):
      if i <= 15:
        F = (B & C) | (~B & D)
        g = i
      elif i <= 31:
        F = (D & B) | (~D & C)
        g = (5*i + 1) & 15
      elif i <= 47:
        F = B ^ C ^ D
        g = (3*i + 5) & 15
      else: #elif i <= 63:
        F = C ^ (B | ~D)
        g = (7*i) & 15
      F = (F + A + K[i] + int.from_bytes(M[chunk*64+g*4:chunk*64+g*4+4], 'little')) & 0xFFFFFFFF
      A, D, C, B = D, C, B, (B+leftrotate(F, s[i]))&0xFFFFFFFF
    a0, b0, c0, d0 = (a0 + A) & 0xFFFFFFFF, (b0 + B) & 0xFFFFFFFF, (c0 + C) & 0xFFFFFFFF, (d0 + D) & 0xFFFFFFFF
  return (a0.to_bytes(4, 'little') + b0.to_bytes(4, 'little') + c0.to_bytes(4, 'little') + d0.to_bytes(4, 'little')).hex() #output in little endian
def bits_swap_endian(b):
  assert len(b) % 8 == 0
  return [z for x in (b[i*8:i*8+8] for i in range(len(b)//8-1, -1, -1)) for z in x]
def leftrotate_cnf(x, s): return x[-s:] + x[:-s]
def rightrotate_cnf(x, s): return x[s:] + x[:s]
def compute_max_carries(initcollens, maxlen):
  maxcarries = [0]*maxlen
  resolved = set() #dynamic programming
  S = [(0, initcollens)]
  while len(S) != 0:
    idx, collens = S.pop()
    maxcarries[idx] = max(maxcarries[idx], collens[0].bit_length())
    if idx == maxlen-1: continue
    futurecarries = {()} if collens[0] == 0 else {tuple([(i>>x)&1 for x in range(1, maxcarries[idx]+1)]) for i in range(collens[0]+1)}
    for fcarry in futurecarries:
      newcollens = tuple([x + (fcarry[i] if i < len(fcarry) else 0) for i, x in enumerate(collens[1:])])
      if not newcollens in resolved: S.append((idx+1, newcollens)); resolved.add(newcollens)
  return maxcarries
#print(compute_max_carries(list(range(1, 20+1)) + list(range(20-1, -1, -1)), 20*2)); assert False
def multiadd(addends, maxlen, usemarkers=True, usemincarry=False, qubomarkers=True, block_size=6):
  import functools, itertools
  if block_size < 1:
    raise ValueError("block_size must be at least 1")
  if not usemarkers:
    return functools.reduce(lambda a, b: addcarry(a, b)[:maxlen], addends)  
  l = min(maxlen, max(len(x) for x in addends))
  cols = [[x[i] for x in addends if i < len(x) and not (x[i] is get_false())] for i in range(l)]
  for i in range(len(cols)): #simplifications must be a pre-processing step
    j = 0
    while j < len(cols[i]):
      for k in range(j+1, len(cols[i])):
        if cols[i][j] == not_(cols[i][k]) or not_(cols[i][j]) == cols[i][k]: #constant takes priority over column shifted variable
          cols[i].append(get_true())
          del cols[i][k]; del cols[i][j]
          j -= 1; break
      j += 1
    j = 0
    while j < len(cols[i]):
      for k in range(j+1, len(cols[i])):
        if cols[i][j] == cols[i][k]:
          if i+1 < len(cols): cols[i+1].append(cols[i][j])
          del cols[i][k]; del cols[i][j]
          j -= 1; break
      j += 1
  c = []
  if qubomarkers:
    i = 0
    while i < len(cols):
      if len(cols[i]) <= 1:
        c.append(get_false() if len(cols[i]) == 0 else cols[i][0])
        i += 1
        continue
      numcols = min(block_size, len(cols)-i)
      numbits = sum(len(cols[i+j])<<j for j in range(numcols)).bit_length()
      if numcols > numbits: numcols = numbits
      C = sum(1<<j for j, x in enumerate(cols[i:i+numcols]) for y in x if y == True)
      coeffs = [1<<j for j, x in enumerate(cols[i:i+numcols]) for y in x if y != True]
      rescoeffs = [-(1<<j) for j in range(numbits)]
      allcoeffs = coeffs + rescoeffs
      carries = qubologicmarker([x*x+2*C*x for x in allcoeffs] + [2*allcoeffs[j]*allcoeffs[k] for j in range(len(allcoeffs)) for k in range(j+1, len(allcoeffs))] + [C*C], [], [y for x in cols[i:i+numcols] for y in x if y != True], [(SUMFUNC, j, tuple(coeffs), C) for j in range(numbits)], None)
      c.extend(carries[:numcols])
      for j in range(numcols, numbits):
        if i+j<len(cols): cols[i+j].append(carries[j])
      i += numcols
  else:
    if usemincarry: collens = compute_max_carries([len(x) for x in cols], 32)
    for i in range(len(cols)):
      if usemincarry: numbits = collens[i] #this is an improvement for SAT but QUBO requires the unused carries
      else: numbits = len(cols[i]).bit_length()
      #numbits = min(numbits, len(cols)-i) #QUBO requires the unused carries anyway to avoid multiple substitutions in the ILP solver
      #print(len(cols[i]), i, numbits)
      #print(numbits, len(cols[i]), list({z for z in range(1, len(cols[i])+1) if ((1<<x)&z)!=0} for x in range(numbits)))
      naryfuncs = [nary_func_to_num(get_nary_count_func({z for z in range(1, len(cols[i])+1) if ((1<<x)&z)!=0}), len(cols[i])) for x in range(numbits)]
      carries = logicmarker(naryfuncs, cols[i])
      #carries = [logicmarker(naryfuncs, cols[i])[0] for x in range(numbits)]
      #carries = [functools.reduce(or_, [functools.reduce(and_, [k if l else not_(k) for k, l in zip(cols[i], j)]) for j in itertools.product((0,1), repeat=len(cols[i])) if (sum(j)&(1<<x)) != 0]) for x in range(numbits)]
      c.append(get_false() if len(carries) == 0 else carries[0])
      for j in range(1, numbits):
        if i+j<len(cols): cols[i+j].append(carries[j])
  if len(c) != maxlen: c.extend([get_false()]*(maxlen-len(c)))
  return c
def md5_cnf(M, usemarkers=True, merkledamgard=True, block_size=6):
  s, K, a0, b0, c0, d0 = get_md5_params()
  K = [integer_to_bits(x, 32) for x in K]
  a0, b0, c0, d0 = integer_to_bits(a0, 32), integer_to_bits(b0, 32), integer_to_bits(c0, 32), integer_to_bits(d0, 32)
  origlen = len(M)
  if merkledamgard:
    assert origlen % 8 == 0
    M.extend(integer_to_bits(0x80, 8))
    rem = (448-len(M)) % 512
    while rem != 0:
      M.append(get_false()); rem-=1
    M.extend(integer_to_bits(origlen, 64))
  else: assert origlen % 512 == 0
  chunks = len(M) // 512
  for chunk in range(chunks):
    A, B, C, D = a0, b0, c0, d0
    for i in range(64):
      if i <= 15:
        if True: F = [qubologicmarker(*qubo_formula_lib[TERNARYSELECTION], x, [(TERNARYSELECTION,)], [lambda a,b,c: or_(and_(a,b),cnimplies(a,c))])[0] for x in zip(B, C, D)]
        elif usemarkers: F = [logicmarker([nary_func_to_num(lambda a, b, c: a & b | (1-a) & c, 3)], [x[0], x[1], x[2]])[0] for x in zip(B, C, D)]
        else: F = binary_apply(or_, binary_apply(and_, B, C), binary_apply(cnimplies, B, D))
        g = i
      elif i <= 31:
        if True: F = [qubologicmarker(*qubo_formula_lib[TERNARYSELECTION], x, [(TERNARYSELECTION,)], [lambda a,b,c: or_(and_(a,b),cnimplies(a,c))])[0] for x in zip(D, B, C)]
        elif usemarkers: F = [logicmarker([nary_func_to_num(lambda a, b, c: (c & a) | ((1-c) & b), 3)], [x[0], x[1], x[2]])[0] for x in zip(B, C, D)]
        else: F = binary_apply(or_, binary_apply(and_, D, B), binary_apply(cnimplies, D, C))
        g = (5*i + 1) & 15
      elif i <= 47:
        if False and usemarkers: F = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(B, C, D)]
        else: F = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, B, C), D))
        g = (3*i + 5) & 15
      else: #elif i <= 63:
        if True: F = [qubologicmarker(*qubo_formula_lib[XORCIMPLY], x, [(XORCIMPLY,)], [lambda a,b,c: xor(a, cimplies(b, c))])[0] for x in zip(C, B, D)]
        elif usemarkers: F = [logicmarker([nary_func_to_num(lambda a, b, c: b ^ (a | (1-c)), 3)], [x[0], x[1], x[2]])[0] for x in zip(B, C, D)]
        else: F = binary_apply(xor, C, binary_apply(cimplies, B, D))
        g = (7*i) & 15
      F = multiadd([K[i], M[chunk*512+g*32:chunk*512+g*32+32], A, F], 32, usemarkers, block_size=block_size) #addcarry(addcarry(F, A)[:32], addcarry(K[i], M[chunk*512+g*32:chunk*512+g*32+32])[:32])[:32]
      A, D, C, B = D, C, B, multiadd([B, leftrotate_cnf(F, s[i])], 32, usemarkers, block_size=block_size)
    a0, b0, c0, d0 = multiadd([a0, A], 32, usemarkers, block_size=block_size), multiadd([b0, B], 32, usemarkers, block_size=block_size), multiadd([c0, C], 32, usemarkers, block_size=block_size), multiadd([d0, D], 32, usemarkers, block_size=block_size)
  return a0 + b0 + c0 + d0
LOWERCASE, UPPERCASE, DECIMALNUM, HEXLOWER, HEXUPPER, SYMBOLS, ANY = 1, 2, 4, 8, 16, 32, 64
def define_password_cnf(charset, utf16le=False, salt=0, idx=0): #salt=0 for no salt, 1 for before, 2 for after, use little endian by default  
  # l, u, d, h, H = "abcdefghijklmnopqrstuvwxyz", "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "0123456789", "0123456789abcdef", "0123456789ABCDEF"
  # s = " !\"#$%&'()*+,-./:;<=>?@[\]^_`{|}~"
  # lmask = 0 #0110???? (????!=0) 01110??? 011110?? (??!=11)
  # umask = 0 #0100???? (????!=0) 01010??? 010110?? (??!=11)
  # nummask = 0 #00110??? | 0011100?
  # smask = 0 #0010???? 00111??? (??? != 0/1) 01011??? (??? != 0/1/2) 01111??? (???!=0/1/2/7)
  # printablemask = 0 #01?????? 001????? (????? != 11111)
  # if charset == l:    
  #   [make_sym('m' + str(idx)) for idx in range(5)] + [get_true(), get_true(), get_false()]
  # if charset == u:
  #   [make_sym('m' + str(idx)) for idx in range(5)] + [get_false(), get_true(), get_false()]
  # elif charset == d:
  #   [make_sym('m' + str(idx)) for idx in range(4)] + [get_true(), get_true(), get_false(), get_false()]
  #charset = [ord(x) for x in charset]
  m = []
  for i in range(16 if utf16le else 8):
    pos = [x for x in charset if x & (1<<i) != 0]
    neg = [x for x in charset if x & (1<<i) == 0]
    if len(pos) == 0: m.append(get_false())
    elif len(neg) == 0: m.append(get_true())
    else: m.append(make_sym('m' + str(idx))); idx+=1
  def reduce_cond(i, cs):
    if i == -1: return True
    if len(cs) == 0: return False
    pos = [x for x in cs if x & (1<<i) != 0]
    neg = [x for x in cs if x & (1<<i) == 0]
    return or_(and_(m[i], reduce_cond(i-1, pos)), cnimplies(m[i], reduce_cond(i-1, neg)))
  return m, reduce_cond(7, charset), idx
#print(define_password_cnf("0123456789")); assert False
def hash_preimage(M, hashes, hashfunc, conds=None):
  h = hashfunc(M)
  wff = any_(all_(binary_apply(equal_, h, hs)) for hs in hashes)
  if not conds is None: wff = all_([wff, *conds])
  if wff is True or wff is False: print(wff)
  return wff_to_cnf(wff)
def password_hash_to_sat(hs, pwlen, charset, hashinfo, salts=[], saltbefore=True, utf16le=False):
  import functools
  hashlen, hashfunc = hashinfo
  hnum = [integer_to_bits(int.from_bytes(bytes.fromhex(h), byteorder='little'), hashlen*8) for h in hs]
  salts = [[z for x in salt for z in integer_to_bits(x, 8)] for salt in salts]
  recoverbits, conds, idx = [], [], 0
  if len(salts) != 0:
    assert all(len(salts[0]) == len(x) for x in salts[1:])
    saltvars = [make_sym('salt' + str(i)) if len({x[i] for x in salts}) != 1 else salts[0][i] for i in range(len(salts[0]))]
    conds.append(any_(all_(binary_apply(xnor, saltvars, x)) for x in salts))
    salts = saltvars
  for _ in range(pwlen):
    recbits, cond, idx = define_password_cnf(list(charset), utf16le=utf16le, idx=idx)
    recoverbits.extend(recbits)
    conds.append(cond)
  return hash_preimage(salts + recoverbits if saltbefore else recoverbits + salts, hnum, hashfunc, conds), recoverbits, salts
def test_hash_preimage(hashinfo):
  hashlen, hashfunc, hashname, oraclefunc = hashinfo
  M = bytes("The quick brown fox jumps over the lazy dog", "ascii")
  h = oraclefunc(bytearray(M))
  pwlen = 3
  (cnf, varmap, submap, _), recoverbits, _ = password_hash_to_sat([h], pwlen, [ord(x) for x in "abcdefghijklmnopqrstuvwxyz"], (hashlen, hashfunc), [M[:-pwlen]])
  print(len(cnf), max(abs(x) for clause in cnf for x in clause))
  #solved_vars, elimvars, cnfr = reduce_sat(cnf)
  #print(solved_vars)
  sat, sol = do_pycryptosat(cnf)
  #print(do_pycosat(cnf))
  if sat: print(hashname + " Password recovered:", bits_to_integer([x if x in (False, True) else sol[varmap[x[0]]] for x in recoverbits]).to_bytes(pwlen, 'little'))
def real_hash(hashinfo):
  hashlen, hashfunc, hashname, oraclefunc = hashinfo
  M = bytes("test", "ascii")
  h = oraclefunc(bytearray(M))
  charset = [ord(x) for x in "abcdefghijklmnopqrstuvwxyz"]
  pwlen = len(M)
  (cnf, varmap, submap, formmaps), recoverbits, _ = password_hash_to_sat([h], pwlen, charset, (hashlen, hashfunc))
  print(len(cnf), max(abs(x) for clause in cnf for x in clause))
  #solved_vars, elimvars, cnfred = reduce_sat(cnf, no_bve=set().union(*formmaps))
  #cnf, varmap, formmaps = renumber_sat(cnfred, varmap, formmaps)
  #print(solved_vars, elimvars, len(solved_vars), len(elimvars), len(cnf))
  secret = [z for x in M for z in integer_to_bits(x, 8)]
  solmap = wff_submap_to_sol({x[0]: y for x, y in zip(recoverbits, secret) if not x in (True, False)}, submap)
  assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
  #bqm3, const3, varmap, submapq = max_three_sat_to_qubo([frozenset(x) for x in cnf], {varmap[x]: x for x in varmap}, False)
  bqm3, const3, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)])
  print(len(bqm3), const3, len(submapq), len(varmapq))
  solmapq = qubo_submap_to_sol(solmap, submapq)
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring, qubo_energy_func_quadratic
  import numpy as np
  Q, h_qubo, variable_map = get_Q_from_BQM( bqm3 )
  Q = Q + np.diag(h_qubo)
  revmap = {variable_map[k]: k for k in variable_map}
  solution = np.array([solmapq[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
  print(qubo_energy_func_quadratic(Q, const3, solution), np.sum(solution).astype(np.uint64))
  bqm_to_qubo_file(bqm3, variable_map, "QuboTests/" + hashname + "-loweralpha-pw-" + str(M, 'ascii') + ".qubo",
                   [f"{hashname}(Password)=={h} Password {len(M)} characters in charset {''.join(chr(x) for x in charset)}",
                    "Password Solution: " + str(M, 'ascii'), "MIN problem, Optimal Energy: " + str(-const3),
                    f"Password Values: bits_to_integer({[x if x in (False, True) else 'x['+str(variable_map[x[0]])+']' for x in recoverbits]}).to_bytes({pwlen}, 'little')",
                    "def bits_to_integer(b): return sum(int(x)*(1<<i) for i, x in enumerate(b))"])
  with open("QuboTests/" + hashname + "-loweralpha-pw-" + str(M, 'ascii') + ".sol", 'w') as f:
    f.write(qubo_sol_tobitstring(solution))
  do_qbsolvq("QuboTests/" + hashname + "-loweralpha-pw-" + str(M, 'ascii') + ".qubo", const3)
  #with open("md5-loweralpha-pw-" + str(M, 'ascii') + ".p", 'wb') as f: np.save(f, Q, allow_pickle=True)
  #sat, sol = do_ortoolscpsat(cnf)
  sat, sol = do_pycryptosat(cnf)
  if sat: print(hashname + " Password recovered:", bits_to_integer([x if x in (False, True) else sol[varmap[x[0]]] for x in recoverbits]).to_bytes(pwlen, 'little'))
def get_sha1_params():
  return (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476, 0xC3D2E1F0), (0x5A827999, 0x6ED9EBA1, 0x8F1BBCDC, 0xCA62C1D6)
def sha1(M):
  (h0, h1, h2, h3, h4), ks = get_sha1_params()
  ml = len(M)*8
  M.append(0x80) #append the 1 bit
  rem = (56-len(M)) % 64
  while rem != 0:
    M.append(0); rem-=1
  M += ml.to_bytes(8, 'big')
  chunks = len(M) // 64
  for chunk in range(chunks):
    w = [int.from_bytes(M[chunk*64+i*4:chunk*64+i*4+4], 'big') for i in range(16)]
    for i in range(16, 80):
      v = w[i-3] ^ w[i-8] ^ w[i-14] ^ w[i-16]
      w.append(leftrotate(v, 1))
    a, b, c, d, e = h0, h1, h2, h3, h4
    for i in range(80):
      if i <= 19:
        f = (b & c) | (~b & d)
        k = ks[0]
      elif i <= 39:
        f = b ^ c ^ d
        k = ks[1]
      elif i <= 59:
        f = (b & c) | (b & d) | (c & d)
        k = ks[2]
      else: #elif i <= 79
        f = b ^ c ^ d
        k = ks[3]
      temp = (leftrotate(a, 5) + f + e + k + w[i])&0xFFFFFFFF
      e, d, c, b, a = d, c, leftrotate(b, 30), a, temp
    h0, h1, h2, h3, h4 = (h0 + a) & 0xFFFFFFFF, (h1 + b) & 0xFFFFFFFF, (h2 + c) & 0xFFFFFFFF, (h3 + d) & 0xFFFFFFFF, (h4 + e) & 0xFFFFFFFF
  return (h0.to_bytes(4, 'big') + h1.to_bytes(4, 'big') + h2.to_bytes(4, 'big') + h3.to_bytes(4, 'big') + h4.to_bytes(4, 'big')).hex() #output in little endian
def sha1_cnf(M, usemarkers=True, fourxor=True, merkledamgard=True, block_size=6):
  hs, ks = get_sha1_params()
  h0, h1, h2, h3, h4 = [integer_to_bits(x, 32) for x in hs]
  ml = len(M)
  if merkledamgard:
    assert ml % 8 == 0
    M.extend(integer_to_bits(0x80, 8)) #append the 1 bit
    rem = (448-len(M)) % 512
    while rem != 0:
      M.append(get_false()); rem-=1
    M.extend(bits_swap_endian(integer_to_bits(ml, 64)))
  else: assert ml % 512 == 0
  chunks = len(M) // 512
  for chunk in range(chunks):
    w = [bits_swap_endian(M[chunk*512+i*32:chunk*512+i*32+32]) for i in range(16)]
    for i in range(16, 80):
      if False and usemarkers:
        if fourxor: v = [logicmarker([nary_func_to_num(lambda a, b, c, d: a ^ b ^ c ^ d, 4)], [x[0], x[1], x[2], x[3]])[0] for x in zip(w[i-3], w[i-8], w[i-14], w[i-16])] #requires 2 substitution variables to go to QUBO
        else: v = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(w[i-3], w[i-8], binary_apply(xor, w[i-14], w[i-16]))]
      else: v = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, w[i-3], w[i-8]), binary_apply(xor, w[i-14], w[i-16])))
      w.append(leftrotate_cnf(v, 1))
    a, b, c, d, e = h0, h1, h2, h3, h4
    for i in range(80):
      if i <= 19:
        if True: f = [qubologicmarker(*qubo_formula_lib[TERNARYSELECTION], x, [(TERNARYSELECTION,)], [lambda a,b,c: or_(and_(a,b),cnimplies(a,c))])[0] for x in zip(b, c, d)]
        elif usemarkers: f = [logicmarker([nary_func_to_num(lambda a, b, c: a&b | (1-a)&c, 3)], [x[0], x[1], x[2]])[0] for x in zip(b, c, d)]
        else: f = binary_apply(or_, binary_apply(and_, b, c), binary_apply(cnimplies, b, d))
        k = integer_to_bits(ks[0], 32)
      elif i <= 39:
        if False and usemarkers: f = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(b, c, d)]
        else: f = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, b, c), d))
        k = integer_to_bits(ks[1], 32)
      elif i <= 59:
        if True: f = [qubologicmarker(*qubo_formula_lib[MAJORITY], x, [(MAJORITY,)], [lambda a,b,c: or_(or_(and_(a,b), and_(a,c)), and_(b,c))])[0] for x in zip(b, c, d)]
        elif usemarkers: f = [logicmarker([nary_func_to_num(lambda a, b, c: a&b|a&c|b&c, 3)], [x[0], x[1], x[2]])[0] for x in zip(b, c, d)]
        else: f = binary_apply(or_, binary_apply(or_, binary_apply(and_, b, c), binary_apply(and_, b, d)), binary_apply(and_, c, d))
        k = integer_to_bits(ks[2], 32)
      else: #elif i <= 79
        if False and usemarkers: f = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(b, c, d)]
        else: f = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, b, c), d))
        k = integer_to_bits(ks[3], 32)
      temp = multiadd([k, w[i], leftrotate_cnf(a, 5), e, f], 32, usemarkers, block_size=block_size)
      e, d, c, b, a = d, c, leftrotate_cnf(b, 30), a, temp
    h0, h1, h2, h3, h4 = multiadd([h0, a], 32, usemarkers, block_size=block_size), multiadd([h1, b], 32, usemarkers, block_size=block_size), multiadd([h2, c], 32, usemarkers, block_size=block_size), multiadd([h3, d], 32, usemarkers, block_size=block_size), multiadd([h4, e], 32, usemarkers, block_size=block_size)
  return bits_swap_endian(h0) + bits_swap_endian(h1) + bits_swap_endian(h2) + bits_swap_endian(h3) + bits_swap_endian(h4) #output in little endian
def flip_sat(cnf):
  numvars = max(abs(x) for clause in cnf for x in clause)
  import numpy as np
  vs = [None] + np.random.choice([False, True], numvars).tolist() #[False]*numvars
  while True:
    unsatclause, mp = 0, {}
    for clause in cnf:
      if not any(not vs[-x] if x < 0 else vs[x] for x in clause):
        unsatclause += 1
        #numflips = np.random.choice(range(1, len(clause)+1))
        #for flip in np.random.choice(list(clause), numflips):
        #  vs[abs(flip)] = not vs[abs(flip)]
        for x in clause:
          if not abs(x) in mp: mp[abs(x)] = 0
          mp[abs(x)] += (-1 if x < 0 else 1) #/len(clause)
      else:
        s = sum(not vs[-x] if x < 0 else vs[x] for x in clause)
        if s != 1: continue
        for x in clause:
          if not abs(x) in mp: mp[abs(x)] = 0
          if (not vs[-x] if x < 0 else vs[x]): mp[abs(x)] -= (-1 if x < 0 else 1) #/len(clause)
          #else: mp[abs(x)] += (-1 if x < 0 else 1) #/len(clause)
    if unsatclause == 0: return vs
    for x in mp:
      #if x < 0 and np.random.choice(range((1<<-x))) != 0: continue
      vs[x] = mp[x] >= 0
    print(unsatclause, numvars, len(cnf), sum(len(x) for x in cnf))
def real_sha1():
  charset = {x for x in range(ord('0'), ord('9')+1, 1)} | {x for x in range(ord('A'), ord('Z')+1, 1)} | {x for x in range(ord('a'), ord('z')+1, 1)}
  charset -= {ord(x) for x in 'lnoINO01'}
  h, salt, pw, pwlen = ["53e5e63cb55ccf591b1ecc5d34c72e559f52908a"], ["f78d0356f47737af"], "", 14
  #h, salt, pw, pwlen = ["53e5e63cb55ccf591b1ecc5d34c72e559f52908a", "2651500d4459a50803d81b71767e8391c706cfc3", "6f98a8d528085bb13cd94f3257f05c6f55ac0cd3", "65712e6fd2afa1c840cc23bc84fc2cdebb532ed1"], ["f78d0356f47737af", "ebbd67f137092509", "100642d5ce238b19", "2b489229036f2701"], "", 12
  #h, salt, pw, pwlen = ["53e5e63cb55ccf591b1ecc5d34c72e559f52908a", "2651500d4459a50803d81b71767e8391c706cfc3", "6f98a8d528085bb13cd94f3257f05c6f55ac0cd3", "65712e6fd2afa1c840cc23bc84fc2cdebb532ed1"], ["f78d0356f47737af", "ebbd67f137092509", "100642d5ce238b19", "2b489229036f2701"], "", 14
  #h, salt, pw, pwlen = ["f29f55f07c043ad34b3de150501535f44424edad"], ["c41639792846e456"], "7JpT48a7Y2fv"[:-2], 2
  #h, salt, pw, pwlen = ["f29f55f07c043ad34b3de150501535f44424edad", "53e5e63cb55ccf591b1ecc5d34c72e559f52908a"], ["c41639792846e456", "f78d0356f47737af"], "7JpT48a7Y2fv"[:-2], 2
  saltpre = bytes.fromhex("50617373776f7264436865636b48617368")
  M = [saltpre + bytes.fromhex(x) + bytes(pw, "utf_16_le") for x in salt]
  #h = [sha1(bytearray(M))]; print(h)
  (cnf, varmap, submap, _), recoverbits, saltvars = password_hash_to_sat(h, pwlen, charset, SHA1_hashinfo[:2], M, utf16le=True)
  #flip_sat(cnf); assert False
  print(len(cnf), max(abs(x) for clause in cnf for x in clause))
  solved_vars, elimvars, cnfred = reduce_sat(cnf)
  cnf, varmap, _ = renumber_sat(cnfred, varmap, None)
  print(solved_vars, elimvars, len(solved_vars), len(elimvars), len(cnf))
  cnf_to_dimacs_file(cnf, "QuboTests/sha1.cnf", ["Solution: bits_to_integer(" + ",".join(str(x if x in (False, True) else varmap[x[0]]) for x in recoverbits) + f").to_bytes({pwlen*2}, 'little')",
    "def bits_to_integer(b): return sum(int(x)*(1<<i) for i, x in enumerate(b))"])
  #sat, sol = do_pysat(cnf, solver="glucose421")
  #import numpy as np
  #bitpatterns = {varmap[z]: 0 for z in varmap}
  #for i in range(4096):
  #  samplepw = np.random.choice(list(charset), pwlen)
  #  solmap = wff_submap_to_sol({x[0]: y for x, y in zip(recoverbits, (q for z in samplepw for q in integer_to_bits(z.item(), 16))) if not x in (True, False)}, submap)
  #  for x in solmap:
  #    if not solmap[x] or not x in varmap: continue
  #    bitpatterns[varmap[x]] += 1
  #print({x: bitpatterns[x] for x in bitpatterns if bitpatterns[x] <= 4096*30//100 or bitpatterns[x] >= 4096*70//100})
  #sat, sol = do_pycryptosat(cnf, [-x if bitpatterns[x] <= 4096*25//100 else x for x in bitpatterns if (bitpatterns[x] <= 4096*30//100 or bitpatterns[x] >= 4096*70//100)])
  sat, sol = do_pycryptosat(cnf)
  #sat, sol = do_ortoolscpsat(cnf)
  if sat:
    #print([sol[abs(s)] == (s >= 0) for s in solved_vars])
    print("Password recovered:", bits_to_integer([x if x in (False, True) else sol[varmap[x[0]]] for x in recoverbits]).to_bytes(pwlen*2, 'little'))
def get_sha256_params():
  return (0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19), [
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
      0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
      0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
      0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
      0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
      0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
      0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
      0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2]
def sha256(M):
  (h0, h1, h2, h3, h4, h5, h6, h7), k = get_sha256_params()
  ml = len(M)*8
  M.append(0x80) #append the 1 bit
  rem = (56-len(M)) % 64
  while rem != 0:
    M.append(0); rem-=1
  M += ml.to_bytes(8, 'big')
  chunks = len(M) // 64
  for chunk in range(chunks):
    w = [int.from_bytes(M[chunk*64+i*4:chunk*64+i*4+4], 'big') for i in range(16)]
    for i in range(16, 64):
      s0 = rightrotate(w[i-15], 7) ^ rightrotate(w[i-15], 18) ^ (w[i-15] >> 3)
      s1 = rightrotate(w[i-2], 17) ^ rightrotate(w[i-2], 19) ^ (w[i-2] >> 10)
      w.append((w[i-16] + s0 + w[i-7] + s1) & 0xFFFFFFFF)
    a, b, c, d, e, f, g, h = h0, h1, h2, h3, h4, h5, h6, h7
    for i in range(64):
      S1 = rightrotate(e, 6) ^ rightrotate(e, 11) ^ rightrotate(e, 25)
      ch = (e & f) ^ (~e & g)
      temp1 = (h + S1 + ch + k[i] + w[i]) & 0xFFFFFFFF
      S0 = rightrotate(a, 2) ^ rightrotate(a, 13) ^ rightrotate(a, 22)
      maj = (a & b) ^ (a & c) ^ (b & c)
      temp2 = (S0 + maj) & 0xFFFFFFFF
      h, g, f, e, d, c, b, a = g, f, e, (d + temp1) & 0xFFFFFFFF, c, b, a, (temp1 + temp2) & 0xFFFFFFFF
    h0, h1, h2, h3 = (h0 + a) & 0xFFFFFFFF, (h1 + b) & 0xFFFFFFFF, (h2 + c) & 0xFFFFFFFF, (h3 + d) & 0xFFFFFFFF
    h4, h5, h6, h7 = (h4 + e) & 0xFFFFFFFF, (h5 + f) & 0xFFFFFFFF, (h6 + g) & 0xFFFFFFFF, (h7 + h) & 0xFFFFFFFF
  return (h0.to_bytes(4, 'big') + h1.to_bytes(4, 'big') + h2.to_bytes(4, 'big') + h3.to_bytes(4, 'big') +
          h4.to_bytes(4, 'big') + h5.to_bytes(4, 'big') + h6.to_bytes(4, 'big') + h7.to_bytes(4, 'big')).hex() #output in little endian
def sha256_cnf(M, usemarkers=True, merkledamgard=True, block_size=6):
  hs, k = get_sha256_params()
  h0, h1, h2, h3, h4, h5, h6, h7 = [integer_to_bits(x, 32) for x in hs]  
  ml = len(M)
  if merkledamgard:
    assert ml % 8 == 0
    M.extend(integer_to_bits(0x80, 8)) #append the 1 bit
    rem = (448-len(M)) % 512
    while rem != 0:
      M.append(get_false()); rem-=1
    M.extend(bits_swap_endian(integer_to_bits(ml, 64)))
  else: assert ml % 512 == 0
  chunks = len(M) // 512
  for chunk in range(chunks):
    w = [bits_swap_endian(M[chunk*512+i*32:chunk*512+i*32+32]) for i in range(16)]
    for i in range(16, 64):
      if False and usemarkers:
        s0 = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(rightrotate_cnf(w[i-15], 7), rightrotate_cnf(w[i-15], 18), w[i-15][3:] + [get_false()]*3)]
        s1 = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(rightrotate_cnf(w[i-2], 17), rightrotate_cnf(w[i-2], 19), w[i-2][10:] + [get_false()]*10)]
      else:
        s0 = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, rightrotate_cnf(w[i-15], 7), rightrotate_cnf(w[i-15], 18)), w[i-15][3:] + [get_false()]*3))
        s1 = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, rightrotate_cnf(w[i-2], 17), rightrotate_cnf(w[i-2], 19)), w[i-2][10:] + [get_false()]*10))
      w.append(multiadd([w[i-16], w[i-7], s0, s1], 32, usemarkers, block_size=block_size))
    a, b, c, d, e, f, g, h = h0, h1, h2, h3, h4, h5, h6, h7
    for i in range(64):
      if False and usemarkers:
        S1 = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(rightrotate_cnf(e, 6), rightrotate_cnf(e, 11), rightrotate_cnf(e, 25))]
        ch = [logicmarker([nary_func_to_num(lambda a, b, c: a&b ^ (1-a)&c, 3)], [x[0], x[1], x[2]])[0] for x in zip(e, f, g)]
      else:
        S1 = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, rightrotate_cnf(e, 6), rightrotate_cnf(e, 11)), rightrotate_cnf(e, 25)))
        if True: ch = [qubologicmarker(*qubo_formula_lib[TERNARYSELECTION], x, [(TERNARYSELECTION,)], [lambda a,b,c: or_(and_(a,b),cnimplies(a,c))])[0] for x in zip(e, f, g)]
        else: ch = binary_apply(xor, binary_apply(and_, e, f), binary_apply(cnimplies, e, g))
      temp1 = [integer_to_bits(k[i], 32), w[i], h, S1, ch] #massive increase in clauses for slightly less variables
      #temp1 = [multiadd([integer_to_bits(k[i], 32), w[i], h, S1, ch], 32, usemarkers)]
      if False and usemarkers:
        S0 = [logicmarker([nary_func_to_num(lambda a, b, c: a ^ b ^ c, 3)], [x[0], x[1], x[2]])[0] for x in zip(rightrotate_cnf(a, 2), rightrotate_cnf(a, 13), rightrotate_cnf(a, 22))]
        maj = [logicmarker([nary_func_to_num(lambda a, b, c: a&b^a&c^b&c, 3)], [x[0], x[1], x[2]])[0] for x in zip(a, b, c)]
      else:
        S0 = unary_apply(multi_input_reduce, binary_apply(xor, binary_apply(xor, rightrotate_cnf(a, 2), rightrotate_cnf(a, 13)), rightrotate_cnf(a, 22)))
        if True: maj = [qubologicmarker(*qubo_formula_lib[MAJORITY], x, [(MAJORITY,)], [lambda a,b,c: or_(or_(and_(a,b), and_(a,c)), and_(b,c))])[0] for x in zip(a, b, c)]
        else: maj = binary_apply(xor, binary_apply(xor, binary_apply(and_, a, b), binary_apply(and_, a, c)), binary_apply(and_, b, c))
      temp2 = [S0, maj]
      h, g, f, e, d, c, b, a = g, f, e, multiadd(temp1 + [d], 32, usemarkers, block_size=block_size), c, b, a, multiadd(temp1 + temp2, 32, usemarkers, block_size=block_size)
    h0, h1, h2, h3 = multiadd([h0, a], 32, usemarkers, block_size=block_size), multiadd([h1, b], 32, usemarkers, block_size=block_size), multiadd([h2, c], 32, usemarkers, block_size=block_size), multiadd([h3, d], 32, usemarkers, block_size=block_size)
    h4, h5, h6, h7 = multiadd([h4, e], 32, usemarkers, block_size=block_size), multiadd([h5, f], 32, usemarkers, block_size=block_size), multiadd([h6, g], 32, usemarkers, block_size=block_size), multiadd([h7, h], 32, usemarkers, block_size=block_size)
  return (bits_swap_endian(h0) + bits_swap_endian(h1) + bits_swap_endian(h2) + bits_swap_endian(h3) +
          bits_swap_endian(h4) + bits_swap_endian(h5) + bits_swap_endian(h6) + bits_swap_endian(h7)) #output in little endian
def bitcoin_get_target(nCompact):
  nSize = nCompact >> 24
  nWord = nCompact & 0x007fffff
  if nSize <= 3: nWord >>= 8 * (3 - nSize)
  else: nWord <<= 8 * (nSize - 3)
  return nWord
#https://github.com/bitcoin/bitcoin/blob/master/src/bitcoin-util.cpp grind_task
def bitcoin_mine(version, prev_block, merkle_root, timestamp, bits, nonce):
  target = bitcoin_get_target(bits)
  M = version.to_bytes(4, 'little') + prev_block.to_bytes(32, 'little') + merkle_root.to_bytes(32, 'little') + timestamp.to_bytes(4, 'little') + bits.to_bytes(4, 'little')
  salt = [z for x in M for z in integer_to_bits(x, 8)]
  target_bits = [z for x in target.to_bytes(32, 'little') for z in integer_to_bits(x, 8)]
  recoverbits = [make_sym('m' + str(idx)) for idx in range(32)]
  wff = lte_cnf(sha256_cnf(sha256_cnf(salt + recoverbits)), target_bits)
  cnf, varmap, submap, formmaps = wff_to_cnf(wff)
  print(len(cnf), max(abs(x) for clause in cnf for x in clause))
  #solved_vars, elimvars, cnfred = reduce_sat(cnf)
  #cnf, varmap, formmaps = renumber_sat(cnfred, varmap, formmaps)
  #print(solved_vars, elimvars, len(solved_vars), len(elimvars), len(cnf))
  secret = [z for x in nonce.to_bytes(4, 'little') for z in integer_to_bits(x, 8)]
  solmap = wff_submap_to_sol({x[0]: y for x, y in zip(recoverbits, secret) if not x in (True, False)}, submap)
  assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
  bqm3, const3, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)])
  print(len(bqm3), const3, len(varmapq))
  solmapq = qubo_submap_to_sol(solmap, submapq)
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring, qubo_energy_func_quadratic
  import numpy as np
  Q, h_qubo, variable_map = get_Q_from_BQM( bqm3 )
  Q = Q + np.diag(h_qubo)
  revmap = {variable_map[k]: k for k in variable_map}
  solution = np.array([solmapq[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
  print(qubo_energy_func_quadratic(Q, const3, solution), np.sum(solution).astype(np.uint64))
  bqm_to_qubo_file(bqm3, variable_map, "QuboTests/bitcoin-" + md5(bytearray(M)) + ".qubo",
                   [f"SHA256(SHA256({M.hex()}+nonce))<={hex(target)} nonce is 32-bits",
                    "Nonce Solution: " + hex(nonce), "MIN problem, Optimal Energy: " + str(-const3),
                    f"Nonce Values: {[x if x in (False, True) else 'x['+str(variable_map[x[0]])+']' for x in recoverbits]}"])
  with open("QuboTests/bitcoin-" + md5(bytearray(M)) + ".sol", 'w') as f:
    f.write(qubo_sol_tobitstring(solution))

def reverse_int_endianness(x):
  return int.from_bytes(x.to_bytes(32, 'little'), 'big')
#https://en.bitcoin.it/wiki/Genesis_block
genesis_block = (1, 0, 0X4A5E1E4BAAB89F3A32518A88C31BC87F618F76673E2CC77AB2127B7AFDEDA33B, 0x495FAB29, 0x1D00FFFF, 0x7C2BAC1D,
  (1, 1, (1, (0xFFFFFFFF, 0x4D, 0x04FFFF001D0104455468652054696D65732030332F4A616E2F32303039204368616E63656C6C6F72206F6E206272696E6B206F66207365636F6E64206261696C6F757420666F722062616E6B73, 0xFFFFFFFF),
    1, (5000000000, 0x43, 0x4104678AFDB0FE5548271967F1A67130B7105CD6A828E03909A67962E0EA1F61DEB649F6BC3F4CEF38C4F35504E51EC112DE5C384DF7BA0B8D578A4C702B6BF11D5FAC)), 0))

def bitcoin_block_test():
  version, prev_block, merkle_root, timestamp, bits, nonce, transaction_block = genesis_block
  number_of_transactions, transaction_version, inpoutp, lock_time = transaction_block
  inputs, inp, outputs, outp = inpoutp
  prev_output, script_length, script_signature, sequence = inp
  bitcoin_amount, pk_script_length, pk_script = outp
  oracle = bytes.fromhex("0101000000010000000000000000000000000000000000000000000000000000000000000000FFFFFFFF4D04FFFF001D0104455468652054696D65732030332F4A616E2F32303039204368616E63656C6C6F72206F6E206272696E6B206F66207365636F6E64206261696C6F757420666F722062616E6B73FFFFFFFF0100F2052A01000000434104678AFDB0FE5548271967F1A67130B7105CD6A828E03909A67962E0EA1F61DEB649F6BC3F4CEF38C4F35504E51EC112DE5C384DF7BA0B8D578A4C702B6BF11D5FAC00000000")
  tx = (number_of_transactions.to_bytes(1, 'little') + #each transaction starts after this
    transaction_version.to_bytes(4, 'little') +
    inputs.to_bytes(1, 'little') + prev_output.to_bytes(36, 'big') + script_length.to_bytes(1, 'little') + script_signature.to_bytes(script_length, 'big') + sequence.to_bytes(4, 'little') +
    outputs.to_bytes(1, 'little') +  bitcoin_amount.to_bytes(8, 'little') + pk_script_length.to_bytes(1, 'little') + pk_script.to_bytes(pk_script_length, 'big') +
    lock_time.to_bytes(4, 'little'))
  assert tx == oracle, (tx, oracle)
  tx = tx[1:]
  assert int.from_bytes(bytes.fromhex(sha256(bytearray(bytes.fromhex(sha256(bytearray(tx)))))), 'little') == merkle_root, (sha256(bytearray(bytes.fromhex(sha256(bytearray(tx))))), hex(merkle_root))
  gen_block = version.to_bytes(4, 'little') + prev_block.to_bytes(32, 'little') + merkle_root.to_bytes(32, 'little') + timestamp.to_bytes(4, 'little') + bits.to_bytes(4, 'little') + nonce.to_bytes(4, 'little')
  #gen_block += (number_of_transactions.to_bytes(1, 'little') + transaction_version.to_bytes(4, 'little') + inp.to_bytes(1, 'little') +
  #  prev_output.to_bytes(36, 'big') + script_length.to_bytes(1, 'little') + script_signature.to_bytes(script_length, 'big') + sequence.to_bytes(4, 'little') +
  #  outputs.to_bytes(1, 'little') + bitcoin_amount.to_bytes(8, 'big') + pk_script_length.to_bytes(1, 'little') + pk_script.to_bytes(pk_script_length, 'big') + lock_time.to_bytes(4, 'little'))
  oracle = bytes.fromhex("0100000000000000000000000000000000000000000000000000000000000000000000003BA3EDFD7A7B12B27AC72C3E67768F617FC81BC3888A51323A9FB8AA4B1E5E4A29AB5F49FFFF001D1DAC2B7C0101000000010000000000000000000000000000000000000000000000000000000000000000FFFFFFFF4D04FFFF001D0104455468652054696D65732030332F4A616E2F32303039204368616E63656C6C6F72206F6E206272696E6B206F66207365636F6E64206261696C6F757420666F722062616E6B73FFFFFFFF0100F2052A01000000434104678AFDB0FE5548271967F1A67130B7105CD6A828E03909A67962E0EA1F61DEB649F6BC3F4CEF38C4F35504E51EC112DE5C384DF7BA0B8D578A4C702B6BF11D5FAC00000000")
  assert gen_block == oracle[:80]
  hashuint256 = int.from_bytes(bytes.fromhex(sha256(bytearray(bytes.fromhex(sha256(bytearray(gen_block[:80])))))), 'little')
  target = bitcoin_get_target(bits)
  assert hashuint256 == 0x000000000019d6689c085ae165831e934ff763ae46a2a6c172b3f1b60a8ce26f
  assert hashuint256 <= target
  bitcoin_mine(version, prev_block, merkle_root, timestamp, bits, nonce)
#bitcoin_block_test(); assert False
#sympy_tseitin_cnf(); assert False
MD5_hashinfo = (16, md5_cnf, "md5", md5)
SHA1_hashinfo = (20, sha1_cnf, "sha1", sha1)
SHA256_hashinfo = (32, sha256_cnf, "sha256", sha256)
def get_hash_instance_qubo(
  hashinfo,
  message,
  merkledamgard=True,
  hashbits=None,
  hashhints=None,
  smallcoeffs=False,
  block_size=None,
  nf_limit=None,
):
  hashlen, hashfunc, hashname, oraclefunc = hashinfo
  if block_size is None: block_size = 1 if smallcoeffs else 6
  if nf_limit is None and smallcoeffs: nf_limit = 13
  h = hashfunc(message, merkledamgard=merkledamgard, block_size=block_size)
  if hashbits is None:
    if hashhints is None:
      cnf, varmap, submap, formmaps, hs = wff_outputs_to_cnf_unconstrained(h)
    else:
      cnf, varmap, submap, formmaps, hs = wff_outputs_to_cnf(
        h, hashhints, constrain=False
      )
  else:
    hs = tuple(bool(bit) for bit in hashbits)
    if len(hs) != hashlen*8:
      raise ValueError(f"{hashname} requires {hashlen*8} fixed digest bits")
    cnf, varmap, submap, formmaps = wff_outputs_to_cnf(h, hs)
  print(len(cnf), max((abs(x) for clause in cnf for x in clause), default=0))
  #solved_vars, elimvars, cnfred = reduce_sat(cnf, no_bve=set().union(*formmaps))
  #print(solved_vars, elimvars, len(solved_vars), len(elimvars), len(cnf))
  #cnf, varmap, formmaps = renumber_sat(cnfred, varmap, formmaps)
  #bqm3, const3, varmap, submapq = max_three_sat_to_qubo([frozenset(x) for x in cnf], {varmap[x]: x for x in varmap}, False)
  bqm3, const3, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)], nf_limit=nf_limit)
  return cnf, varmap, submap, formmaps, bqm3, const3, varmapq, submapq, hs
def test_all_hash():
  for hashinfo in (MD5_hashinfo, SHA1_hashinfo, SHA256_hashinfo):
    hashlen, hashfunc, hashname, oraclefunc = hashinfo
    message = var_to_bits('m', 64*8) #var_to_bits('m', 55*8)
    cnf, varmap, submap, formmaps, bqm3, const3, varmapq, submapq, result = get_hash_instance_qubo(hashinfo, message, merkledamgard=False)
    M = bytes("test", "ascii")
    h = oraclefunc(bytearray(M))
    M += b'\x80' + b'\0'*(55-len(M)) + (len(M)*8).to_bytes(8, 'little' if hashname == "md5" else 'big')
    secret = [z for x in M for z in integer_to_bits(x, 8)]
    hbits = [z for x in bytes.fromhex(h) for z in integer_to_bits(x, 8)]
    solmap = {x[0]: y for x, y in zip(message, secret) if not x in (True, False)}
    solmap.update({x[0]: y for x, y in zip(result, hbits)})
    solmap = wff_submap_to_sol(solmap, submap)
    assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
    print(len(bqm3), const3, len(submapq), len(varmapq))
    solmapq = qubo_submap_to_sol(solmap, submapq)
    from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring, qubo_energy_func_quadratic
    import numpy as np
    Q, h_qubo, variable_map = get_Q_from_BQM( bqm3 )
    Q = Q + np.diag(h_qubo)
    revmap = {variable_map[k]: k for k in variable_map}
    solution = np.array([solmapq[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
    print(Q.shape[0], np.sum(Q != 0), np.sum(Q != 0)/(Q.shape[0]*Q.shape[1]), np.max(np.abs(Q)))
    print(qubo_energy_func_quadratic(Q, const3, solution), np.sum(solution).astype(np.uint64))
#test_all_hash()
#real_hash(MD5_hashinfo); assert False
#real_hash(SHA1_hashinfo); assert False
#real_hash(SHA256_hashinfo); assert False
#test_hash_preimage(MD5_hashinfo); assert False
#real_sha1(); assert False
#test_hash_preimage(SHA1_hashinfo); assert False
#test_hash_preimage(SHA256_hashinfo); assert False
#assert hash_md5(bytes("The quick brown fox jumps over the lazy dog", "ascii")) == "9e107d9d372bb6826bd81d3542a419d6"
#assert md5(bytearray("The quick brown fox jumps over the lazy dog", "ascii")) == "9e107d9d372bb6826bd81d3542a419d6"
#assert hash_sha1(bytes("The quick brown fox jumps over the lazy dog", "ascii")) == "2fd4e1c67a2d28fced849ee1bb76e7391b93eb12"
#assert sha1(bytearray("The quick brown fox jumps over the lazy dog", "ascii")) == "2fd4e1c67a2d28fced849ee1bb76e7391b93eb12"
#assert hash_sha256(bytes("The quick brown fox jumps over the lazy dog", "ascii")) == "d7a8fbb307d7809469ca9abcb0082e4f8d5651e46d3cdb762d02d0bf37c9e592"
#assert sha256(bytearray("The quick brown fox jumps over the lazy dog", "ascii")) == "d7a8fbb307d7809469ca9abcb0082e4f8d5651e46d3cdb762d02d0bf37c9e592"
def test_logicmarkers():
  vs = [make_sym('m' + str(i)) for i in range(8)]
  wff = multiadd([vs, vs[3:] + vs[:3], vs[1:] + vs[:1], [True if i % 2 == 0 else False for i in range(8)]], maxlen=8, usemarkers=False)
  import functools
  cnf, varmap, submap, formmaps = wff_to_cnf(functools.reduce(lambda a, b: logicmarker([nary_func_to_num(lambda a, b: a^b,2)], [a,b])[0], wff))
  for i in range(1<<8):
    solmap = wff_submap_to_sol({x[0]: y for x, y in zip(vs, [True if (1<<j)&i!=0 else False for j in range(8)]) if not x in (True, False)}, submap)
    #print(submap, solmap)
    print(check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap}), bool(bin((i+(((i>>3)|(i<<(8-3)))&0xff)+(((i>>1)|(i<<(8-1)))&0xff)+1+4+16+64)&0xff).count("1")&1))
#test_logicmarkers(); assert False
