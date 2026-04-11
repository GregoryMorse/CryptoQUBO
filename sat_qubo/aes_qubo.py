from .ksat_qubo import *

# AES basis-change matrices (affine<->XOR representation over GF(2^8))
A2X, X2A, X2S, S2X = [0x98, 0xF3, 0xF2, 0x48, 0x09, 0x81, 0xA9, 0xFF], [0x64, 0x78, 0x6E, 0x8C, 0x68, 0x29, 0xDE, 0x60], [0x58, 0x2D, 0x9E, 0x0B, 0xDC, 0x04, 0x03, 0x24], [0x8C, 0x79, 0x05, 0xEB, 0x12, 0x04, 0x51, 0x53]
# AES key schedule round constants (for 128-bit blocks; Rijndael never uses more than 10)
rcon = [
  0x01000000, 0x02000000, 0x04000000, 0x08000000,
  0x10000000, 0x20000000, 0x40000000, 0x80000000,
  0x1B000000, 0x36000000]

def scale_gf2_2(x): return [xor(x[1], x[0]), x[0]]
def square_gf2_2(x): return [x[1], x[0]]
def square_scale_gf2_2(x): return [x[1], xor(x[1], x[0])]
def square_scale_gf2_4(x):
  return square_scale_gf2_2(square_gf2_2(x[:2])) + square_gf2_2(binary_apply(xor, x[2:], x[:2]))
def mul_gf2_2_funcs(j, *args):
  return [lambda x0,x1,y0,y1: bool(x1&y1^x1&y0^x0&y1),
          lambda x0,x1,y0,y1: bool(x1&y0^x0&y1^x0&y0)][j](*args)
def mul_gf2_2(x, y):
  x = unary_apply(multi_input_reduce, x)
  y = unary_apply(multi_input_reduce, y)
  return qubologicmarker(*qubo_formula_lib[MUL_GF2_2], x+y, [(MUL_GF2_2,j) for j in range(2)], None)
  #e = and_(xor(x[1], x[0]), xor(y[1], y[0]))
  #return [xor(and_(x[0], y[0]), e), xor(and_(x[1], y[1]), e)], subidx #bd^bc^ad, bc^ad^ac
def mul_gf2_4(x, y):
  e = mul_gf2_2(binary_apply(xor, x[2:], x[:2]), binary_apply(xor, y[2:], y[:2]))
  e = scale_gf2_2(e)
  c = mul_gf2_2(x[:2], y[:2])
  d = mul_gf2_2(x[2:], y[2:])
  return binary_apply(xor, c, e) + binary_apply(xor, d, e)
def modinv_gf2_2(x): return square_gf2_2(x)
def modinv_gf2_4_funcs(j, *args):
  return [lambda x0, x1, x2, x3: bool(x2^x0&x2^x0&x3^x1&x3^x1&x2&x3),
          lambda x0, x1, x2, x3: bool(x2^x3^x0&x3^x1&x3^x0&x2&x3),
          lambda x0, x1, x2, x3: bool(x0^x0&x2^x1&x2^x1&x3^x0&x1&x3),
          lambda x0, x1, x2, x3: bool(x0^x1^x1&x2^x0&x1&x2^x1&x3)][j](*args)
def modinv_gf2_4(x):
  x = unary_apply(multi_input_reduce, x)
  return qubologicmarker(*qubo_formula_lib[MODINV_GF2_4], x, [(MODINV_GF2_4,j) for j in range(4)], None)
  #e = mul_gf2_2(x[2:], x[:2])
  #e = modinv_gf2_2(binary_apply(xor, scale_gf2_2(square_gf2_2(binary_apply(xor, x[2:], x[:2]))), e))
  #c = mul_gf2_2(e, x[2:])
  #d = mul_gf2_2(e, x[:2])
  #return c + d
def modinv_gf2_8(x):
  x = unary_apply(multi_input_reduce, x)
  e = mul_gf2_4(x[4:], x[:4])
  e = modinv_gf2_4(binary_apply(xor, square_scale_gf2_4(binary_apply(xor, x[4:], x[:4])), e))
  c = mul_gf2_4(e, x[4:])
  d = mul_gf2_4(e, x[:4])
  return c + d
def newbasis_gf2_8(x, b):
  y = [False]*8
  for i in range(7, -1, -1):
    y = binary_apply(xor, y, binary_apply_one(and_, b[i], x[7-i]))
  return y
def aes_s_box(n):
  n = modinv_gf2_8(newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in A2X]))
  n = binary_apply(xor, newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in X2S]), integer_to_bits(0x63, 8))
  return n
def aes_inverse_s_box(n):
  n = modinv_gf2_8(newbasis_gf2_8(binary_apply(xor, n, integer_to_bits(0x63, 8)), [integer_to_bits(x, 8) for x in S2X]))
  return newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in X2A])
def sub_bytes(s):
  for i in range(4):
    for j in range(4): s[i][j] = aes_s_box(s[i][j])
def inv_sub_bytes(s):
  for i in range(4):
    for j in range(4): s[i][j] = aes_inverse_s_box(s[i][j])
def shift_rows(s):
  s[0][1], s[1][1], s[2][1], s[3][1] = s[1][1], s[2][1], s[3][1], s[0][1]
  s[0][2], s[1][2], s[2][2], s[3][2] = s[2][2], s[3][2], s[0][2], s[1][2]
  s[0][3], s[1][3], s[2][3], s[3][3] = s[3][3], s[0][3], s[1][3], s[2][3]
def inv_shift_rows(s):
  s[0][1], s[1][1], s[2][1], s[3][1] = s[3][1], s[0][1], s[1][1], s[2][1]
  s[0][2], s[1][2], s[2][2], s[3][2] = s[2][2], s[3][2], s[0][2], s[1][2]
  s[0][3], s[1][3], s[2][3], s[3][3] = s[1][3], s[2][3], s[3][3], s[0][3]
#xtime = lambda a: (((a << 1) ^ 0x1B) & 0xFF) if (a & 0x80) else (a << 1)
def xtime(a):
  return binary_apply(xor, [get_false()] + a[:-1], binary_apply_one(and_, integer_to_bits(0x1B, 8), a[-1]))
def mix_single_column(a):
  # see Sec 4.1.2 in The Design of Rijndael
  t = binary_apply(xor, binary_apply(xor, a[0], a[1]), binary_apply(xor, a[2], a[3]))
  u = a[0]
  a[0] = binary_apply(xor, binary_apply(xor, a[0], t), xtime(binary_apply(xor, a[0], a[1])))
  a[1] = binary_apply(xor, binary_apply(xor, a[1], t), xtime(binary_apply(xor, a[1], a[2])))
  a[2] = binary_apply(xor, binary_apply(xor, a[2], t), xtime(binary_apply(xor, a[2], a[3])))
  a[3] = binary_apply(xor, binary_apply(xor, a[3], t), xtime(binary_apply(xor, a[3], u)))
def mix_columns(s):
  for i in range(4): mix_single_column(s[i])
def inv_mix_columns(s):
  # see Sec 4.1.3 in The Design of Rijndael
  for i in range(4):
    u = xtime(xtime(binary_apply(xor, s[i][0], s[i][2])))
    v = xtime(xtime(binary_apply(xor, s[i][1], s[i][3])))
    s[i][0] = binary_apply(xor, s[i][0], u)
    s[i][1] = binary_apply(xor, s[i][1], v)
    s[i][2] = binary_apply(xor, s[i][2], u)
    s[i][3] = binary_apply(xor, s[i][3], v)
  mix_columns(s)
def add_round_key(s, k):
  for i in range(4):
    for j in range(4): s[i][j] = binary_apply(xor, s[i][j], k[i][j])
def AES_encrypt_no_tab(inp, k):
  rounds, rk = k
  rk = [[x[24:32], x[16:24], x[8:16], x[0:8]] for x in rk]  
  inpmat = [[inp[i*32:i*32+8], inp[i*32+8:i*32+8*2], inp[i*32+8*2:i*32+8*3], inp[i*32+8*3:i*32+8*4]] for i in range(4)]
  add_round_key(inpmat, rk[:4])
  for i in range(1, rounds):
    sub_bytes(inpmat)
    shift_rows(inpmat)
    mix_columns(inpmat)
    add_round_key(inpmat, rk[4*i:4*i+4])
  sub_bytes(inpmat)
  shift_rows(inpmat)
  add_round_key(inpmat, rk[4*rounds:])
  return [x for y in inpmat for z in y for x in z]
def AES_decrypt_no_tab(inp, k):
  rounds, rk = k
  rk = [[x[24:32], x[16:24], x[8:16], x[0:8]] for x in rk]
  inpmat = [[inp[i*32:i*32+8], inp[i*32+8:i*32+8*2], inp[i*32+8*2:i*32+8*3], inp[i*32+8*3:i*32+8*4]] for i in range(4)]
  add_round_key(inpmat, rk[4*rounds:])
  inv_shift_rows(inpmat)
  inv_sub_bytes(inpmat)
  for i in range(rounds-1, 0, -1):
    add_round_key(inpmat, rk[4*i:4*i+4])
    inv_mix_columns(inpmat)
    inv_shift_rows(inpmat)
    inv_sub_bytes(inpmat)
  add_round_key(inpmat, rk[:4])
  return [x for y in inpmat for z in y for x in z]
def reverse_endianness(x):
  return [x[(i&~7)+7-i%8] for i in range(len(x)-1,-1,-1)]
#Expand the cipher key into the encryption key schedule.
def AES_set_encrypt_key_qubo(userKey, bits):
  assert not userKey is None
  assert bits == 128 or bits == 192 or bits == 256
  if bits == 128: rounds = 10 #44 key dwords
  elif bits == 192: rounds = 12 #52 key dwords
  elif bits == 256: rounds = 14 #60 key dwords
  rk = [None] * ((rounds + 1) * 4)
  rk[0] = reverse_endianness(userKey[0*8:4*8])
  rk[1] = reverse_endianness(userKey[4*8:8*8])
  rk[2] = reverse_endianness(userKey[8*8:12*8])
  rk[3] = reverse_endianness(userKey[12*8:16*8])
  i, r = 0, 0
  if bits == 128:
    while True:
      temp = rk[r+3]
      a = aes_s_box(temp[24:])
      b = aes_s_box(temp[:8])
      c = aes_s_box(temp[8:16])
      d = aes_s_box(temp[16:24])
      rk[r+4] = binary_apply(xor, binary_apply(xor, rk[r+0], a + b + c + d), integer_to_bits(rcon[i], 32))
      rk[r+5] = binary_apply(xor, rk[r+1], rk[r+4])
      rk[r+6] = binary_apply(xor, rk[r+2], rk[r+5])
      rk[r+7] = binary_apply(xor, rk[r+3], rk[r+6])
      i += 1
      if i == 10: return (rounds, tuple(rk))
      r += 4
  rk[4] = reverse_endianness(userKey[16*8:20*8])
  rk[5] = reverse_endianness(userKey[20*8:24*8])
  if bits == 192:
    while True:
      temp = rk[r+5]
      a = aes_s_box(temp[24:])
      b = aes_s_box(temp[:8])
      c = aes_s_box(temp[8:16])
      d = aes_s_box(temp[16:24])      
      rk[r+6] = binary_apply(xor, binary_apply(xor, rk[r+0], a + b + c + d), integer_to_bits(rcon[i], 32))
      rk[r+7] = binary_apply(xor, rk[r+1], rk[r+6])
      rk[r+8] = binary_apply(xor, rk[r+2], rk[r+7])
      rk[r+9] = binary_apply(xor, rk[r+3], rk[r+8])
      i += 1
      if i == 8: return (rounds, tuple(rk))
      rk[r+10] = binary_apply(xor, rk[r+4], rk[r+9])
      rk[r+11] = binary_apply(xor, rk[r+5], rk[r+10])
      r += 6
  rk[6] = reverse_endianness(userKey[24*8:28*8])
  rk[7] = reverse_endianness(userKey[28*8:32*8])
  if bits == 256:
    while True:
      temp = rk[r+7]
      a = aes_s_box(temp[24:])
      b = aes_s_box(temp[:8])
      c = aes_s_box(temp[8:16])
      d = aes_s_box(temp[16:24])      
      rk[r+8] = binary_apply(xor, binary_apply(xor, rk[r+0], a + b + c + d), integer_to_bits(rcon[i], 32))
      rk[r+9] = binary_apply(xor, rk[r+1], rk[r+8])
      rk[r+10] = binary_apply(xor, rk[r+2], rk[r+9])
      rk[r+11] = binary_apply(xor, rk[r+3], rk[r+10])
      i += 1
      if i == 7: return (rounds, tuple(rk))
      temp = rk[r+11]
      a = aes_s_box(temp[:8])
      b = aes_s_box(temp[8:16])
      c = aes_s_box(temp[16:24])
      d = aes_s_box(temp[24:])
      rk[r+12] = binary_apply(xor, rk[r+4], a + b + c + d)
      rk[r+13] = binary_apply(xor, rk[r+5], rk[r+12])
      rk[r+14] = binary_apply(xor, rk[r+6], rk[r+13])
      rk[r+15] = binary_apply(xor, rk[r+7], rk[r+14])
      r += 8
  return rounds, tuple(rk)
from Crypto.Cipher import AES
def pad(s):
  return s + bytes((AES.block_size - len(s) % AES.block_size) * [AES.block_size - len(s) % AES.block_size])
def unpad(s):
  return s[:-ord(s[len(s)-1:])]
def aes_encrypt(data, key, pad=False):
  if pad: data = pad(data)
  cipher = AES.new(key, AES.MODE_ECB)
  return cipher.encrypt(data)
def aes_decrypt(data, key, pad=False):
  cipher = AES.new(key, AES.MODE_ECB)
  if pad: return unpad(cipher.decrypt(data))
  else: return cipher.decrypt(data)
def modinv_gf2_4_to_bqm(bqm, const, submap, subidx, x, z):
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: invgf2_4[8*a+4*b+2*c+d]==8*e*4*f+2*g+h, 8, 1)); assert False #s=Or(And(~h, ~g, ~f, ~d, ~c, ~b, ~a), And(~h, ~g, ~e, ~d, ~c, ~b, ~a))
  coeffs = [32, -13, 31, 73, 0, -3, 0, -17, 21, -49, -32, 65, 10, -59, -38, -13, -19, 26, 4, -9, 2, 26, -58, -12, 38, 18, -59, -8, 0, -20, 14, -27, 0, -6, 0, 54, 0, 32, 0, -72, 59, 10, 59, 75, -28, 28]
  return ilp_to_bqm(bqm, const, submap, subidx, x+z, coeffs, [nary_func_to_num(lambda a,b,c,d,e,f,g,h: (1-a)&(1-b)&(1-g)&(1-h)&((1-c)&(1-d)&(1-e)&(1-f)|c&d&e&(1-f)|(1-c)&d&(1-e)&f), 8)])
  #invgf2_4 = [0x0, 0xC, 0x8, 0x4, 0x3, 0xA, 0x7, 0x6, 0x2, 0xD, 0x5, 0xE, 0x1, 0x9, 0xB, 0xF]
  #print([anf_to_formula(x, 4) for x in s_box_to_anf(invgf2_4, 4)])
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: invgf2_4[a+2*b+4*c+8*d]==e+2*f+4*g+8*h, 8, 1)); assert False #s=Or(And(~h, ~g, f, ~e, d, ~c, ~b, ~a), And(~h, ~g, ~f, e, d, c, ~b, ~a), And(~h, ~g, ~f, ~e, ~d, ~c, ~b, ~a))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: invgf2_4[a+2*b+4*c+8*d]==e+2*f+4*g+8*h, 8, [[lambda a,b,c,d,e,f,g,h: (1-a)&(1-b)&(1-g)&(1-h)&((1-c)&(1-d)&(1-e)&(1-f)|c&d&e&(1-f)|(1-c)&d&(1-e)&f)]])); assert False
def mul_gf2_2_to_bqm(bqm, const, submap, subidx, x, y, z):
  coeffs = [4, 0, 0, 0, 3, 17, -4, 0, -3, -4, 6, 1, 4, 2, -7, 0, -2, -10, 2, -5, -4, 8, -7, 11, -7, -8, 0, -15, 13, 5, 9, 10, -18, 11, 11, -17, 0]
  return ilp_to_bqm(bqm, const, submap, subidx, x+y+z, coeffs, [nary_func_to_num(lambda a,b,c,d,e,f: (1-a)&b&(1-c)&d&e&(1-f)|a&(1-b)&(1-c)&d&e&f|a&b&(1-c)&d&(1-e)&f, 6), nary_func_to_num(lambda a,b,c,d,e,f: a&(1-b)&c&(1-d)&(1-e)&f|a&(1-b)&(1-c)&d&e&f|a&(1-b)&(1-c)&(1-d)&(1-e)&(1-f)|a&b&(1-c)&d&(1-e)&f, 6)])
  #custsum = lambda a,b,c,d,e,f: 8*a+4*b+2*c+d
  #Xor(Or(And(~f, e, d, ~c, b, ~a), And(f, e, d, ~c, ~b, a), And(f, ~e, d, ~c, b, a)), 0), Xor(Or(And(f, ~e, ~d, c, ~b, a), And(f, e, d, ~c, ~b, a), And(~f, ~e, ~d, ~c, ~b, a), And(f, ~e, d, ~c, b, a)), 0)]
  #mulgffunc = lambda a,b,c,d,e,f: (b&d^b&c^a&d==e) & (b&c^a&d^a&c==f)
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j: mulgffunc(a^c, b^d, e^g, f^h, i, j), 10, 2, subparts={x: custsum(*int_to_bits(x,10)) for x in range(1<<10)})); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: (b&d^b&c^a&d==e) & (b&c^a&d^a&c==f), 6, 2, subparts={x: custsum(*int_to_bits(x,6)) for x in range(1<<6)})); assert False
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f: (b&d^b&c^a&d==e) & (b&c^a&d^a&c==f), 6, 2)); assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: (b&d^b&c^a&d==e) & (b&c^a&d^a&c==f), 6, [[lambda a,b,c,d,e,f: (1-a)&b&(1-c)&d&e&(1-f)|a&(1-b)&(1-c)&d&e&f|a&b&(1-c)&d&(1-e)&f,
  #    lambda a,b,c,d,e,f: a&(1-b)&c&(1-d)&(1-e)&f|a&(1-b)&(1-c)&d&e&f|a&(1-b)&(1-c)&(1-d)&(1-e)&(1-f)|a&b&(1-c)&d&(1-e)&f]]))
def kahn_topo(g):
  gpred = {x: set() for x in g}
  for x in g:
    for y in g[x]: gpred[y].add(x)
  L, S = [], {x for x in gpred if len(gpred[x]) == 0}
  while len(S) != 0:
    n = S.pop()
    L.append(n)
    for m in g[n]:
      gpred[m].remove(n)
      if len(gpred[m]) == 0: S.add(m)
  assert all(len(gpred[x]) == 0 for x in gpred)
  return L
def simplify_xor_system(submap):
    if len(submap) == 0: return submap
    resubmap, submapitems, processed = [], [k for k in submap], set.union(*(set(x[1][1][1]) if len(x)==2 else {x[1][0]} if len(x)==1 else set(x[1][1:]) for x in submap)) - set.union(*(set(x[0]) if len(x)==2 else {x[0]} for x in submap))
    while len(submapitems) != 0:
      tuples, tosort, toremove = [], [], []
      for i in range(len(submapitems)):
        x = submapitems[i]
        if len(x) == 2: newvs, vs = set(x[0]), set(x[1][1][1])
        elif len(x) == 1: newvs, vs = {x[0]}, {x[1][0]} 
        else: newvs, vs = {x[0]}, set(x[1][1:])
        if vs.issubset(processed):
          if len(x) != 2 or not x[1][0] in (MULTIXOR, MULTIXNOR):
            tuples.append((newvs, submapitems[i])); toremove.append(i)
          else: tosort.append((newvs, submapitems[i])); toremove.append(i)
      #print(len(tuples), len(tosort))
      for x, val in tuples: resubmap.append(val); processed |= x
      #for x, val in sorted(tosort, reverse=False, key=lambda z: len(z[0])):
      #for x, val in sorted(tosort, reverse=True, key=lambda z: sum(2*len(z[1][1][1][1].intersection(q[1][1][1][1])) - len(z[1][1][1][1]) for q in tosort)):
      g = {i: set() for i in range(len(tosort))} #build dependency graph for topological sort as we have a partial ordering
      for i, z in enumerate(tosort):
        for j, q in enumerate(tosort):
          if j <= i: continue
          ls, lz, lq = len(z[1][1][1][1].intersection(q[1][1][1][1])), len(z[1][1][1][1]), len(q[1][1][1][1]) 
          if 2*ls > lz and 2*ls > lq:
            if lz != lq: g[j if lq > lz else i].add(i if lq > lz else j)
          elif 2*ls > lz: g[j].add(i)
          elif 2*ls > lq: g[i].add(j)
      for i in reversed(kahn_topo(g)):
        x, val = tosort[i]
        resubmap.append(val); processed |= x
      for i in reversed(toremove): submapitems.pop(i)
    submap = resubmap
    resubmap, submapitems, chkidxs = [], [k for k in submap], []    
    for i, x in enumerate(submapitems):
      if len(x) != 2 or not x[1][0] in (MULTIXOR, MULTIXNOR):
        resubmap.append(x)
      else:
        newx, xtype = x[1][1][1], x[1][0]
        while True:
          chkall = list(filter(lambda z: z[1]>0, ((z, 2*len(z[1].intersection(newx))-len(z[1])) for z in chkidxs)))
          z = max(chkall, default=None, key=lambda z: z[1])
          if z is None: break
          s = z[0][1].intersection(newx)
          if z[0][0] == MULTIXNOR: xtype = MULTIXNOR if xtype == MULTIXOR else MULTIXOR
          newx = frozenset((newx - s) | (z[0][1] - s))
        resubmap.append((x[0], (xtype, (x[1][1][0], newx))))
        chkidxs.append((x[1][0], x[1][1][1] | {x[0][0]}))
        chkidxs.append((xtype, newx | {x[0][0]}))
        """
        allsets = {}
        for j, z in enumerate(submapitems[i+1:]):
          z, _ = z
          if not isinstance(z, tuple):
            assert not newx.issubset(z), (newx, z)
            if z.issubset(newx):
              #resubmap[z] = submapitems[i+1+j][1][0]
              #newx = frozenset((newx-z) | {submapitems[i+1+j][1][0]})
              print(newx, z) #assert False, (newx, z)
              continue
            s = frozenset(z.intersection(newx))
            if len(s) >= 2:
              if not s in allsets: allsets[s] = set()
              allsets[s].add(i+1+j)
        process = list(allsets)
        while len(process) != 0:
          nextprocess = []
          for i, z in enumerate(process):
            lz = len(z)
            for y in process[i+1:]:
              s = z.intersection(y); ls = len(s)
              if ls >= 2:
                s = frozenset(s)
                if not s in allsets: allsets[s] = set(); nextprocess.append(s)
                if ls != lz: allsets[s] |= allsets[z]
                if ls != len(y): allsets[s] |= allsets[y]
          process = nextprocess
        #print(len(allsets))
        process = list(sorted(allsets, reverse=False, key=lambda s: len(s)))
        while len(process) != 0:
          s = process.pop(0)
          if len(s) < 2: continue
          ls, lx, lz = len(s-{True}), len(newx-{True}), [len(submapitems[z][0]-{True}) for z in allsets[s]]
          if lx.bit_length()-1 + sum(z.bit_length()-1 for z in lz) > 1+ls.bit_length()-1 + (lx-ls+1).bit_length()-1 + sum((z-ls+1).bit_length()-1 for z in lz):
            resubmap[s] = make_sym('s' + str(subidx)); subidx += 1
            newx = frozenset((newx - s) | {resubmap[s][0]})
            print(newx, s, resubmap[frozenset(s)], lx.bit_length()-1 + sum(z.bit_length()-1 for z in lz), 1+ls.bit_length()-1 + (lx-ls+1).bit_length()-1 + sum((z-ls+1).bit_length()-1 for z in lz))
            for z in allsets[s]: submapitems[z] = (frozenset((submapitems[z][0]-s)|{resubmap[s][0]}), submapitems[z][1]) 
            #for k in allsets:
            #  if s.issubset(k):
            #    for z in allsets[k]: submapitems[z] = (frozenset((submapitems[z][0]-s)|{resubmap[s][0]}), submapitems[z][1])
            del allsets[s]
            allsets = {frozenset((k-s) | ({resubmap[s][0]} if s.issubset(k) else set())): allsets[k] for k in allsets}
            process = list(sorted(allsets, reverse=False, key=lambda s: len(s)))
            #break
        resubmap[newx] = val
        """
    return resubmap
def get_aes_qubo(keysize, is_enc, M, key):
    oracle = aes_encrypt(M, key) if is_enc else aes_decrypt(M, key)
    res =  [y for x in oracle for y in integer_to_bits(x, 8)]
    datasub = [y for x in M for y in integer_to_bits(x, 8)]
    #datasub = var_to_bits('m', 128)
    keysub = var_to_bits('k', keysize)
    k = AES_set_encrypt_key_qubo(keysub, keysize)
    r = AES_encrypt_no_tab(datasub, k) if is_enc else AES_decrypt_no_tab(datasub, k)
    #wff = multi_input_reduce(all_(unary_apply(multi_input_reduce, binary_apply(equal_, r, res))))    
    wff = all_(unary_apply(multi_input_reduce, binary_apply(equal_, r, res)))
    cnf, varmap, submap, formmaps = wff_to_cnf(wff)
    print(len(cnf), max(abs(x) for clause in cnf for x in clause))
    solmap = {k[0]: v for k, v in zip(keysub, [y for x in key for y in integer_to_bits(x, 8)])}
    #solmap.update({k[0]: v for k, v in zip(datasub, [y for x in M for y in integer_to_bits(x, 8)])})
    solmap = wff_submap_to_sol(solmap, submap)
    assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
    bqm, const, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)])
    solmap = qubo_submap_to_sol(solmap, submapq)
    from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring, qubo_energy_func_quadratic
    import numpy as np
    Q, h_qubo, variable_map = get_Q_from_BQM( bqm )
    Q = Q + np.diag(h_qubo)
    revmap = {variable_map[k]: k for k in variable_map}
    solution = np.array([solmap[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
    print(Q.shape[0], np.sum(Q != 0), np.sum(Q != 0)/(Q.shape[0]*Q.shape[1]), np.max(np.abs(Q)))
    print(qubo_energy_func_quadratic(Q, const, solution), np.sum(solution).astype(np.uint64))
    bqm_to_qubo_file(bqm, variable_map, "QuboTests/AES" + str(keysize) + "-" + M.hex() + "-" + key.hex() + ".qubo",
                     [f"AES{keysize}({M}, key)=={oracle.hex()}",
                      "Key Solution: " + str(key, 'ascii'), "MIN problem, Optimal Energy: " + str(-const),
                      f"Key Values: bits_to_integer({[x if x in (False, True) else 'x['+str(variable_map[x[0]])+']' for x in keysub]}).to_bytes({keysize//8}, 'little')",
                      "def bits_to_integer(b): return sum(int(x)*(1<<i) for i, x in enumerate(b))"])
    with open("QuboTests/AES" + str(keysize) + "-" + M.hex() + "-" + key.hex() + ".sol", 'w') as f:
      f.write(qubo_sol_tobitstring(solution))
    do_qbsolvq("QuboTests/AES" + str(keysize) + "-" + M.hex() + "-" + key.hex() + ".qubo", const)
#get_aes_qubo(128, True, b'Hello world!!!!\x00', b'abcdefghijklmnopabcdefghijklmnop'[:128//8]); assert False
def aes_qubo(keysize, is_enc):
    #AES-128 has 40+160 S-boxes and each requires 12 mulinv_gf2_2 (3 AND gates each, or alternatively 4 input substitutions, 2 output substitutions, 2 helper substitutions) 
    keysub = var_to_bits('k', keysize) #[y for x in key for y in integer_to_bits(x, 8)]
    datasub = var_to_bits('m', 128) #[y for x in data for y in integer_to_bits(x, 8)]
    k = AES_set_encrypt_key_qubo(keysub, keysize)
    #k = (k[0], [unary_apply(multi_input_reduce, x) for x in k[1]])
    r = AES_encrypt_no_tab(datasub, k) if is_enc else AES_decrypt_no_tab(datasub, k)
    res = var_to_bits('r', 128)
    wff = multi_input_reduce(all_(unary_apply(multi_input_reduce, binary_apply(equal_, r, res))))
    cnf, varmap, submap, formmaps = wff_to_cnf(wff)
    print(len(cnf), max(abs(x) for clause in cnf for x in clause))
    bqm, const, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)])
    return bqm, const, cnf, varmap, submap, submapq, keysub, datasub, res
def aes_submap_to_sol(submap, keysub, datasub, key, data):
    import functools, operator
    solmap = {k[0]: v for k, v in zip(keysub, [y for x in key for y in integer_to_bits(x, 8)])}
    solmap.update({k[0]: v for k, v in zip(datasub, [y for x in data for y in integer_to_bits(x, 8)])})
    for x in submap:
      if isinstance(x, tuple): #(b&d^b&c^a&d==e) & (b&c^a&d^a&c==f)
        if len(x) == 2:
          e = solmap[submap[x][0][0][0]] & solmap[submap[x][1][1][0]] ^ solmap[submap[x][0][1][0]] & solmap[submap[x][1][0][0]]
          solmap[x[0]] = e ^ solmap[submap[x][0][1][0]] & solmap[submap[x][1][1][0]] 
          solmap[x[1]] = e ^ solmap[submap[x][0][0][0]] & solmap[submap[x][1][0][0]]
          #e = (solmap[submap[x][0][1][0]] ^ solmap[submap[x][0][0][0]]) & (solmap[submap[x][1][1][0]] ^ solmap[submap[x][1][0][0]])
          #solmap[x[0]] = e ^ solmap[submap[x][0][0][0]] & solmap[submap[x][1][0][0]]
          #solmap[x[1]] = e ^ solmap[submap[x][0][1][0]] & solmap[submap[x][1][1][0]]
        else: #'x2⊕x0x2⊕x0x3⊕x1x3⊕x1x2x3', 'x2⊕x3⊕x0x3⊕x1x3⊕x0x2x3', 'x0⊕x0x2⊕x1x2⊕x1x3⊕x0x1x3', 'x0⊕x1⊕x1x2⊕x0x1x2⊕x1x3'
          x0, x1, x2, x3 = solmap[submap[x][0][0]], solmap[submap[x][1][0]], solmap[submap[x][2][0]], solmap[submap[x][3][0]]
          solmap[x[0]] = x2^x0&x2^x0&x3^x1&x3^x1&x2&x3
          solmap[x[1]] = x2^x3^x0&x3^x1&x3^x0&x2&x3
          solmap[x[2]] = x0^x0&x2^x1&x2^x1&x3^x0&x1&x3
          solmap[x[3]] = x0^x1^x1&x2^x0&x1&x2^x1&x3
      else:
        solmap[submap[x][0]] = functools.reduce(operator.xor, [solmap[z] if z != True else z for z in x])
    return solmap
def readable_hash_qubo_formulae():
    input_lbls = ['x_0', 'x_1', 'x_2', 'z']
    print(ilp_ideal_qubo_encoding(lambda a,b,c,d: d==a^b^c, 4, [[lambda a,b,c,d: a+b+c+1-d in {1}]]))
    print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e: e==a^b^c^d, 5, [[lambda a,b,c,d,e: a+b+c+d+1-e in {1,3}, lambda a,b,c,d,e: a+b+c+d+1-e in {1}]]))
    print(ilp_ideal_qubo_encoding(lambda a,b,c,d: d==(a&b)|((1-a)&c), 4, [[lambda a,b,c,d: a+b+c+1-d in {1}]]))
    print(ilp_ideal_qubo_encoding(lambda a,b,c,d: d==a&b|a&c|b&c, 4, [[]]))
    #print(num_func_to_formula(262, 4), num_func_to_formula(262, 4, to_cnf=True), anf_to_formula(gen_anf(262,4), 4))
    print(ilp_ideal_qubo_encoding(lambda a,b,c,d: d==a^(b|(1-c)), 4, [[lambda a,b,c,d: ~b & (a+c+d==1)]]))

    print(factor_encoding([-3, -3, -3,  5,  2,  2, -2,  2, -2, -2,  4,  4,  4, -4, -4,  4], 4, 1))
    print(qubo_encoding_formula_to_text([-3, -3, -3,  5,  2,  2, -2,  2, -2, -2,  4,  4,  4, -4, -4,  4], input_lbls, ['s']))
    print(qubo_encoding_formula_to_text([-2, -2, -1,  5,  3,  1, -2,  2, -4, -2,  4,  6,  2, -4, -2,  2], input_lbls, ['s']))
    print(qubo_encoding_formula_to_text([ 0,  0,  0,  3,  1,  1, -2,  1, -2, -2,  0], input_lbls, []))
    print(qubo_encoding_formula_to_text([ -7,  -8,  -5,  -7,   4,   2,   4,   3,   4,   2,   6,   8,   4, 6, -10,  11], input_lbls, ['s']))
#readable_hash_qubo_formulae(); assert False
def readable_aes_qubo_formulae():
    modinv_gf2_4_lbls = ['x_0','x_1','x_2','x_3','z_0','z_1','z_2','z_3']
    invgf2_4 = [0x0, 0xC, 0x8, 0x4, 0x3, 0xA, 0x7, 0x6, 0x2, 0xD, 0x5, 0xE, 0x1, 0x9, 0xB, 0xF]
    #print(ilp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: invgf2_4[a+2*b+4*c+8*d]==e+2*f+4*g+8*h, 8, 1, strongsubidxs=[])); assert False
    print(num_func_to_formula(25108406941546723055343157692831903604485600646278456279041, 8, to_cnf=True))
    #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: invgf2_4[a+2*b+4*c+8*d]==e+2*f+4*g+8*h, 8, [[lambda a,b,c,d,e,f,g,h: num_func_to_formula(25108406941546723055343157692831903604485600646278456279041, 8)]], strongsubidxs=[0])); assert False
    print("modinv_gf_2_4:", qubo_encoding_formula_to_text([32, -13, 31, 73, 0, -3, 0, -17, 21, -49, -32, 65, 10, -59, -38, -13, -19, 26, 4, -9, 2, 26, -58, -12, 38, 18, -59, -8, 0, -20, 14, -27, 0, -6, 0, 54, 0, 32, 0, -72, 59, 10, 59, 75, -28, 28], modinv_gf2_4_lbls, ['s']))
    print(num_func_to_text(nary_func_to_num(lambda a,b,c,d,e,f,g,h: (1-a)&(1-b)&(1-g)&(1-h)&((1-c)&(1-d)&(1-e)&(1-f)|c&d&e&(1-f)|(1-c)&d&(1-e)&f), 8), modinv_gf2_4_lbls, to_cnf=True, to_latex=True))
    mul_gf2_2_lbls = ['x_0','x_1','y_0','y_1','z_0','z_1']
    print("mul_gf2_2:", qubo_encoding_formula_to_text([4, 0, 0, 0, 3, 17, -4, 0, -3, -4, 6, 1, 4, 2, -7, 0, -2, -10, 2, -5, -4, 8, -7, 11, -7, -8, 0, -15, 13, 5, 9, 10, -18, 11, 11, -17, 0], mul_gf2_2_lbls, ['s_0','s_1']))
    print(num_func_to_text(nary_func_to_num(lambda a,b,c,d,e,f: (1-a)&b&(1-c)&d&e&(1-f)|a&(1-b)&(1-c)&d&e&f|a&b&(1-c)&d&(1-e)&f, 6), mul_gf2_2_lbls, to_cnf=True, to_latex=True), num_func_to_text(nary_func_to_num(lambda a,b,c,d,e,f: a&(1-b)&c&(1-d)&(1-e)&f|a&(1-b)&(1-c)&d&e&f|a&(1-b)&(1-c)&(1-d)&(1-e)&(1-f)|a&b&(1-c)&d&(1-e)&f, 6), mul_gf2_2_lbls, to_cnf=True, to_latex=True))
def test_aes_qubo():
    for keysize, is_enc in ((128, True), (128, False), (192, True), (192, False), (256, True), (256, False)):
        data, key = b'Hello world!!!!\x00', b'abcdefghijklmnopabcdefghijklmnop'[:keysize//8]
        oracle = aes_encrypt(data, key) if is_enc else aes_decrypt(data, key)
        bqm, const, cnf, varmap, submap, submapq, keysub, datasub, res = aes_qubo(keysize, is_enc)        
        solmap = {k[0]: v for k, v in zip(keysub, [y for x in key for y in integer_to_bits(x, 8)])}
        solmap.update({k[0]: v for k, v in zip(datasub, [y for x in data for y in integer_to_bits(x, 8)])})
        solmap.update({k[0]: v for k, v in zip(res, [y for x in oracle for y in integer_to_bits(x, 8)])})
        solmap = wff_submap_to_sol(solmap, submap)
        assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
        solmap = qubo_submap_to_sol(solmap, submapq)
        from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring, qubo_energy_func_quadratic
        import numpy as np
        Q, h_qubo, variable_map = get_Q_from_BQM( bqm )
        Q = Q + np.diag(h_qubo)
        revmap = {variable_map[k]: k for k in variable_map}
        solution = np.array([solmap[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
        print(Q.shape[0], np.sum(Q != 0), np.sum(Q != 0)/(Q.shape[0]*Q.shape[1]), np.max(np.abs(Q)))
        print(qubo_energy_func_quadratic(Q, const, solution), np.sum(solution).astype(np.uint64))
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
def mul_gf2_4_to_bqm():
  mulgf2_4 = [[0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, 0x0, ],[0x0, 0x7, 0x9, 0xE, 0x5, 0x2, 0xC, 0xB, 0xA, 0xD, 0x3, 0x4, 0xF, 0x8, 0x6, 0x1, ],[0x0, 0x9, 0xE, 0x7, 0xA, 0x3, 0x4, 0xD, 0xF, 0x6, 0x1, 0x8, 0x5, 0xC, 0xB, 0x2, ],[0x0, 0xE, 0x7, 0x9, 0xF, 0x1, 0x8, 0x6, 0x5, 0xB, 0x2, 0xC, 0xA, 0x4, 0xD, 0x3, ],[0x0, 0x5, 0xA, 0xF, 0xD, 0x8, 0x7, 0x2, 0x6, 0x3, 0xC, 0x9, 0xB, 0xE, 0x1, 0x4, ],[0x0, 0x2, 0x3, 0x1, 0x8, 0xA, 0xB, 0x9, 0xC, 0xE, 0xF, 0xD, 0x4, 0x6, 0x7, 0x5, ],[0x0, 0xC, 0x4, 0x8, 0x7, 0xB, 0x3, 0xF, 0x9, 0x5, 0xD, 0x1, 0xE, 0x2, 0xA, 0x6, ],[0x0, 0xB, 0xD, 0x6, 0x2, 0x9, 0xF, 0x4, 0x3, 0x8, 0xE, 0x5, 0x1, 0xA, 0xC, 0x7, ],[0x0, 0xA, 0xF, 0x5, 0x6, 0xC, 0x9, 0x3, 0xB, 0x1, 0x4, 0xE, 0xD, 0x7, 0x2, 0x8, ],[0x0, 0xD, 0x6, 0xB, 0x3, 0xE, 0x5, 0x8, 0x1, 0xC, 0x7, 0xA, 0x2, 0xF, 0x4, 0x9, ],[0x0, 0x3, 0x1, 0x2, 0xC, 0xF, 0xD, 0xE, 0x4, 0x7, 0x5, 0x6, 0x8, 0xB, 0x9, 0xA, ],[0x0, 0x4, 0x8, 0xC, 0x9, 0xD, 0x1, 0x5, 0xE, 0xA, 0x6, 0x2, 0x7, 0x3, 0xF, 0xB, ],[0x0, 0xF, 0x5, 0xA, 0xB, 0x4, 0xE, 0x1, 0xD, 0x2, 0x8, 0x7, 0x6, 0x9, 0x3, 0xC, ],[0x0, 0x8, 0xC, 0x4, 0xE, 0x6, 0x2, 0xA, 0x7, 0xF, 0xB, 0x3, 0x9, 0x1, 0x5, 0xD, ],[0x0, 0x6, 0xB, 0xD, 0x1, 0x7, 0xA, 0xC, 0x2, 0x4, 0x9, 0xF, 0x3, 0x5, 0x8, 0xE, ],[0x0, 0x1, 0x2, 0x3, 0x4, 0x5, 0x6, 0x7, 0x8, 0x9, 0xA, 0xB, 0xC, 0xD, 0xE, 0xF, ]]
  target_numbers = [sum(1<<(4*(j-4)+i) for i in range(8) for j in range(i+1, 8) if x[(1<<i)|(1<<j)]) for x in s_box_to_anf([y for x in mulgf2_4 for y in x], 8)[:4]]
  import itertools
  subset1, subset2 = [comb for r in range(1,4+1) for comb in itertools.combinations(range(4), r)], [comb for r in range(1,4+1) for comb in itertools.combinations(range(4, 8), r)]
  numbers = [sum(1<<(4*(j-4)+i) for i in s1 for j in s2) for s1 in subset1 for s2 in subset2]
  numbers_readable = {sum(1<<(4*(j-4)+i) for i in s1 for j in s2): '(' + '+'.join('x'+str(i) for i in s1) + ')(' + '+'.join('x'+str(j) for j in s2) + ')' for s1 in subset1 for s2 in subset2}
  print([numbers_readable[x] for x in [1, 16, 2, 32, 1024, 16384, 2048, 32768, 24678, 47883, 3536]]) #['(x0)(x4)', '(x0)(x5)', '(x1)(x4)', '(x1)(x5)', '(x2)(x6)', '(x2)(x7)', '(x3)(x6)', '(x3)(x7)', '(x1+x2)(x4+x5+x7)', '(x0+x1+x3)(x4+x6+x7)', '(x0+x2+x3)(x5+x6)']
  print([numbers_readable[x] for x in [1, 32, 1024, 32768, 51, 1632, 52224, 45243, 56589]]) #['(x0)(x4)', '(x1)(x5)', '(x2)(x6)', '(x3)(x7)', '(x0+x1)(x4+x5)', '(x1+x2)(x5+x6)', '(x2+x3)(x6+x7)', '(x0+x1+x3)(x4+x5+x7)', '(x0+x2+x3)(x4+x6+x7)']
  print([numbers_readable[x] for x in [1, 32, 1024, 32768, 51, 1285, 41120, 52224, 65535]]) #['(x0)(x4)', '(x1)(x5)', '(x2)(x6)', '(x3)(x7)', '(x0+x1)(x4+x5)', '(x0+x2)(x4+x6)', '(x1+x3)(x5+x7)', '(x2+x3)(x6+x7)', '(x0+x1+x2+x3)(x4+x5+x6+x7)']
  print([numbers_readable[x] for x in [1, 32, 1024, 32768, 1632, 41120, 1911, 45243, 65535]]) #['(x0)(x4)', '(x1)(x5)', '(x2)(x6)', '(x3)(x7)', '(x1+x2)(x5+x6)', '(x1+x3)(x5+x7)', '(x0+x1+x2)(x4+x5+x6)', '(x0+x1+x3)(x4+x5+x7)', '(x0+x1+x2+x3)(x4+x5+x6+x7)']
  print([anf_to_formula(x, 8) for x in s_box_to_anf([y for x in mulgf2_4 for y in x], 8)])
  print(target_numbers, numbers)
  #print(ilp_ideal_qubo_encoding(lambda a, b, c: a&b==c, 3, [[]])) #[ 0,  0,  3,  1, -2, -2,  0]
  #def custsum(a,b,c,d,e,f): return a+b+c+d+e+f
  #print(num_func_to_formula(1155180318209179926, 6), num_func_to_formula(1693211526236338590, 6))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j,k,l,m,n,o,p: a^b^c^d^e^f^g^h^i^j^k^l^m^n^o^p, 16, [[get_nary_count_func({1,2,3,4,5,6,7,8}), get_nary_count_func({1,2,3,4,9,10,11,12}), get_nary_count_func({1,2,5,6,9,10,13,14})]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j,k,l,m,n,o: a^b^c^d^e^f^g^h^i^j^k^l^m^n^o, 15, [[get_nary_count_func({1,2,3,4,5,6,7,8}), get_nary_count_func({1,2,3,4,9,10,11,12}), get_nary_count_func({1,2,5,6,9,10,13,14})]]))
  #print([(i, ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: 32*a+16*b+8*c+4*d+2*e+f<=i, 6, [[]])) for i in range(64+1)])
  #print([(i, iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: 32*a+16*b+8*c+4*d+2*e+f<=i, 6, 1)) for i in range(64+1)])
  #assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j: a^b^c^d^e^f^g^h^i^j, 10, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8}), get_nary_count_func({1,2})]], nomin=True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j: a^b^c^d^e^f^g^h^i, 10, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8}), get_nary_count_func({1,2})]], nomin=True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j: a^b^c^d^e^f^g^h, 10, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8}), get_nary_count_func({1,2}), lambda a,b,c,d,e,f,g,h,i,j: get_nary_count_func({2})(i,j)]], nomin=True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j: a^b^c^d^e^f^g, 10, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8}), get_nary_count_func({1,2}), lambda a,b,c,d,e,f,g,h,i,j: get_nary_count_func({2,3})(h,i,j)]], nomin=True))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h,i,j: a^b^c^d^e^f, 10, [[get_nary_count_func({1,2,3,4,5,6}), get_nary_count_func({1,2,3,4,7,8}), get_nary_count_func({1,2}), lambda a,b,c,d,e,f,g,h,i,j: get_nary_count_func({4})(g,h,i,j), lambda a,b,c,d,e,f,g,h,i,j: get_nary_count_func({2,3})(g,h,i,j)]], nomin=True))
  #-x-2s+(n-1) s=(n-1-x)/2   x^2-2(n-1)x+(n-1)^2+4s^2+4xs-4(n-1)s=x^2-2(n-1)x+(n-1)^2+4s(s+x-(n-1)) snew=(n-1-x)/2 snew-s=(x-xnew)/2
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a^b^c^d, 8, 3, knownsubs=[get_nary_count_func({1,2,3,4}), get_nary_count_func({1,2,5,6})])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, 2))#, knownsubs=[get_nary_count_func({0,1,2}), get_nary_count_func({0,1,2,3,4})], knownsubidxs=[0,1]))#, subparts={x: custsum(*int_to_bits(x,6)) for x in range(1<<6)}, knownsubidxs=[0,1]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, [[get_nary_count_func({1,3}), get_nary_count_func({1,2,3,4})]], knownsubidxs=[0,1]))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d: a|b|c|d, 4, [[get_nary_count_func({0,1,2})]], strongsubidxs=[0]))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: a|b|c|d|e|f, 6, [[get_nary_count_func({0,1,4,5}), get_nary_count_func({4,5,6})]], strongsubidxs=[0, 1]))
  #custsum = lambda a,b,c,d,e,f:a+b+c+d+e+f
  #print(num_func_to_formula(18368186720584761344, 6), num_func_to_formula(9144814688025018647, 6))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a,b,c,d,e,f: (1-a)|b|c|(1-d)|e|f, 6, 2, knownsubidxs=[0,1], subparts={x: custsum(*int_to_bits(x,6)) for x in range(1<<6)}))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f: (1-a)|b|c|(1-d)|e|f, 6, [[get_nary_count_func({0,1,4,5}), get_nary_count_func({4,5,6})]], strongsubidxs=[0, 1]))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d: (1-a)|(1-b)|(1-c)|d, 4, [[get_nary_count_func({1,2})]], knownsubidxs=[0])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: (a^b)&(c^d)==e, 5, 3, knownsubs=[lambda a,b,c,d,e: a&c, lambda a,b,c,d,e: b&d], knownsubidxs=[0,1]))
  #custsum = lambda a,b,c,d,e: 8*a+4*b+2*c+d
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e: (a^b)&(c^d)==e, 5, 3, knownsubs=[lambda a,b,c,d,e: a&c, lambda a,b,c,d,e: b&d], knownsubidxs=[0,1], strongsubidxs=[2], subparts={x: custsum(*int_to_bits(x,5)) for x in range(1<<5)}))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e: (a^b)&(c^d)==e, 5, [[lambda a,b,c,d,e: a&c, lambda a,b,c,d,e: b&d, lambda a,b,c,d,e: (1-a)&(1-b)&(1-((a^b)&(c^d)))|(1-b)&(1-c)&(1-d)&(1-((a^b)&(c^d)))|(1-a)&c&d&(1-((a^b)&(c^d)))]], knownsubidxs=[0,1], strongsubidxs=[2])) #Or(And(~e, ~b, ~a), And(~e, ~d, ~c, ~b), And(~e, d, c, ~a)) #[ -4,  -8,   4,  -4,  -5,   4,   1,   1,   2,  -3,   5,   6,   0, -2,   2,  -2,   6,  -6,   2,   4,  -2, -10,   2,  -6,  -4,   4, 12,  -4,   4,   8,   0,  16,  -8,  -4,   8,  -8,   8]
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, 2))
  #print(ilp_ideal_qubo_encoding(get_nary_func(9453900042780803072, 6), 6, [[get_nary_func(307652149544747008, 6)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, [[get_nary_func(9453900042780803072, 6), get_nary_func(307652149544747008, 6)]], knownsubidxs=[0]))
  #print(ilp_ideal_qubo_encoding(lambda a,b,c,d,e,f,g: get_nary_func(9453900042780803072, 6)(a,b,c,d,e,f)==g, 7, [[lambda a,b,c,d,e,f,g: get_nary_func(307652149544747008, 6)(a,b,c,d,e,f)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, [[get_nary_func(9453900042780803072, 6), get_nary_func(307652149544747008, 6)]], knownsubidxs=[0]))
  #print(ilp_ideal_qubo_encoding(get_nary_func(9754929318537990152, 6), 6, [[get_nary_func(9255012167713835144, 6)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, [[get_nary_func(9761402695117731976, 6)]], knownsubidxs=[0]))
  
  #print(nary_func_to_num(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6), num_func_to_formula(9453900042780803072, 6), num_func_to_formula(307652149544747008, 6))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c: a&b^c&d==e, 5, 2)); assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c: a&b^c, 3, [[]]))
  #print(nary_func_to_num(lambda a,b,c,d: (a&b)^(c&d), 4), nary_func_to_num(lambda a,b,c,d: (a^c)&(a^d)&(b^c)&(b^d), 4)) #(a&b)^c == a^c&b^c&a^b^c^1 a(a^b^1)
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a|b|c|d|e|f, 6, 2)); assert False
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b|c&d|e&f, 6, [[get_nary_func(18410697688531103744, 6), get_nary_func(67554544174760064, 6)]]))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f: a&b|c&d|e&f, 6, [[get_nary_func(18410697688531103744, 6), get_nary_func(17293550474477701256, 6)]]))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a&b^c&d^e&f, 6, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a&b|c&d|e&f, 6, 2, knownsubs=[get_nary_func(18410697688531103744, 6)])); assert False
  #(ab+cd+ef-2g-h)^2==ab+cd+ef+4g+h+2abcd+2abef-4abg-2abh+2cdef-4cdg-2cdh-4efg-2efh+4gh
  #2abef+2cdef-4efg-2efh -> 2ab(e+f)+2cd(e+f)-4(e+f)g-2(e+f)h  + 6g+2h+4gh-4abg-2abh-4cdg-2cdh+2abcd
  #orig = lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*g+h
  #sq = lambda a,b,c,d,e,f,g,h: a*b+c*d+e*f+4*g+h+2*a*b*c*d+2*a*b*e*f-4*a*b*g-2*a*b*h+2*c*d*e*f-4*c*d*g-2*c*d*h-4*e*f*g-2*e*f*h+4*g*h
  #red = lambda a,b,c,d,e,f,g,h: a*b+c*d+e*f+4*g+h+2*a*b*c*d-4*a*b*g-2*a*b*h-4*c*d*g-2*c*d*h+4*g*h + 2*a*b*(e+f)+2*c*d*(e+f)-4*(e+f)*g-2*(e+f)*h + 6*g+2*h+4*g*h-4*a*b*g-2*a*b*h-4*c*d*g-2*c*d*h+2*a*b*c*d
  #red = lambda a,b,c,d,e,f,g,h: 10*g+3*h+a*b+c*d+e*f-4*e*g-2*e*h-4*f*g-2*f*h+8*g*h-2*a*b-2*a*b*c-2*a*b*f-2*a*b*h+2*a*c*d+2*b*c*d+2*c*d+2*c*d-8*c*d*e-8*c*d*f-4*c*d*g-4*c*d*h+4*a*b+4*c*d+4*a*b*c*d
  #red = lambda a,b,c,d,e,f,g,h: 10*g+3*h+a*b+c*d+e*f-4*e*g-2*e*h-4*f*g-2*f*h+8*g*h-2*a*b-2*a*b+2*a*b*e+2*a*b*f-8*a*b*g-4*a*b*h-2*c*d-2*c*d+2*c*d*e+2*c*d*f-8*c*d*g-4*c*d*h+4*a*b+4*c*d+4*a*b*c*d
  #red = lambda a,b,c,d,e,f,g,h: 10*g+3*h+a*b+c*d+e*f-4*e*g-2*e*h-4*f*g-2*f*h+8*g*h+2*a*b*e+2*a*b*f-8*a*b*g-4*a*b*h+2*c*d*e+2*c*d*f-8*c*d*g-4*c*d*h+4*a*b*c*d
  #red = lambda a,b,c,d,e,f,g,h: a*b+c*d+e*f+4*g+h+2*a*b*c*d-4*a*b*g-2*a*b*h-4*c*d*g-2*c*d*h+4*g*h + 2*a*b*(e+f)+2*c*d*(e+f)-4*(e+f)*g-2*(e+f)*h + 6*g+2*h+4*g*h-4*a*b*g-2*a*b*h-4*c*d*g-2*c*d*h+2*a*b*c*d
  #10g+3h+ab+cd+ef-4eg-2eh-4fg-2fh+8gh-2ab-2abc-2abf-2abh+2acd+2bcd+2cd+2cd-8cde-8cdf-4cdg-4cdh+4ab+4cd+4abcd
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*g+h, 8, [[lambda a,b,c,d,e,f,g,h: a&b, lambda a,b,c,d,e,f,g,h: c&d]]))
  #print(num_func_to_formula(3291009114642412084399141686232729115253424615904209760629620737, 8))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, 1))
  #print(ilp_ideal_qubo_encoding(lambda a, b, c, d, e, f, g, h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, [[get_nary_func(3291009114642412084399141686232729115253424615904209760629620737, 8)]]))
  #528294531135665363657290235416710623524049510001671203665513836744020755396146550699910647861006383527540940026835931746086562129263527238324519715088015322672941636187194091825224782555430590080773623070667921780314062268963182231049317376536498099064865630975162318849, 290432989937067004452746581669902453151063511060304790969716324830316531580983005811026912715334481789464278692623070421056448653011537438900943710855712803650903604811033870710311411466533728896750555034356315505726558907045408290539233606187106300093518152053948580342559894667265
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j: (4*a+2*b+c)*(2*d+e)==16*f+8*g+4*h+2*i+j, 10, 2)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l: (8*a+4*b+2*c+d)*(2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, 2)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, 3)); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*i+2*j+k, 11, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*g+h, 8, 2))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*i+2*j+k, 11, 2)) #, knownsubs=[lambda a,b,c,d,e,f,g,h,i,j,k: a&b], knownsubidxs=[0])); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g: get_nary_count_func({0,2})(a&b,c&d,e&f)==g, 7, 1)); assert False
  #print(num_func_to_formula(58860993415991227737322112064295224462528444546584175428010045693317187895296, 8))
  #def custsum(a,b,c,d,e,f,g,h): return 4*a*b+2*c*d+e*f
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*h+g, 8, 2, knownsubs=[lambda a,b,c,d,e,f,g,h: c&d, lambda a,b,c,d,e,f,g,h: e&f])); assert False
  #def custsum(a,b,c,d,e,f,g,h,i,j,k): return 8*a*b+4*c*d+2*e*f+g*h
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k: a*b+c*d+e*f+g*h==4*k+2*j+i, 11, 2, subparts={x: custsum(*int_to_bits(x,11)) for x in range(1<<11)})); assert False
  #def custsum(a,b,c,d,e,f,g,h,i,j,k,l,m): return 16*a*b+8*c*d+4*e*f+2*g*h+i*j
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l, m: a*b+c*d+e*f+g*h+i*j==4*m+2*l+k, 13, 3, subparts={x: custsum(*int_to_bits(x,13)) for x in range(1<<13)})); assert False
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h: a*b+c*d+e*f==2*g+h, 8, 2, knownsubs=[lambda a,b,c,d,e,f,g,h: get_nary_count_func({1,3})(a&b,c&d,e&f), lambda a,b,c,d,e,f,g,h: get_nary_count_func({1})(a&b,c&d,e&f)])); assert False #a*b+c*d+e*f==2*g+h
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: (a^b^c)&(d^e)==f, 6, 4, knownsubs=[lambda a,b,c,d,e,f: a&d, lambda a,b,c,d,e,f: b&e, lambda a,b,c,d,e,f: c&e], knownsubidxs=[0,1,2]))
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g: (a^b^c)&(d^e^f)==g, 7, , knownsubs=[lambda a,b,c,d,e,f,g: (b^c)&(e^f), lambda a,b,c,d,e,f,g: a&d], knownsubidxs=[0,1]))
  #extrafunc = lambda a,b,c,d,e: (1-a)&(1-b)&(1-e)|(1-b)&(1-c)&(1-d)&(1-e)|(1-a)&c&d&(1-e)
  #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i: (a^b^c^d)&(e^f^g^h)==i, 9, 12, knownsubs=[
  #  lambda a,b,c,d,e,f,g,h,i: a&e, lambda a,b,c,d,e,f,g,h,i: b&f, lambda a,b,c,d,e,f,g,h,i: c&g, lambda a,b,c,d,e,f,g,h,i: d&h,
  #  lambda a,b,c,d,e,f,g,h,i: (a^b)&(e^f), lambda a,b,c,d,e,f,g,h,i: (a^c)&(e^g), lambda a,b,c,d,e,f,g,h,i: (b^d)&(f^h), lambda a,b,c,d,e,f,g,h,i: (c^d)&(g^h),
  #  #lambda a,b,c,d,e,f,g,h,i: extrafunc(a,b,e,f,(a^b)&(e^f)),
  #  #lambda a,b,c,d,e,f,g,h,i: a&h, lambda a,b,c,d,e,f,g,h,i: b&g, lambda a,b,c,d,e,f,g,h,i: c&f, lambda a,b,c,d,e,f,g,h,i: d&e
  #  ], knownsubidxs=[0,1,2,3,4,5,6,7], strongsubidxs=[]))
  #  #lambda a,b,c,d,e,f,g,h,i: (a^b^c)&(e^f^g), lambda a,b,c,d,e,f,g,h,i: (a^b^d)&(e^f^h)], knownsubidxs=[0,1,2,3,4,5]))
  print(iqp_ideal_qubo_encoding_greedy(lambda a, b, c, d, e, f, g, h, i, j, k, l: mulgf2_4[a+2*b+4*c+8*d][e+2*f+4*g+8*h]==i+2*j+4*k+8*l, 12)) #, [[
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: a&e,
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: b&f,
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: c&g,
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: d&h,
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: (a^b)&(e^f),
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: (a^c)&(e^g),
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: (b^d)&(f^h),
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: (c^d)&(g^h),
  #  lambda a,b,c,d,e,f,g,h,i,j,k,l: (a^b^c^d)&(e^f^g^h),
  #]], knownsubidxs=[0,1,2,3,4,5,6,7,8])); assert False
  #numbers.remove(65535)
  print(xor_set_to_gurobi(target_numbers, numbers))#[[1, 32, 1024, 32768, 51, 1285, 41120, 52224, 65535], [1, 51, 1285, 41120], [32, 51, 1285, 65535], [1024, 1285, 41120, 52224], [32768, 1285, 52224, 65535]] ['0x1', '0x20', '0x400', '0x8000', '0x33', '0x505', '0xa0a0', '0xcc00', '0xffff'] best quadratic term variant is [1, 16, 256, 2, 32, 8192, 4, 1024, 16384, 128, 2048, 32768, 65535]
  #Optimal: [[1, 32, 1024, 32768, 1632, 41120, 1911, 45243, 65535], [32, 1024, 1632, 41120, 1911], [1, 1024, 1632, 1911, 65535], [1, 32, 1024, 32768, 1632, 41120, 45243, 65535], [1, 32, 1632, 45243]] ['0x1', '0x20', '0x400', '0x8000', '0x660', '0xa0a0', '0x777', '0xb0bb', '0xffff']
  print(s_box_to_anf([y for x in mulgf2_4 for y in x], 8))
  print([anf_to_formula(x, 8) for x in s_box_to_anf([y for x in mulgf2_4 for y in x], 8)])
#print(s_box_to_anf([6,4,7,8,0,5,2,10,14,3,13,1,12,15,9,11], 4))
#print([anf_to_formula(x, 4) for x in s_box_to_anf([6,4,7,8,0,5,2,10,14,3,13,1,12,15,9,11], 4)])
def exp_aes_qubo(): #https://www.mdpi.com/1999-4893/15/2/33
    mul_gf2_4_to_bqm(); assert False
    #custsum = lambda a,b,c,d,e,f,g,h,i,j: (8*a+4*b+2*c+d)*(e+f+g+h)
    #custsum = lambda a,b,c,d,e,f: (a+b+c+d+e+f)+(((a+b+c+d+e+f)==3) * (7*a*(1-b)+8*c*(1-d)+9*e*(1-f)))
    #custsum = lambda a,b,c,d,e,f: (a+b)*(8*c+4*d+2*e+f)
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a&b|c&d|e&f, 6, 2, subparts={x: custsum(*int_to_bits(x,6)) for x in range(1<<6)})); assert False
    #mulgffunc = lambda a,b,c,d,e,f: (b&d^b&c^a&d==e) & (b&c^a&d^a&c==f)
    #print(find_ideal_qubo_encoding_allsubs_tree(lambda a,b,c,d,e: b&d^b&c^a&d==e, 5, 2)); assert False
    #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h, i, j: mulgffunc(a^c, b^d, e^g, f^h, i, j), 10, 6, knownsubs=[lambda a,b,c,d,e,f,g,h,i,j: a^c, lambda a,b,c,d,e,f,g,h,i,j: b^d, lambda a,b,c,d,e,f,g,h,i,j: e^g, lambda a,b,c,d,e,f,g,h,i,j: f^h])) #, subparts={x: custsum(*int_to_bits(x,10)) for x in range(1<<10)})); assert False
    import functools, operator
    #https://csrc.nist.gov/csrc/media/projects/cryptographic-standards-and-guidelines/documents/aes-development/rijndael-ammended.pdf
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: (a&b^a&c==e) & (e^a&d==f), 6, 1)); assert False
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f: a^b^c^d^e^f, 6, 2)); assert False
    #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: (2*a+b)*(2*c+d)==8*e+4*f+2*g+h, 8, 1)); assert False #s=And(~h, g, ~f, ~e, d, ~c, ~b, a)
    #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h, i, j, k, l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, 2)); assert False
    s_box = (
    0x63, 0x7C, 0x77, 0x7B, 0xF2, 0x6B, 0x6F, 0xC5, 0x30, 0x01, 0x67, 0x2B, 0xFE, 0xD7, 0xAB, 0x76,
    0xCA, 0x82, 0xC9, 0x7D, 0xFA, 0x59, 0x47, 0xF0, 0xAD, 0xD4, 0xA2, 0xAF, 0x9C, 0xA4, 0x72, 0xC0,
    0xB7, 0xFD, 0x93, 0x26, 0x36, 0x3F, 0xF7, 0xCC, 0x34, 0xA5, 0xE5, 0xF1, 0x71, 0xD8, 0x31, 0x15,
    0x04, 0xC7, 0x23, 0xC3, 0x18, 0x96, 0x05, 0x9A, 0x07, 0x12, 0x80, 0xE2, 0xEB, 0x27, 0xB2, 0x75,
    0x09, 0x83, 0x2C, 0x1A, 0x1B, 0x6E, 0x5A, 0xA0, 0x52, 0x3B, 0xD6, 0xB3, 0x29, 0xE3, 0x2F, 0x84,
    0x53, 0xD1, 0x00, 0xED, 0x20, 0xFC, 0xB1, 0x5B, 0x6A, 0xCB, 0xBE, 0x39, 0x4A, 0x4C, 0x58, 0xCF,
    0xD0, 0xEF, 0xAA, 0xFB, 0x43, 0x4D, 0x33, 0x85, 0x45, 0xF9, 0x02, 0x7F, 0x50, 0x3C, 0x9F, 0xA8,
    0x51, 0xA3, 0x40, 0x8F, 0x92, 0x9D, 0x38, 0xF5, 0xBC, 0xB6, 0xDA, 0x21, 0x10, 0xFF, 0xF3, 0xD2,
    0xCD, 0x0C, 0x13, 0xEC, 0x5F, 0x97, 0x44, 0x17, 0xC4, 0xA7, 0x7E, 0x3D, 0x64, 0x5D, 0x19, 0x73,
    0x60, 0x81, 0x4F, 0xDC, 0x22, 0x2A, 0x90, 0x88, 0x46, 0xEE, 0xB8, 0x14, 0xDE, 0x5E, 0x0B, 0xDB,
    0xE0, 0x32, 0x3A, 0x0A, 0x49, 0x06, 0x24, 0x5C, 0xC2, 0xD3, 0xAC, 0x62, 0x91, 0x95, 0xE4, 0x79,
    0xE7, 0xC8, 0x37, 0x6D, 0x8D, 0xD5, 0x4E, 0xA9, 0x6C, 0x56, 0xF4, 0xEA, 0x65, 0x7A, 0xAE, 0x08,
    0xBA, 0x78, 0x25, 0x2E, 0x1C, 0xA6, 0xB4, 0xC6, 0xE8, 0xDD, 0x74, 0x1F, 0x4B, 0xBD, 0x8B, 0x8A,
    0x70, 0x3E, 0xB5, 0x66, 0x48, 0x03, 0xF6, 0x0E, 0x61, 0x35, 0x57, 0xB9, 0x86, 0xC1, 0x1D, 0x9E,
    0xE1, 0xF8, 0x98, 0x11, 0x69, 0xD9, 0x8E, 0x94, 0x9B, 0x1E, 0x87, 0xE9, 0xCE, 0x55, 0x28, 0xDF,
    0x8C, 0xA1, 0x89, 0x0D, 0xBF, 0xE6, 0x42, 0x68, 0x41, 0x99, 0x2D, 0x0F, 0xB0, 0x54, 0xBB, 0x16,
    )
    invgf2_2_2_2 = [0x0, 0x60, 0xD0, 0xB0, 0xA0, 0x80, 0x10, 0xE0, 0x50, 0x90, 0x40, 0x30, 0xF0, 0x20, 0x70, 0xC0, 0x6, 0xCC, 0x7E, 0x79, 0x2B, 0xA2, 0x28, 0xE3, 0x43, 0xF8, 0xF2, 0x5B, 0x59, 0x4E, 0xAC, 0xE6, 0xD, 0xE7, 0x88, 0xE9, 0xF7, 0x9D, 0xC9, 0x58, 0x16, 0x92, 0x51, 0x14, 0xC2, 0xF6, 0xA4, 0xA1, 0xB, 0x97, 0x9E, 0x44, 0x81, 0x53, 0xAD, 0x5C, 0xAE, 0xF4, 0x7B, 0x87, 0x3D, 0x3C, 0x71, 0xF3, 0xA, 0xB2, 0x7F, 0x18, 0x33, 0x8D, 0xEB, 0x74, 0xC8, 0xBF, 0xE2, 0x8A, 0xC4, 0x9B, 0x1D, 0x93, 0x8, 0x2A, 0xD9, 0x35, 0xD8, 0xAA, 0xF9, 0x75, 0x27, 0x1C, 0x6D, 0x1B, 0x37, 0x7C, 0xFD, 0x6B, 0x1, 0x82, 0x9C, 0xDA, 0xBE, 0x9F, 0x77, 0x68, 0x67, 0xB8, 0x8E, 0x5F, 0xFC, 0x5A, 0xF1, 0xD2, 0xE, 0x3E, 0x85, 0xC5, 0x47, 0x57, 0x86, 0x66, 0xB3, 0x13, 0xBA, 0x3A, 0x5D, 0xCD, 0x12, 0x42, 0x5, 0x34, 0x61, 0xEA, 0x8C, 0x72, 0x76, 0x3B, 0x22, 0xEC, 0x4B, 0x96, 0x84, 0x45, 0x6A, 0x91, 0x9, 0x8F, 0x29, 0x4F, 0xFB, 0xC1, 0x8B, 0x31, 0xCE, 0xDD, 0xFE, 0x4D, 0x62, 0x25, 0x32, 0x65, 0x4, 0x2F, 0x15, 0xB7, 0x2E, 0xD6, 0xE8, 0xAB, 0xB4, 0xEF, 0x55, 0xA7, 0x1E, 0x36, 0x38, 0xDB, 0x3, 0xB5, 0x41, 0x78, 0xA8, 0xB1, 0xF5, 0xA3, 0x69, 0xD4, 0x7A, 0xEE, 0xDE, 0xFA, 0x64, 0x49, 0xF, 0x95, 0x2C, 0xD3, 0x4C, 0x73, 0xCF, 0xD5, 0x48, 0x26, 0xE1, 0xED, 0x11, 0x7D, 0x98, 0xC6, 0x2, 0xE4, 0x6F, 0xC3, 0xB9, 0xC7, 0xA5, 0xDC, 0x54, 0x52, 0x63, 0xAF, 0xD7, 0x99, 0xBC, 0xE5, 0x7, 0xCA, 0x4A, 0x17, 0xD1, 0xDF, 0x1F, 0x21, 0xA6, 0x23, 0x83, 0x46, 0x89, 0xCB, 0xBB, 0xA9, 0xC, 0x6E, 0x1A, 0x3F, 0x39, 0xB6, 0x2D, 0x24, 0x19, 0x56, 0xBD, 0x94, 0x6C, 0x5E, 0x9A, 0xFF]
    invgf2_8 = [0, 1, 141, 246, 203, 82, 123, 209, 232, 79, 41, 192, 176, 225, 229, 199, 116, 180, 170, 75, 153, 43, 96, 95, 88, 63, 253, 204, 255, 64, 238, 178, 58, 110, 90, 241, 85, 77, 168, 201, 193, 10, 152, 21, 48, 68, 162, 194, 44, 69, 146, 108, 243, 57, 102, 66, 242, 53, 32, 111, 119, 187, 89, 25, 29, 254, 55, 103, 45, 49, 245, 105, 167, 100, 171, 19, 84, 37, 233, 9, 237, 92, 5, 202, 76, 36, 135, 191, 24, 62, 34, 240, 81, 236, 97, 23, 22, 94, 175, 211, 73, 166, 54, 67, 244, 71, 145, 223, 51, 147, 33, 59, 121, 183, 151, 133, 16, 181, 186, 60, 182, 112, 208, 6, 161, 250, 129, 130, 131, 126, 127, 128, 150, 115, 190, 86, 155, 158, 149, 217, 247, 2, 185, 164, 222, 106, 50, 109, 216, 138, 132, 114, 42, 20, 159, 136, 249, 220, 137, 154, 251, 124, 46, 195, 143, 184, 101, 72, 38, 200, 18, 74, 206, 231, 210, 98, 12, 224, 31, 239, 17, 117, 120, 113, 165, 142, 118, 61, 189, 188, 134, 87, 11, 40, 47, 163, 218, 212, 228, 15, 169, 39, 83, 4, 27, 252, 172, 230, 122, 7, 174, 99, 197, 219, 226, 234, 148, 139, 196, 213, 157, 248, 144, 107, 177, 13, 214, 235, 198, 14, 207, 173, 8, 78, 215, 227, 93, 80, 30, 179, 91, 35, 56, 52, 104, 70, 3, 140, 221, 156, 125, 160, 205, 26, 65, 28]
    #print([anf_to_formula(x, 8) for x in s_box_to_anf(invgf2_2_2_2, 8)])
    #print([anf_to_formula(x, 8) for x in s_box_to_anf(invgf2_8, 8)])
    #print([anf_to_formula(x, 8) for x in s_box_to_anf(s_box, 8)])
    #print(num_func_to_formula(nary_func_to_num(lambda a, b, c, d, e, f, g, h, i: invgf2_2_2_2[128*a+64*b+32*c+16*d+8*e+4*f+2*g+h]&1==i, 9), 9, to_cnf=True))
    custsum = lambda a,b,c,d,e,f,g,h,i: (8*a+4*b+2*c+d)*(e+f+g+h) #'x0x4⊕x1x4⊕x2x4⊕x0x5⊕x3x5⊕x0x6⊕x2x6⊕x1x7⊕x3x7'
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i: mulgf2_4[8*a+4*b+2*c+d][8*e+4*f+2*g+h]&1==i, 9, 4, subparts={x: custsum(*int_to_bits(x,9)) for x in range(1<<9)})); assert False
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l: mulgf2_4[8*a+4*b+2*c+d][8*e+4*f+2*g+h]==8*i+4*j+2*k+1*l, 12, 4)); assert False
    custsum = lambda a,b,c,d,e,f,g,h,i: mulgf2_4[8*a+4*b+2*c+d][8*e+4*f+2*g+h] + 16*((8*a+4*b+2*c+d) ^ (8*e+4*f+2*g+h)) 
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i: invgf2_2_2_2[128*a+64*b+32*c+16*d+8*e+4*f+2*g+h]&1==i, 9, 4, subparts={x: custsum(*int_to_bits(x,9)) for x in range(1<<9)})); assert False
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p: invgf2_8[128*a+64*b+32*c+16*d+8*e+4*f+2*g+h]==128*i+64*j+32*k+16*l+8*m*4*n+2*o+p, 16, 4)); assert False
    
    def mulgf2_8(x, y): #x^8+x^4+x^3+x+1
      m, p = 0, 0x11b
      for i in range(8):
        m <<= 1
        if m & 0x100: m ^= p
        if y & 0x80: m ^= x
        y <<= 1
      return m
    def mulgf2_4(x, y): #x^4+x+1
      m, p = 0, 0x13
      for i in range(4):
        m <<= 1
        if m & 0x10: m ^= p
        if y & 0x8: m ^= x
        y <<= 1
      return m
    def mulgf2_2(x, y): #x^2+x+1
      m, p = 0, 0x7
      for i in range(2):
        m <<= 1
        if m & 0x4: m ^= p
        if y & 0x2: m ^= x
        y <<= 1
      return m
    def modinvgf2_8(x):
      x2 = mulgf2_8(x,x)
      x3 = mulgf2_8(x,x2)
      x6 = mulgf2_8(x3,x3)
      x12 = mulgf2_8(x6,x6)
      x15 = mulgf2_8(x12,x3)
      x30 = mulgf2_8(x15,x15)
      x60 = mulgf2_8(x30,x30)
      x120 = mulgf2_8(x60,x60)
      x126 = mulgf2_8(x120,x6)
      x127 = mulgf2_8(x126,x)
      x254 = mulgf2_8(x127,x127)
      return x254
    print([modinvgf2_8(x) for x in range(256)])
    #https://link.springer.com/chapter/10.1007/11545262_32
    #https://eprint.iacr.org/2021/620.pdf
    #https://eprint.iacr.org/2011/332.pdf
    #https://d-nb.info/1204237069/34
    print([modinvgf2_8(x) for x in range(256)])
    import itertools
    print([hex(sum(z<<i for i, z in enumerate(aes_s_box(list(reversed(x)))))) for x in itertools.product((False, True), repeat=8)])
    print([hex(sum(z<<i for i, z in enumerate(aes_inverse_s_box(list(reversed(x)))))) for x in itertools.product((False, True), repeat=8)])
    rot=lambda x, a: ((x<<a)|(x>>(8-a)))&0xFF; s=lambda x: x^rot(x,1)^rot(x,2)^rot(x,3)^rot(x,4)^0x63
    s_box = [hex(s(modinvgf2_8(x))) for x in range(0,256)]
    si=lambda x: rot(x,1)^rot(x,3)^rot(x,6)^0x5;
    inverse_s_box = [hex(modinvgf2_8(si(x))) for x in range(0,256)]    
    
    assert False
    #iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i: s_box[a+2*b+4*c+8*d+16*e+32*f+64*g+128*h]&1==i, 9, 2); assert False
    iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i: modinvgf2_8(a+2*b+4*c+8*d+16*e+32*f+64*g+128*h)&1==i, 9, 3); assert False
#exp_aes_qubo(); assert False

