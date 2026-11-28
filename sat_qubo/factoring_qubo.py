import functools

from .hash_qubo import *
from .unit_log_factoring import (
  PowerTwoUnitLogFactoringQubo,
  get_power_two_unit_log_factoring_qubo,
  mahler_lift_components,
  mahler_lift_trace,
  mahler_unit_power,
  unit_log_coordinates,
)

def apply_substitution_penalty(bqm, s, a, b, C=1):
  if C == 0: return
  if C > 0:
    add_bqm(bqm, (a, b), C)
    add_bqm(bqm, (a, s), -C)
    add_bqm(bqm, (b, s), -C)
    add_bqm(bqm, (s, s), C)
  else:
    add_bqm(bqm, (a, s), C)
    add_bqm(bqm, (b, s), C)
    add_bqm(bqm, (s, s), -2*C)
def get_subst(bqm, submap, subidx, key, mplier):
  if key[0] > key[1]: key = (key[1], key[0])
  if not key in submap:
    submap[key] = 's' + str(subidx)
    subidx += 1
  apply_substitution_penalty(bqm, submap[key], *key, mplier)
  return submap[key], subidx
PQ, CONSTP, CONST = 1, 2, 3
def mul_for_bqm(bqm, const, submap, subidx, col1, col2):
  for val1 in col1:
    for val2 in col2:
      if val1[0] == PQ and val2[0] == PQ:
        if val1[2:] == val2[2:]:
          add_bqm(bqm, val1[2:], val1[1]*val2[1])
        else:
          s1, subidx = get_subst(bqm, submap, subidx, val1[2:], val1[1]*val2[1])
          s2, subidx = get_subst(bqm, submap, subidx, val2[2:], val1[1]*val2[1])
          add_bqm(bqm, (s1, s2), val1[1]*val2[1])
      elif val1[0] == PQ and val2[0] == CONSTP:
        if val2[2] in val1[2:]:
          add_bqm(bqm, val1[2:], val1[1]*val2[1])
        else: 
          s1, subidx = get_subst(bqm, submap, subidx, val1[2:], val1[1]*val2[1])
          add_bqm(bqm, (val2[2], s1), val1[1]*val2[1])
      elif val1[0] == PQ and val2[0] == CONST:
        add_bqm(bqm, val1[2:], val1[1]*val2[1])
      elif val1[0] == CONSTP and val2[0] == PQ:
        if val1[2] in val2[2:]:
          add_bqm(bqm, val2[2:], val1[1]*val2[1])
        else:
          s2, subidx = get_subst(bqm, submap, subidx, val2[2:], val1[1]*val2[1])
          add_bqm(bqm, (val1[2], s2), val1[1]*val2[1])
      elif val1[0] == CONSTP and val2[0] == CONSTP:
        add_bqm(bqm, (val1[2], val2[2]), val1[1]*val2[1])
      elif val1[0] == CONSTP and val2[0] == CONST:
        add_bqm(bqm, (val1[2], val1[2]), val1[1]*val2[1])
      elif val1[0] == CONST and val2[0] == PQ:
        add_bqm(bqm, val2[2:], val1[1]*val2[1])
      elif val1[0] == CONST and val2[0] == CONSTP:
        add_bqm(bqm, (val2[2], val2[2]), val1[1]*val2[1])
      elif val1[0] == CONST and val2[0] == CONST:
        const += val1[1] * val2[1]
      else: assert False
  return bqm, const, submap, subidx
def add_cols(num1, num2):
  n1, n2 = len(num1), len(num2)
  m = max(n1, n2)
  num = [[] for _ in range(m)]
  for i in range(m):
    if i < n1: num[i].extend(num1[i])
    if i < n2: num[i].extend(num2[i])
  return num
def consolidate_col(col):
  d = {}
  for c in col:
    key = (c[0], *c[2:])
    if not key in d: d[key] = 0
    d[key] += c[1]
  return [(x[0], d[x], *x[1:]) for x in d if d[x] != 0]
def provable_relation_subst(p, provable_relations):
  if p in provable_relations:
    r = provable_relations[p]
    if isinstance(r, tuple):
      if r[0]: return [(CONST, 1), (CONSTP, -1, r[1])]
      else: return [(CONSTP, 1, r[1])]
    elif r: return [(CONST, 1)]
    else: return []
  else: return [(CONSTP, 1, p)]
def mul_pq(p, q):
  num = []
  for val1 in p:
    for val2 in q:      
      if val1[0] == PQ and val2[0] == CONST:
        num.append((PQ, val1[1]*val2[1], *val1[2:]))
      elif val1[0] == CONSTP and val2[0] == CONSTP:
        if val1[2] == val2[2]: num.append((CONSTP, val1[1]*val1[1], val1[2]))
        else: num.append((PQ, val1[1]*val2[1], val1[2] if val1[2] <= val2[2] else val2[2], val2[2] if val1[2] <= val2[2] else val1[2]))
      elif val1[0] == CONSTP and val2[0] == CONST:
        num.append((CONSTP, val1[1]*val2[1], val1[2]))
      elif val1[0] == CONST and val2[0] == PQ:
        num.append((PQ, val1[1]*val2[1], *val2[2:]))
      elif val1[0] == CONST and val2[0] == CONSTP:
        num.append((CONSTP, val1[1]*val2[1], val2[2]))
      elif val1[0] == CONST and val2[0] == CONST:
        num.append((CONST, val1[1]*val2[1]))
      else: assert False
  return consolidate_col(num)
def propogate_duplicates(num):
  for i, col in enumerate(num):
    d = {}
    for x in col:
      x = tuple(x)
      if not x in d: d[x] = 0
      d[x] += 1
    for x in d:
      while d[x] >= 2:
        xr = list(x)
        col.remove(xr); col.remove(xr)
        if i+1==len(num): num.append([]) #this is a problem if twos complement numbers are present! 
        if i+1<len(num): num[i+1].append(xr)
        d[x] -= 2
  return num
def qubo_column_addsub(columns, subcols, bqm, const, submap, subidx, target=None, onlycarry=False, blocksize=32, delayprop=True):
  if target is not None:
    # Enforce columns - subcols == target by treating every set target bit as
    # a constant term on the subtraction side.  Keeping a non-None sentinel
    # suppresses result-bit creation below while allowing the normal carry
    # bounds to account for the fixed target.
    subcols = add_cols(
      subcols,
      [[[(CONST, 1)]] if bit else [] for bit in target],
    )
    target = []
  columns, subcols = propogate_duplicates(columns), propogate_duplicates(subcols)
  #optimal ILP provable formula is simply proving (a+b=2*c+2*d+4*e+4*f)==(8*j+4*i+2*h+g) by subtracting and squaring
  #block_size==1 is base case, block_size==3 (since 4^3==64) is best for int8, block_size==6 is best for float16 (since 4^15==2^30, but mantissa 11+1 makes for 4^6==2^12)
  if delayprop: return columns, subcols, bqm, const, submap, subidx
  blocksize = 1 if onlycarry else blocksize #10
  num = [] if target is None else None
  # Coefficients can be larger than one (especially in Toom evaluation and
  # interpolation constraints), so counting polynomials is not a safe width
  # bound.  Sum absolute coefficient magnitudes to avoid silently dropping a
  # final carry.
  totalpos = sum(
    sum(sum(abs(term[1]) for term in polynomial) for polynomial in column)
    << bit
    for bit, column in enumerate(columns)
  )
  totalneg = sum(
    sum(sum(abs(term[1]) for term in polynomial) for polynomial in column)
    << bit
    for bit, column in enumerate(subcols)
  )
  resultbits = max(
    (totalpos+totalneg).bit_length(), len(columns), len(subcols)
  )
  #if not target is None: subcols = add_cols(subcols, [[[(CONST, (1<<i))]] if x else [] for i, x in enumerate(target)])
  while len(subcols) < resultbits: subcols.append([])
  while len(columns) < resultbits: columns.append([])
  origcols, origsubs = [[[z for z in y] for y in x] for x in columns], [[[z for z in y] for y in x] for x in subcols]
  colidx = 0
  while colidx < len(columns):
    startidx, block = colidx, []
    while colidx < len(columns) and len(block) < blocksize:
      col = columns[colidx]
      if len(block) == 0 and len(col) == 1 and len(col[0]) == 1 and len(subcols[colidx]) == 0 and target is None: #avoid introducing variables for trivial case
        num.append(col); startidx +=1; colidx += 1; continue
      block.append((col, subcols[colidx]))
      colidx += 1
    col, block_min, block_max = [], 0, 0
    def polynomial_bounds(polynomial):
      lower, upper = 0, 0
      for term in polynomial:
        coefficient = term[1]
        if term[0] == CONST:
          lower += coefficient
          upper += coefficient
        else:
          lower += min(0, coefficient)
          upper += max(0, coefficient)
      return lower, upper
    for i, (pcol, ncol) in enumerate(block):
      for polynomial in pcol:
        lower, upper = polynomial_bounds(polynomial)
        block_min += lower << i
        block_max += upper << i
      for polynomial in ncol:
        lower, upper = polynomial_bounds(polynomial)
        block_min -= upper << i
        block_max -= lower << i
      col.extend([mul_pq([(CONST, (1<<i))], x) for x in pcol])
      col.extend([mul_pq([(CONST, -(1<<i))], x) for x in ncol])
    maxneg, maxpos = max(0, -block_min), max(0, block_max)
    carryoffset = -(-maxneg >> len(block))
    maxcarry = (maxpos >> len(block)) + carryoffset
    if colidx >= resultbits: carryoffset, maxcarry = 0, 0
    carryvar = [make_sym('c'+str(subidx+i)) for i in range(maxcarry.bit_length())]
    subidx += maxcarry.bit_length()
    carryvar = [x[0] for x in carryvar]
    carry = [[[(CONSTP, 1, x)]] for x in carryvar]
    numcoeffs = [] if maxcarry == 0 else [1<<i for i in range(maxcarry.bit_length()-1)] + [1+maxcarry-(1<<(maxcarry.bit_length()-1))]
    carry = limit_var(carry, numcoeffs)
    if carryoffset != 0: col.append([(CONST, carryoffset<<len(block))])
    for i in range(len(block)):
      if onlycarry: pass
      elif target is None:
        s = 'c' + str(subidx); subidx+= 1
        submap[s] = (1<<i, [x for y in col for x in y])
        col.append([(CONSTP, -(1<<i), s)])
        num.append([[(CONSTP, 1, s)]])
    def bits_to_int(x):
      return sum(x<<i for i,x in enumerate(x))
    for i, xi in enumerate(carryvar):
      submap[xi] = ([col], NARYFUNC, lambda vs, i=i, block=block, numcoeffs=numcoeffs: (num_to_num_limit_pow2(bits_to_int(vs) >> len(block), numcoeffs) >> i) & 1)
    assert len(carry[:-1] if len(carry) != 0 and carry[-1]==[] else carry) <= len(columns[startidx+len(block):]), (carry, columns[startidx+len(block):])
    columns[startidx+len(block):] = add_cols(columns[startidx+len(block):], carry[:-1] if len(carry) != 0 and carry[-1]==[] else carry)
    if carryoffset != 0: subcols[startidx+len(block):] = add_cols(subcols[startidx+len(block):], [[[(CONST, 1)]] if (carryoffset >> i) & 1 else [] for i in range(carryoffset.bit_length())])
    col = col + [mul_pq([(CONST, -(1<<(len(block)+i)))], x) for i, ncol in enumerate(carry) for x in ncol]
    #square each column and add to the QUBO with substitutions applied on p_i*p_j or q_i*q_j to have at most len(p)^2+len(q)^2 substitutions
    col = [x for y in col for x in y]
    submap[subidx] = ([[]], [[col]], [[]]); subidx+=1
    col = consolidate_col(col)
    if onlycarry: num.append([col])
    else: bqm, const, submap, subidx = mul_for_bqm(bqm, const, submap, subidx, col, col)
  submap[subidx] = ([] if num is None else num, origcols, origsubs); subidx+=1
  return num, [], bqm, const, submap, subidx
def twos_complement_cols(num, bitwidth):
  #num = [[(CONST, 1) if x == (CONST, -1) else x for x in col] for col in num]
  #print(num) #*sum(1 for z in col if z[0] != CONST or z[1] < 0)
  complement = [[consolidate_col([(CONST, 1)]+[(x[0], -x[1], *x[2:]) for x in y]) for y in col] for i, col in enumerate(num)]
  return add_cols([[[(CONST, 1)]]], complement + [[[(CONST, 1)]]]*(bitwidth-len(num))) #sign extend, can assume 1 because ~0+1==0  + [[[(CONST, -1)]]]
#https://www.crypt-security.com/site/wp-content/uploads/2018/05/WhatAboutToomCookMatricesOptimality.pdf, cannot be power of 2 for Toom-3 or k=5 and beyond
#https://dergipark.org.tr/en/download/article-file/2160206 Karatsuba 3-way multiplication is less efficient
def toom_cook_probe(k):
  import numpy as np
  import itertools
  choices = [[0]*(k-1)+[1]] + [[x**i for i in range(k)] for x in [x//2 if (x-1) & 1 != 0 else -(x//2) for x in range(1, (2*k)+2)]+[1/(1<<(x//2)) if (x-1) & 1 != 0 else -1/(1<<(x//2)) for x in range(2, (2*k)+4)]]
  print(len(choices), k)
  for choice in itertools.combinations(choices, k):
    result = np.linalg.inv(choice)
    if np.array_equal(np.floor(result*(1<<(k+1))), result*(1<<(k+1))):
      return choice
#https://en.wikipedia.org/wiki/Toom%E2%80%93Cook_multiplication
#assert toom_cook_probe(1) == ([1],) #Grade-school/Toom-1
#assert toom_cook_probe(2) == ([0, 1], [1, 0]) #Grade-school/Toom-1.5
#assert toom_cook_probe(3) == ([0, 0, 1], [1, 0, 0], [1, 1, 1]) #Karatsuba/Toom-2
#assert toom_cook_probe(4) == ([0, 0, 0, 1], [1, 0, 0, 0], [1, 1, 1, 1], [1, -1, 1, -1]) #Toom-2.5
#assert toom_cook_probe(5) == None, toom_cook_probe(5) #Toom-3
#assert toom_cook_probe(6) == None, toom_cook_probe(6)
#assert toom_cook_probe(7) == None, toom_cook_probe(7) #Toom-4
#assert toom_cook_probe(8) == None, toom_cook_probe(8)      
#http://www.bodrato.it/toom-cook/
def toom_cook_3(a, b):
  m = max((a-1).bit_length()//3, (b-1).bit_length()//3)+1 #splitting
  u2, u1, u0 = a >> (2*m), (a >> m) & ((1<<m)-1), a & ((1<<m)-1)
  v2, v1, v0 = b >> (2*m), (b >> m) & ((1<<m)-1), b & ((1<<m)-1)
  w3, w2 = u0+u2, v0+v2 #Evaluation[1]: 5*2 add/sub, 2 shift; 5mul (n)
  w0, w4 = w3-u1, w2-v1
  w3, w2 = w3+u1, w2+v1
  w1, w2 = w3*w2, w0*w4
  w0, w4 = ((w0+u2)<<1)-u0, ((w4+v2)<<1)-v0
  w3 = w0*w4
  w0, w4 = u0*v0, u2*v2
  w3 = (w3-w1)//3 #Interpolation[2]: 8 add/sub, 3 shift, 1 Sdiv (2n)
  w1 = (w1-w2)>>1
  w2 = w2-w0
  w3 = ((w2-w3)>>1)+(w4<<1)
  w2 = w2 + w1
  w3 = (w4<<m)+w3 #Early recomposition[3]:
  w1 = (w2<<m)+w1
  w1 = w1 - w3
  w = (w3<<(3*m))+(w1<<m)+w0 #Final recomposition:
  assert w == a * b, (w, a*b)
  return w


def toom_cook_k(a, b, k=3):
  """Multiply nonnegative integers with exact generic Toom-Cook arithmetic.

  This reference implementation deliberately uses rational interpolation so
  that it can validate evaluation schedules without floating-point rounding.
  It is an arithmetic oracle, not a QUBO encoding: an exact QUBO Toom-Cook
  builder must separately constrain the non-power-of-two exact divisions.
  """
  from fractions import Fraction
  if not isinstance(k, int) or k < 2:
    raise ValueError("k must be an integer greater than or equal to 2")
  if a < 0 or b < 0:
    raise ValueError("toom_cook_k currently accepts nonnegative integers")
  if a == 0 or b == 0:
    return 0

  limb_bits = max(1, (max(a.bit_length(), b.bit_length()) + k - 1)//k)
  limb_mask = (1 << limb_bits)-1
  left = [(a >> (limb_bits*i)) & limb_mask for i in range(k)]
  right = [(b >> (limb_bits*i)) & limb_mask for i in range(k)]
  points = [0]
  for value in range(1, k):
    points.extend((value, -value))
  points = points[:2*k-1]

  def evaluate(coefficients, point):
    result = 0
    for coefficient in reversed(coefficients):
      result = result*point + coefficient
    return result

  augmented = [
    [Fraction(point**degree) for degree in range(2*k-1)]
    + [Fraction(evaluate(left, point)*evaluate(right, point))]
    for point in points
  ]
  for pivot in range(2*k-1):
    pivot_row = next(
      row for row in range(pivot, 2*k-1)
      if augmented[row][pivot] != 0
    )
    augmented[pivot], augmented[pivot_row] = (
      augmented[pivot_row], augmented[pivot]
    )
    scale = augmented[pivot][pivot]
    augmented[pivot] = [value/scale for value in augmented[pivot]]
    for row in range(2*k-1):
      if row == pivot:
        continue
      scale = augmented[row][pivot]
      if scale != 0:
        augmented[row] = [
          value-scale*pivot_value
          for value, pivot_value in zip(augmented[row], augmented[pivot])
        ]
  coefficients = [row[-1] for row in augmented]
  if any(value.denominator != 1 for value in coefficients):
    raise ArithmeticError("Toom-Cook interpolation was not exact")
  result = sum(
    int(value) << (limb_bits*degree)
    for degree, value in enumerate(coefficients)
  )
  assert result == a*b
  return result
#toom_cook_3(2349082349082342, 23490234890284903)
#fortunately magic number multiplication has a signed version
#https://github.com/hcs0/Hackers-Delight/blob/master/magicg.py.txt
def magicg(nmax, d):
   nc = ((nmax + 1)//d)*d - 1
   nbits = len(bin(nmax)) - 2
   for p in range(0, 2*nbits + 1):
      if 2**p > nc*(d - (2**p)%d):
         m = (2**p + d - (2**p)%d)//d
         return (m, p)
   assert False, "Can't find p, something is wrong."
#m, p = magicg((1<<8)-1, 3)
#assert all(((x*m)>>p)+(1 if x<0 else 0)==x//3 for x in range(-1<<8, 1<<8) if x%3==0)
def generic_mul_qubo(
    num1, num2, bqm, const, submap, subidx, delayprop=True, basecase=18,
    blocksize=32,
):
  n1, n2 = len(num1), len(num2)
  if n1 <= basecase or n2 <= basecase: #3 is smallest base case due to growth in mid without var limiting
    return gradeschool_mul_qubo(num1, num2, bqm, const, submap, subidx, delayprop=delayprop)
  else:
    return karatsuba_mul_qubo(
      num1, num2, bqm, const, submap, subidx,
      delayprop=delayprop, basecase=basecase, blocksize=blocksize,
    )
def gradeschool_mul_qubo(num1, num2, bqm, const, submap, subidx, delayprop=True):
  n1, n2 = len(num1), len(num2)
  numbits = (sum((1<<i)*len(x) for i, x in enumerate(num1)) * sum((1<<i)*len(x) for i, x in enumerate(num2))).bit_length()
  s = [[] for _ in range(numbits)]
  for i in range(n1):
    for j in range(n2):
      for col1 in num1[i]:
        for col2 in num2[j]:
          res = mul_pq(col1, col2)
          if res != []: s[i+j].append(res)
  return qubo_column_addsub(s, [], bqm, const, submap, subidx, delayprop=delayprop)
def karatsuba_mul_qubo(
    num1, num2, bqm, const, submap, subidx, delayprop=True, basecase=18,
    var_limit=True, blocksize=32,
):
  n1, n2 = len(num1), len(num2)
  m = max(n1, n2) #; m2 = (m + 1) // 2 #m // 2
  m2 = min((x for x in range(m)), key=lambda x: abs(sum(len(z) for z in num1[:x])+sum(len(z) for z in num2[:x])-sum(len(z) for z in num1[x:])-sum(len(z) for z in num2[x:])))
  high1, low1 = num1[m2:], num1[:m2]
  high2, low2 = num2[m2:], num2[:m2]
  z0, z0sub, bqm, const, submap, subidx = generic_mul_qubo(
    low1, low2, bqm, const, submap, subidx,
    delayprop=delayprop, basecase=basecase, blocksize=blocksize,
  )
  mid1max = sum(len(x)<<i for i, x in enumerate(low1)) + sum(len(x)<<i for i, x in enumerate(high1))  
  def bits_to_int(x):
    return sum(x<<i for i,x in enumerate(x))
  if var_limit:
    mid1var = [make_sym('s'+str(subidx+i)) for i in range(mid1max.bit_length())]
    subidx += mid1max.bit_length()
    mid1var = [x[0] for x in mid1var]
    mid1 = [[[(CONSTP, 1, x)]] for x in mid1var]
    numcoeffs1 = [1<<i for i in range(mid1max.bit_length()-1)] + [1+mid1max-(1<<(mid1max.bit_length()-1))]
    mid1 = limit_var(mid1, numcoeffs1)
    for i, xi in enumerate(mid1var):
      submap[xi] = (add_cols(low1, high1), NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(bits_to_int(vs), numcoeffs1) >> i) & 1)
    _, _, bqm, const, submap, subidx = qubo_column_addsub(
      add_cols(low1, high1), add_cols(mid1, []), bqm, const, submap,
      subidx, target=[], blocksize=blocksize, delayprop=False)
  else:
    mid1, _, bqm, const, submap, subidx = qubo_column_addsub(
      add_cols(low1, high1) + [[] for _ in range(mid1max.bit_length()-max(len(low1), len(high1)))], [], bqm, const, submap, subidx, delayprop=False)
  if num1==num2: mid2, mid2max = mid1, mid1max
  else:
    mid2max = sum(len(x)<<i for i, x in enumerate(low2)) + sum(len(x)<<i for i, x in enumerate(high2))
    if var_limit:
      mid2var = [make_sym('s'+str(subidx+i)) for i in range(mid2max.bit_length())]
      subidx += mid2max.bit_length()
      mid2var = [x[0] for x in mid2var]
      mid2 = [[[(CONSTP, 1, x)]] for x in mid2var]
      numcoeffs2 = [1<<i for i in range(mid2max.bit_length()-1)] + [1+mid2max-(1<<(mid2max.bit_length()-1))]
      mid2 = limit_var(mid2, numcoeffs2)
      for i, xi in enumerate(mid2var):
        submap[xi] = (add_cols(low2, high2), NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(bits_to_int(vs), numcoeffs2) >> i) & 1)
      _, _, bqm, const, submap, subidx = qubo_column_addsub(
        add_cols(low2, high2), add_cols(mid2, []), bqm, const, submap,
        subidx, target=[], blocksize=blocksize, delayprop=False)
    else:
      mid2, _, bqm, const, submap, subidx = qubo_column_addsub(
            add_cols(low2, high2) + [[] for _ in range(mid2max.bit_length()-max(len(low2), len(high2)))], [], bqm, const, submap, subidx, delayprop=False)
  z1, z1sub, bqm, const, submap, subidx = generic_mul_qubo(
    mid1, mid2, bqm, const, submap, subidx,
    delayprop=delayprop, basecase=basecase, blocksize=blocksize,
  )
  z2, z2sub, bqm, const, submap, subidx = generic_mul_qubo(
    high1, high2, bqm, const, submap, subidx,
    delayprop=delayprop, basecase=basecase, blocksize=blocksize,
  )
  bitlen = (mid1max*mid2max).bit_length()
  z1, z1sub = z1[:bitlen], z1sub[:bitlen]
  #maxbits = (sum((1<<i)*len(x) for i, x in enumerate(num1)) * sum((1<<i)*len(x) for i, x in enumerate(num2))).bit_length()  
  columns = add_cols([[]]*(2*m2) + z2, add_cols([[]]*m2 + add_cols(z1, add_cols(z2sub, z0sub)), z0))
  subcols = add_cols([[]]*(2*m2) + z2sub, add_cols([[]]*m2 + add_cols(z1sub, add_cols(z2, z0)), z0sub))
  return qubo_column_addsub(
    columns, subcols, bqm, const, submap, subidx,
    blocksize=blocksize, delayprop=delayprop,
  )


def get_multiplication_factoring_qubo(
    target, pbits, qbits, method="karatsuba", basecase=18, blocksize=1,
    toom_k=3, toom_schedule="balanced",
):
  """Build a fixed-product factoring QUBO without solving or printing.

  The returned tuple is ``(p_variables, q_variables, bqm, constant,
  substitution_map, next_substitution_index)``.  ``method`` may be
  ``"gradeschool"``, ``"karatsuba"``, or ``"toom"``.  Convenience names
  ``"toom2"``, ``"toom3"``, ``"toom3_gmp"``, ``"toom3_cook"``,
  ``"toom4"``, and ``"toom4_cook"`` select common Toom parameters.
  """
  if target < 0:
    raise ValueError("target must be nonnegative")
  if pbits < 1 or qbits < 1:
    raise ValueError("operand widths must be positive")
  if target >= 1 << (pbits+qbits):
    raise ValueError("target does not fit the requested operand widths")
  toom_methods = {
    "toom": (toom_k, toom_schedule),
    "toom2": (2, toom_schedule),
    "toom3": (3, toom_schedule),
    "toom3_gmp": (3, "gmp"),
    "toom3_cook": (3, "cook"),
    "toom4": (4, toom_schedule),
    "toom4_cook": (4, "cook"),
  }
  if method not in {"gradeschool", "karatsuba", *toom_methods}:
    raise ValueError(f"unsupported multiplication QUBO method: {method!r}")
  if method in toom_methods:
    selected_k, selected_schedule = toom_methods[method]
    return get_toom_cook_factoring_qubo(
      target,
      pbits,
      qbits,
      k=selected_k,
      schedule=selected_schedule,
      basecase=basecase,
      blocksize=blocksize,
    )

  pvars = [variable[0] for variable in var_to_bits("p", pbits)]
  qvars = [variable[0] for variable in var_to_bits("q", qbits)]
  left = [[[(CONSTP, 1, variable)]] for variable in pvars]
  right = [[[(CONSTP, 1, variable)]] for variable in qvars]
  bqm, const, submap, subidx = {}, 0, {}, 0
  if method == "gradeschool":
    columns, subcols, bqm, const, submap, subidx = gradeschool_mul_qubo(
      left, right, bqm, const, submap, subidx, delayprop=True,
    )
  else:
    columns, subcols, bqm, const, submap, subidx = karatsuba_mul_qubo(
      left, right, bqm, const, submap, subidx,
      delayprop=True, basecase=basecase, blocksize=blocksize,
    )
  _, _, bqm, const, submap, subidx = qubo_column_addsub(
    columns, subcols, bqm, const, submap, subidx,
    target=integer_to_bits(target), blocksize=blocksize, delayprop=False,
  )
  return pvars, qvars, bqm, const, submap, subidx


def get_qubo_metrics(bqm, input_variables=()):
  """Return stable structural metrics for this project's sparse BQM format."""
  nonzero = {key: value for key, value in bqm.items() if value != 0}
  variables = {variable for key in nonzero for variable in key}
  inputs = set(input_variables)
  return {
    "variables": len(variables),
    "input_variables": len(variables & inputs),
    "auxiliary_variables": len(variables-inputs),
    "linear_terms": sum(left == right for left, right in nonzero),
    "quadratic_terms": sum(left != right for left, right in nonzero),
    "terms": len(nonzero),
    "max_abs_coefficient": max(map(abs, nonzero.values()), default=0),
  }


def bounded_binary_coefficients(max_value):
  """Return binary-like weights representing every integer in [0, max_value].

  The final (possibly non-power-of-two) weight keeps the encoding bounded
  without adding a comparator.  Multiple bit strings may represent the same
  value, which is harmless for slack, quotient, and remainder variables.
  """
  if not isinstance(max_value, int) or max_value < 0:
    raise ValueError("max_value must be a nonnegative integer")
  if max_value == 0:
    return ()
  width = max_value.bit_length()
  return tuple(
    [1 << bit for bit in range(width-1)]
    + [max_value+1-(1 << (width-1))]
  )


def floor_div_const_qubo(
    dividend_columns, max_dividend, divisor, bqm, const, submap, subidx,
    exact=False, label="div", blocksize=1,
):
  """Constrain ``dividend = divisor*quotient + remainder``.

  ``dividend_columns`` is a nonnegative little-endian symbolic number bounded
  by ``max_dividend``.  For floor division, the remainder is bounded to
  ``0..divisor-1``; for exact division it is fixed to zero.  The returned
  tuple starts with quotient/remainder variables and their bounded weights,
  followed by the usual QUBO construction state.
  """
  if not isinstance(max_dividend, int) or max_dividend < 0:
    raise ValueError("max_dividend must be a nonnegative integer")
  if not isinstance(divisor, int) or divisor <= 0:
    raise ValueError("divisor must be a positive integer")

  quotient_coeffs = bounded_binary_coefficients(max_dividend//divisor)
  remainder_coeffs = (
    () if exact
    else bounded_binary_coefficients(min(divisor-1, max_dividend))
  )
  quotient = [
    variable[0]
    for variable in var_to_bits(
      f"{label}_q_{subidx}_", len(quotient_coeffs)
    )
  ]
  remainder = [
    variable[0]
    for variable in var_to_bits(
      f"{label}_r_{subidx}_", len(remainder_coeffs)
    )
  ]
  quotient_raw = [[[(CONSTP, 1, variable)]] for variable in quotient]
  remainder_raw = [[[(CONSTP, 1, variable)]] for variable in remainder]
  quotient_columns = limit_var(quotient_raw, quotient_coeffs)
  remainder_columns = limit_var(remainder_raw, remainder_coeffs)
  scaled_quotient = limit_var(
    quotient_raw, tuple(divisor*weight for weight in quotient_coeffs)
  )
  source_columns = [
    [[term for term in polynomial] for polynomial in column]
    for column in dividend_columns
  ]

  def columns_to_int(values):
    return sum(value << bit for bit, value in enumerate(values))

  for bit, variable in enumerate(quotient):
    submap[variable] = (
      source_columns,
      NARYFUNC,
      lambda values, bit=bit, quotient_coeffs=quotient_coeffs: (
        num_to_num_limit_pow2(
          columns_to_int(values)//divisor, quotient_coeffs
        ) >> bit
      ) & 1,
    )
  for bit, variable in enumerate(remainder):
    submap[variable] = (
      source_columns,
      NARYFUNC,
      lambda values, bit=bit, remainder_coeffs=remainder_coeffs: (
        num_to_num_limit_pow2(
          columns_to_int(values) % divisor, remainder_coeffs
        ) >> bit
      ) & 1,
    )

  _, _, bqm, const, submap, subidx = qubo_column_addsub(
    [
      [[term for term in polynomial] for polynomial in column]
      for column in dividend_columns
    ],
    add_cols(scaled_quotient, remainder_columns),
    bqm,
    const,
    submap,
    subidx,
    target=[],
    blocksize=blocksize,
    delayprop=False,
  )
  return (
    quotient,
    remainder,
    quotient_coeffs,
    remainder_coeffs,
    quotient_columns,
    remainder_columns,
    bqm,
    const,
    submap,
    subidx,
  )


def get_floor_div_const_qubo(
    max_dividend, divisor, exact=False, blocksize=1,
):
  """Build a standalone bounded unsigned constant-division QUBO."""
  dividend_coeffs = bounded_binary_coefficients(max_dividend)
  dividend = [
    variable[0]
    for variable in var_to_bits("dividend_", len(dividend_coeffs))
  ]
  dividend_columns = limit_var(
    [[[(CONSTP, 1, variable)]] for variable in dividend],
    dividend_coeffs,
  )
  result = floor_div_const_qubo(
    dividend_columns,
    max_dividend,
    divisor,
    {},
    0,
    {},
    0,
    exact=exact,
    blocksize=blocksize,
  )
  return (dividend, dividend_coeffs, *result)


def _copy_columns(columns):
  return [
    [[term for term in polynomial] for polynomial in column]
    for column in columns
  ]


def _constant_columns(value):
  if value < 0:
    raise ValueError("_constant_columns requires a nonnegative value")
  return [
    [[(CONST, 1)]] if (value >> bit) & 1 else []
    for bit in range(value.bit_length())
  ]


def _scale_columns(columns, coefficient):
  if coefficient == 0:
    return [[] for _ in columns]
  return [
    [mul_pq([(CONST, coefficient)], polynomial) for polynomial in column]
    for column in columns
  ]


def _signed_weighted_variable_columns(variables, weights):
  """Split a signed weighted sum of binary variables into positive/negative."""
  if len(variables) != len(weights):
    raise ValueError("variables and weights must have equal lengths")
  positive, negative = [], []
  max_bits = max((abs(weight).bit_length() for weight in weights), default=0)
  positive = [[] for _ in range(max_bits)]
  negative = [[] for _ in range(max_bits)]
  for variable, weight in zip(variables, weights):
    destination = positive if weight >= 0 else negative
    for bit in range(abs(weight).bit_length()):
      if (abs(weight) >> bit) & 1:
        destination[bit].append([(CONSTP, 1, variable)])
  return positive, negative


def get_toom_cook_evaluation_points(k, schedule="balanced"):
  """Return finite points plus ``None`` for infinity for a Toom-k schedule.

  ``balanced`` uses small alternating signed points.  For k=3 this is GMP's
  0, 1, -1, 2, infinity schedule.  ``cook`` uses the original nonnegative
  0, 1, ..., 2k-3, infinity schedule, useful as a coefficient/variable
  baseline.

  Sources:
  https://gmplib.org/manual/Toom-3_002dWay-Multiplication
  https://www.crypt-security.com/site/wp-content/uploads/2018/05/WhatAboutToomCookMatricesOptimality.pdf
  """
  if not isinstance(k, int) or k < 2:
    raise ValueError("k must be an integer greater than or equal to 2")
  if schedule in {"gmp", "gmp_toom3"}:
    if k != 3:
      raise ValueError("the GMP schedule is specifically a Toom-3 schedule")
    return (0, 1, -1, 2, None)
  if schedule == "cook":
    return tuple(range(2*k-2)) + (None,)
  if schedule != "balanced":
    raise ValueError(f"unsupported Toom-Cook schedule: {schedule!r}")
  points = [0]
  magnitude = 1
  while len(points) < 2*k-2:
    points.append(magnitude)
    if len(points) < 2*k-2:
      points.append(-magnitude)
    magnitude += 1
  return tuple(points) + (None,)


def get_toom_cook_factoring_qubo(
    target, pbits, qbits, k=3, schedule="balanced", basecase=18,
    blocksize=1,
):
  """Build a fixed-product Toom-Cook QUBO using direct interpolation.

  Classical Toom interpolation chains use exact divisions.  In a QUBO those
  chains are valid (see :func:`floor_div_const_qubo`), but each quotient is
  extra state.  This builder instead introduces the nonnegative product
  coefficients and constrains the evaluation matrix directly.  It therefore
  has the same exact integer semantics without materializing interpolation
  quotients merely to eliminate them again.
  """
  if target < 0:
    raise ValueError("target must be nonnegative")
  if pbits < 1 or qbits < 1:
    raise ValueError("operand widths must be positive")
  if target >= 1 << (pbits+qbits):
    raise ValueError("target does not fit the requested operand widths")
  points = get_toom_cook_evaluation_points(k, schedule)
  limb_bits = (max(pbits, qbits)+k-1)//k
  pvars = [variable[0] for variable in var_to_bits("p", pbits)]
  qvars = [variable[0] for variable in var_to_bits("q", qbits)]
  psource = [[[(CONSTP, 1, variable)]] for variable in pvars]
  qsource = [[[(CONSTP, 1, variable)]] for variable in qvars]
  input_source = _copy_columns(psource+qsource)
  plimbs = [
    pvars[limb*limb_bits:min((limb+1)*limb_bits, pbits)]
    for limb in range(k)
  ]
  qlimbs = [
    qvars[limb*limb_bits:min((limb+1)*limb_bits, qbits)]
    for limb in range(k)
  ]
  pmax = [(1 << len(limb))-1 for limb in plimbs]
  qmax = [(1 << len(limb))-1 for limb in qlimbs]
  coefficient_maxima = [
    sum(
      pmax[left]*qmax[degree-left]
      for left in range(k)
      if 0 <= degree-left < k
    )
    for degree in range(2*k-1)
  ]

  bqm, const, submap, subidx = {}, 0, {}, 0
  coefficient_vars, coefficient_coeffs, coefficient_columns = [], [], []

  def input_values(values):
    left = sum(value << bit for bit, value in enumerate(values[:pbits]))
    right = sum(value << bit for bit, value in enumerate(values[pbits:]))
    left_limbs = [
      (left >> (limb_bits*limb)) & ((1 << limb_bits)-1)
      for limb in range(k)
    ]
    right_limbs = [
      (right >> (limb_bits*limb)) & ((1 << limb_bits)-1)
      for limb in range(k)
    ]
    return [
      sum(
        left_limbs[index]*right_limbs[degree-index]
        for index in range(k)
        if 0 <= degree-index < k
      )
      for degree in range(2*k-1)
    ]

  for degree, maximum in enumerate(coefficient_maxima):
    weights = bounded_binary_coefficients(maximum)
    variables = [
      variable[0]
      for variable in var_to_bits(
        f"tc{k}_coef_{degree}_", len(weights)
      )
    ]
    raw = [[[(CONSTP, 1, variable)]] for variable in variables]
    columns = limit_var(raw, weights)
    coefficient_vars.append(variables)
    coefficient_coeffs.append(weights)
    coefficient_columns.append(columns)
    for bit, variable in enumerate(variables):
      submap[variable] = (
        input_source,
        NARYFUNC,
        lambda values, bit=bit, degree=degree, weights=weights: (
          num_to_num_limit_pow2(input_values(values)[degree], weights) >> bit
        ) & 1,
      )

  def constrain_evaluation(variables, point, prefix):
    nonlocal bqm, const, submap, subidx
    weights = [
      (1 << (bit % limb_bits)) * point**(bit//limb_bits)
      for bit in range(len(variables))
    ]
    minimum = sum(min(0, weight) for weight in weights)
    maximum = sum(max(0, weight) for weight in weights)
    shifted_maximum = maximum-minimum
    eval_coeffs = bounded_binary_coefficients(shifted_maximum)
    eval_vars = [
      variable[0]
      for variable in var_to_bits(
        f"tc{k}_{prefix}_{point}_{subidx}_", len(eval_coeffs)
      )
    ]
    raw = [[[(CONSTP, 1, variable)]] for variable in eval_vars]
    eval_columns = limit_var(raw, eval_coeffs)
    positive, negative = _signed_weighted_variable_columns(
      variables, weights
    )
    positive = add_cols(positive, _constant_columns(-minimum))
    for bit, variable in enumerate(eval_vars):
      source = psource if variables is pvars else qsource
      submap[variable] = (
        source,
        NARYFUNC,
        lambda values, bit=bit, weights=weights, minimum=minimum,
        eval_coeffs=eval_coeffs: (
          num_to_num_limit_pow2(
            sum(value*weight for value, weight in zip(values, weights))
            - minimum,
            eval_coeffs,
          ) >> bit
        ) & 1,
      )
    _, _, bqm, const, submap, subidx = qubo_column_addsub(
      _copy_columns(positive),
      add_cols(_copy_columns(negative), _copy_columns(eval_columns)),
      bqm,
      const,
      submap,
      subidx,
      target=[],
      blocksize=blocksize,
      delayprop=False,
    )
    return eval_columns, minimum, maximum

  for point in points:
    if point is None:
      left = [
        [[(CONSTP, 1, variable)]]
        for variable in plimbs[-1]
      ]
      right = [
        [[(CONSTP, 1, variable)]]
        for variable in qlimbs[-1]
      ]
      if left and right:
        product, product_sub, bqm, const, submap, subidx = (
          generic_mul_qubo(
            left,
            right,
            bqm,
            const,
            submap,
            subidx,
            delayprop=True,
            basecase=basecase,
            blocksize=blocksize,
          )
        )
      else:
        product, product_sub = [], []
      _, _, bqm, const, submap, subidx = qubo_column_addsub(
        _copy_columns(product),
        add_cols(
          _copy_columns(product_sub),
          _copy_columns(coefficient_columns[-1]),
        ),
        bqm,
        const,
        submap,
        subidx,
        target=[],
        blocksize=blocksize,
        delayprop=False,
      )
      continue

    left_eval, left_minimum, _ = constrain_evaluation(
      pvars, point, "p"
    )
    right_eval, right_minimum, _ = constrain_evaluation(
      qvars, point, "q"
    )
    product, product_sub, bqm, const, submap, subidx = generic_mul_qubo(
      left_eval,
      right_eval,
      bqm,
      const,
      submap,
      subidx,
      delayprop=True,
      basecase=basecase,
      blocksize=blocksize,
    )
    value_positive = _copy_columns(product)
    value_negative = _copy_columns(product_sub)
    for scalar, columns in (
        (left_minimum, right_eval),
        (right_minimum, left_eval),
    ):
      if scalar >= 0:
        value_positive = add_cols(
          value_positive, _scale_columns(columns, scalar)
        )
      else:
        value_negative = add_cols(
          value_negative, _scale_columns(columns, -scalar)
        )
    constant = left_minimum*right_minimum
    if constant >= 0:
      value_positive = add_cols(
        value_positive, _constant_columns(constant)
      )
    else:
      value_negative = add_cols(
        value_negative, _constant_columns(-constant)
      )

    interpolation_positive, interpolation_negative = [], []
    for degree, columns in enumerate(coefficient_columns):
      scalar = point**degree
      if scalar >= 0:
        interpolation_positive = add_cols(
          interpolation_positive, _scale_columns(columns, scalar)
        )
      else:
        interpolation_negative = add_cols(
          interpolation_negative, _scale_columns(columns, -scalar)
        )
    _, _, bqm, const, submap, subidx = qubo_column_addsub(
      add_cols(value_positive, interpolation_negative),
      add_cols(value_negative, interpolation_positive),
      bqm,
      const,
      submap,
      subidx,
      target=[],
      blocksize=blocksize,
      delayprop=False,
    )

  recomposed = []
  for degree, columns in enumerate(coefficient_columns):
    recomposed = add_cols(
      recomposed, [[] for _ in range(limb_bits*degree)] + _copy_columns(columns)
    )
  _, _, bqm, const, submap, subidx = qubo_column_addsub(
    recomposed,
    [],
    bqm,
    const,
    submap,
    subidx,
    target=integer_to_bits(target),
    blocksize=blocksize,
    delayprop=False,
  )
  return pvars, qvars, bqm, const, submap, subidx


def get_low_bits_p_q(n, max_bits=8):
  """Prove inexpensive low-order factor-bit relations.

  Only low product columns can yield unconditional relations.  Capping the
  symbolic scan avoids an exponential SymPy search over hundreds or thousands
  of columns after the useful relations have already been exhausted.
  """

  from sympy import Symbol, false, true
  from sympy.logic.boolalg import to_cnf, Xnor
  from sympy.logic.inference import satisfiable

  def half_full_adder(a, b, cin):
    xab = a ^ b
    if cin is None: return xab, a & b #half adder
    return xab ^ cin, (a & b) | (cin & xab) #full adder

  qbits = n.bit_length()//2
  pbits = n.bit_length()-qbits

  if n.bit_length() & 1: 
      qbits += 1

  psyms = ["p" + str(i) for i in range(pbits)]
  qsyms = ["q" + str(i) for i in range(qbits)]
  symbols = {sym: Symbol(sym) for sym in psyms}
  symbols.update({sym: Symbol(sym) for sym in qsyms})
  solved = {}
  carries = []

  for i in range(min(n.bit_length(), max_bits)):

    nextcarries = []
    sm = false

    for j in range(i+1):

      if j >= len(psyms) or i - j >= len(qsyms): 
        continue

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

    if models == [False]:
      break
    if len(models) == 1: #AND yields single values
      subs = models[0]
      solved.update({str(x): bool(subs[x]) for x in subs})
      carries = [c.subs(models[0]) for c in carries]
      for sym in subs: symbols[str(sym)] = subs[sym]

    elif len(models) == 2: #XOR/XNOR yields x==1-y or x==y

      k1, k2 = models[0]      
      if not str(k1) in qsyms: k1, k2 = k2, k1
      assert models[0][k1] != models[1][k1] and models[0][k2] != models[1][k2]
      if models[0][k1] == models[0][k2] and models[1][k1] == models[1][k2]:
        subs = {k1: k2}
      elif models[0][k1] != models[0][k2] and models[1][k1] != models[1][k2]:
        subs = {k1: ~k2}
      solved.update({str(x): (bool(subs[x] != k2), str(k2)) for x in subs})
      carries = [c.subs(subs) for c in carries]
      for sym in subs: symbols[str(sym)] = subs[sym]


    else: 
      break

  return solved
def check_multi_sum(cols, checkvals):
  return sum(sum(check_sum(y, checkvals) for y in x)<<i for i, x in enumerate(cols))
def check_sum(col, checkvals):
  s = 0
  for x in col:
    if x[0] == CONST: s += x[1]
    elif x[0] == CONSTP: s += x[1]*checkvals[x[2]]
    elif x[0] == PQ: s += x[1]*checkvals[x[2]]*checkvals[x[3]]
    else: assert False
  return s
def load_num(psub, p): return {x: 1 if (p & (1<<i)) != 0 else 0 for i, x in enumerate(psub)}
def num_limit_to_num(p, coeffs):
  return sum(((p>>i)&1)*x for i, x in enumerate(coeffs))
def get_num_limit_map(coeffs, modn):
  import itertools #not a modular subset sum problem, can be solved by modular Guassian elimination if coeffs are guaranteed to span the range
  return {sum(c*d for c, d in zip(x, coeffs))%modn: sum(c<<i for i, c in enumerate(x)) for x in itertools.product([0,1], repeat=len(coeffs))}
def num_to_num_limit_pow2(p, coeffs):
  val = 0
  for i in range(len(coeffs)-1, -1, -1):
    if p >= coeffs[i]: #if p > sum(coeffs[:i]): #>= also valid, different encoding
      p -= coeffs[i]
      val |= 1<<i
  assert p == 0, (val, p, coeffs)
  return val
def get_check_bqm(
    checkvals, bqm, const, submap, cnfmap=None, satmap=None,
    check_invariants=True,
):
  #checkvals = {**{'p' + str(i): 1 if (p & (1<<i)) != 0 else 0 for i in range(plen)},
  #  **{'q' + str(i): 1 if (q & (1<<i)) != 0 else 0 for i in range(qlen)}}
  for z in submap:
    if isinstance(z, str):
      if isinstance(submap[z][0], int):
        s = check_sum(submap[z][1], checkvals) #s < 0 is valid here, twos complement supported
        assert s >= 0
        checkvals[z] = 1 if (submap[z][0] & s) != 0 else 0
      elif isinstance(submap[z][0], dict):
        checkvals[z] = submap[z][2]([checkvals[submap[z][0][x]] for x in submap[z][0]])
      else:
        checkvals[z] = submap[z][2]([sum(check_sum(y, checkvals) for y in x) for i, x in enumerate(submap[z][0])])
    elif isinstance(z, int):
      if check_invariants:
        assert check_multi_sum(submap[z][0], checkvals) == check_multi_sum(submap[z][1], checkvals) - check_multi_sum(submap[z][2], checkvals), (submap[z], check_multi_sum(submap[z][0], checkvals), check_multi_sum(submap[z][1], checkvals), check_multi_sum(submap[z][2], checkvals))
    else: checkvals[submap[z]] = checkvals[z[0]] * checkvals[z[1]]
  if not cnfmap is None: checkvals = wff_submap_to_sol({x: bool(checkvals[x]) for x in checkvals}, cnfmap)
  if not satmap is None: checkvals = qubo_submap_to_sol(checkvals, satmap)
  return checkvals
def check_bqm(checkvals, bqm, const, submap, cnfmap=None, satmap=None, iseq=True):
  checkvals = get_check_bqm(
    checkvals, bqm, const, submap, cnfmap=cnfmap, satmap=satmap,
    check_invariants=iseq,
  )
  s = sum(checkvals[k[0]] * checkvals[k[1]] * bqm[k] for k in bqm) + const
  assert s == 0 if iseq else s > 0, (iseq, s, const, checkvals)
def mod_2n_plus_c(x, k, c): #x % 2**k+c where c can be +/-
  modulus = (1 << k) + c
  mask = (1 << k) - 1
  if x < modulus: return x
  if c < 0:
    x = (x & mask) + mod_2n_plus_c(-c*(x >> k), k, c)
    if x >= modulus: x -= modulus
  else:
    x = (x & mask) - mod_2n_plus_c(c*(x >> k), k, c)
    if x < 0: x += modulus
  return x
def test_mod_2n_plus_c():
  for c in (-1, 1):
    for k in range(1, 10):
      for a in range(1<<10):
        assert a % ((1<<k)+c) == mod_2n_plus_c(a, k, c), (a, k, c, a % ((1<<k)+c), mod_2n_plus_c(a, k, c))
#test_mod_2n_plus_c()
@lru_cache(maxsize=None)
def get_vectorized_modulo_rounds(pbits, n, chunk_bits=None):
  if chunk_bits is None: chunk_bits = 1 #n.bit_length()
  num_chunks = (pbits + chunk_bits - 1) // chunk_bits
  powers_of_2_mod_n = [pow(2, i * chunk_bits, n) for i in range(num_chunks)]
  maxp = (1<<pbits)-1
  round_bits = []
  while True:
    # Step 1: Calculate partial mods without direct modulo reduction
    worst_case = [((maxp >> (i * chunk_bits)) & ((1 << chunk_bits) - 1)) * powers_of_2_mod_n[i] for i in range(num_chunks)]
    # Step 2: Sum all partial results modulo n
    max_result = sum(worst_case)
    round_bits.append(max_result.bit_length())
    if max_result >= 2*n: #n*n
      num_chunks = (max_result.bit_length() + chunk_bits - 1) // chunk_bits
      maxp = max((i for i in range((1<<(max_result.bit_length()-1))-1, max_result+1)), key=lambda maxp: sum([((maxp >> (i * chunk_bits)) & ((1 << chunk_bits) - 1)) * powers_of_2_mod_n[i] for i in range(num_chunks)]))
    #elif max_result >= 2*n: #Barrett reduction becomes possible when up to n*n
    #  round_bits.append(max_result.bit_length()+2*n.bit_length())
    #  break
    else: break
  return len(round_bits), round_bits
#print([get_vectorized_modulo_rounds(512, n, n.bit_length()) for n in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743]]); assert False
def vectorized_modulo(p, n, chunk_bits=None):
  if chunk_bits is None: chunk_bits = 1 #n.bit_length()
  num_chunks = (p.bit_length() + chunk_bits - 1) // chunk_bits
  powers_of_2_mod_n = [pow(2, i * chunk_bits, n) for i in range(num_chunks)]
  for _ in range(get_vectorized_modulo_rounds(p.bit_length(), n)[0]):
    # Step 1: Calculate partial mods without direct modulo reduction
    partial_mods = [((p >> (i * chunk_bits)) & ((1 << chunk_bits) - 1)) * powers_of_2_mod_n[i] for i in range(num_chunks)]
    # Step 2: Sum all partial results modulo n
    result = sum(partial_mods)
    p = result
  #return barrett_reduction(result, n)
  if result >= n: result -= n
  return result
def test_vectorized_modulo():
  for n in range(1, 1<<10):
    for a in range(1<<10):
      assert a % n == vectorized_modulo(a, n), (a, n, a % n, vectorized_modulo(a, n))
def ceil_log2(n):
  bit_len = n.bit_length()
  if (1 << (bit_len - 1)) == n: return bit_len - 1
  return bit_len
#https://en.wikipedia.org/wiki/Barrett_reduction
def barrett_reduction(a, n): #n>=3, n is not a power of 2
  kn = n.bit_length()+1
  k = kn #max(a.bit_length(), kn)
  B = 1 << k
  #assert B > n
  mu = B * B // n
  q = (a * mu) >> (2*k)
  reduced_a = a - q * n
  return reduced_a - n if reduced_a >= n else reduced_a
def test_barrett_reduction():
  for n in range(1, 1<<10):
    for a in range(min(n*n, 1<<10)):
      assert a % n == barrett_reduction(a, n), (a, n, a % n, barrett_reduction(a, n))
#test_barrett_reduction()
#test_vectorized_modulo()
@lru_cache(maxsize=None)
def _compact_modular_auxiliary_count(modulus, target):
  """Return cached/direct auxiliary count for one normalized target class."""
  import math
  normalized = (
    0 if target % modulus == 0
    else math.gcd(modulus, target % modulus)
  )
  soldict = get_qubo_ilp_mul_mod_n_eq_k_sols()
  entry = soldict.get((modulus, normalized, False))
  if entry is not None:
    return len(entry[7])
  if modulus >= 4 and (modulus & (modulus-1)) == 0:
    exponent = modulus.bit_length()-1
    if normalized == 1 and 2 <= exponent <= 12:
      return 2 if exponent == 8 else 0
    if normalized == modulus//2:
      return 0
  return None


@lru_cache(maxsize=None)
def get_covering_primes(
    n, target=None, factor_bits=None, fallback_blocksize=4,
    maximum_abs_coefficient=None, leaf_cache_path=None,
):
  """Choose CRT moduli whose least common multiple covers ``range(n)``.

  When ``target`` is supplied, partial fixed-modulus tables are eligible only
  if the exact normalized gcd class needed by that target is available.
  With ``factor_bits=(pbits, qbits)``, the covering MILP minimizes measured
  auxiliary variables for each complete constructed CRT block.  Coefficients
  are intentionally excluded from this primary discovery objective.
  """
  import sympy, math, scipy
  from sympy import primerange, factorint, isprime
  if n <= 1:
    return []
  def unique_prime_product(moduli):
    max_factors = {}
    for modulus in moduli:
      for prime, exponent in factorint(modulus).items():
        max_factors[prime] = max(max_factors.get(prime, 0), exponent)
    return math.prod(p**e for p, e in max_factors.items())
  limit = max(3, min(4096, math.isqrt(n)+1)) #1<<(n.bit_length()//2)) # #avoid situation e.g. where 10 bit sqrt is 5 bits which causes infinite recursion
  def is_square_free(n):
    return sympy.ntheory.factor_.core(n)==n
    #return all(x<2 for _, x in factorint(n).items())
    #return not any(n % (p*p) == 0 for p in primerange(2, math.isqrt(n)+1))
  def square_free_range(a, b=None):
    return filter(is_square_free, range(a, b))
  primes = []
  allprimes = primerange(2, limit)
  while unique_prime_product(primes) < n:
    r = next(allprimes, None)
    if r is None: break #assert False
    primes.append(r)
  b = primes[-1].bit_length()
  while True:
    r = next(allprimes, None)
    if r is None: break
    if r.bit_length() > b+1: break #at 4096, b+2 actually gives improvement
    primes.append(r)
  for i in range(2, primes[-1]): #15, 21
    if not isprime(i) and is_square_free(i) and i % 2 != 0: primes.append(i) #the primes making up square free numbers must also have been or be added to avoid conflicts
  cached_moduli = {
    modulus
    for modulus, _target, square
    in get_qubo_ilp_mul_mod_n_eq_k_sols()
    if not square and 2 <= modulus <= limit
  }
  if leaf_cache_path is not None:
    from .modular_cache import load_modular_cache
    cached_moduli.update(
      modulus for modulus, _target, square
      in load_modular_cache(leaf_cache_path, missing_ok=False)
      if not square and 2 <= modulus <= limit
    )
  primes.extend([
    4, 8, 9, 16, 25, 27, 32, 64,
    # The solver-free inverse-polynomial blocks remain cheap through 1024
    # even after connecting them to arbitrarily wide binary factor inputs.
    # They contribute only one 2-adic CRT factor, so the covering MILP will
    # select at most one of these overlapping powers.
    256, 512, 1024,
  ])
  primes.extend(cached_moduli)
  # Do not automatically select the generated 2048/4096 unit relations yet.
  # Their polynomial is compact, but the generic CRT residue adapter reaches
  # a witness-map cliff at exponent 11.  The measured adapters through
  # exponent 10 avoid that cliff and are substantially cheaper than a
  # similarly sized odd-prime fallback block.
  primes = sorted(set(primes))
  #print(n, limit, primes)
  if factor_bits is not None:
    if (
        len(factor_bits) != 2
        or any(not isinstance(bits, int) or bits < 1 for bits in factor_bits)
    ):
      raise ValueError("factor_bits must contain two positive integers")
    pbits, qbits = factor_bits
    block_metrics = [
      get_crt_modulus_cost(
        pbits, qbits, modulus,
        0 if target is None else target % modulus,
        fallback_blocksize,
        leaf_cache_path,
      )
      for modulus in primes
    ]
    if maximum_abs_coefficient is not None:
      keep = [
        index for index, metrics in enumerate(block_metrics)
        if metrics["max_abs_coefficient"] <= maximum_abs_coefficient
      ]
      primes = [primes[index] for index in keep]
      block_metrics = [block_metrics[index] for index in keep]
      if not primes:
        raise RuntimeError(
          "no CRT modulus satisfies the coefficient bound"
        )
    costs = [metrics["auxiliary_variables"] for metrics in block_metrics]
  else:
    costs = [
      get_mul_verify_mod_n_qbits(n, modulus, target=target)[0]
      for modulus in primes
    ]
  # Lexicographically minimize (auxiliary variables, number of moduli).
  # The scale is larger than the greatest possible modulus-count difference,
  # so the secondary tie-break can never trade away one auxiliary variable.
  primary_scale = len(primes)+1
  # Model log2(lcm(selected)) exactly.  Summing log2(modulus) is wrong when
  # two useful composite moduli overlap in a prime factor.  A binary layer
  # variable records whether the selected LCM contains p**e.
  factorizations = [factorint(modulus) for modulus in primes]
  layers = tuple(
    (prime, exponent)
    for prime in sorted({
      prime for factors in factorizations for prime in factors
    })
    for exponent in range(
      1, max(factors.get(prime, 0) for factors in factorizations)+1
    )
  )
  layer_index = {
    layer: len(primes)+index for index, layer in enumerate(layers)
  }
  variable_count = len(primes)+len(layers)
  row_indices, column_indices, values, bounds = [], [], [], []

  def add_row(entries, bound):
    row = len(bounds)
    for column, value in entries:
      row_indices.append(row)
      column_indices.append(column)
      values.append(value)
    bounds.append(bound)

  add_row(
    (
      (layer_index[(prime, exponent)], -math.log2(prime))
      for prime, exponent in layers
    ),
    -math.log2(n),
  )
  for prime, exponent in layers:
    layer_column = layer_index[(prime, exponent)]
    containing = [
      index for index, factors in enumerate(factorizations)
      if factors.get(prime, 0) >= exponent
    ]
    # selected_modulus => layer
    for modulus_index in containing:
      add_row(((modulus_index, 1), (layer_column, -1)), 0)
    # layer => at least one selected modulus containing it
    add_row(
      ((layer_column, 1), *((index, -1) for index in containing)),
      0,
    )
  from scipy.sparse import coo_array
  constraint_matrix = coo_array(
    (values, (row_indices, column_indices)),
    shape=(len(bounds), variable_count),
  ).tocsr()
  res = scipy.optimize.linprog(
    [cost*primary_scale+1 for cost in costs] + [0]*len(layers),
    A_ub=constraint_matrix,
    b_ub=bounds,
    bounds=(0, 1),
    integrality=1,
  )
  if not res.success or res.x is None:
    raise RuntimeError(f"CRT covering MILP failed: {res.message}")
  primes = [
    primes[i]
    for i, z in enumerate(res.x[:len(primes)])
    if int(round(z))
  ]
  assert unique_prime_product(primes) >= n, (primes, unique_prime_product(primes), n)
  #print(primes, unique_prime_product(primes), n)
  #print(n, k, primes)
  return primes
#(p mod n) mod r if p mod r is known: p = kr + (p mod r) so (kr + p mod r) mod n mod r
#p = ln + p mod n, p = kr + p mod r
@lru_cache(maxsize=None)
def max_mod_qbits(maxp, n):
  if (n & (n-1) == 0): return 0 #exact power of 2 modulus is just lower bit selection
  return (min(maxp, sum([pow(2, i, n) for i in range(maxp.bit_length())])) // n).bit_length()
@lru_cache(maxsize=None)
def get_mul_verify_mod_n_qbits(x, z, target=None): #p*q%z==k where p.bit_length()+q.bit_length()==x.bit_length()
  if target is not None:
    auxiliaries = _compact_modular_auxiliary_count(z, target)
    if auxiliaries is not None:
      return (auxiliaries, None)
  resolve = (z-1).bit_length()*2+max_mod_qbits((1<<((x.bit_length()+1)//2))-1, z)*2
  maxmul = (z-1)*(z-1) #((1<<(z-1).bit_length())-1)*((1<<(z-1).bit_length())-1)
  if target is None and z & (z-1) == 0:
    return (0, None)
  return (resolve+(z-1).bit_length()*(z-1).bit_length()+max_mod_qbits(maxmul, z), None)
def get_mul_verify_qbits(x): #p*q==x
  if x.bit_length() <= 4: return (0, None) #direct encoding
  maxmul = ((1<<((x.bit_length()+1)//2))-1)*((1<<((x.bit_length()+1)//2))-1)
  primes = get_covering_primes(maxmul, target=x)
  decomp = [
    get_mul_verify_mod_n_qbits(maxmul, p, target=x)
    for p in primes
  ]
  return (sum(x[0] for x in decomp), list(zip(primes, (x[1] for x in decomp))))
  #((x.bit_length()+1)//2) * ((x.bit_length()+1)//2), #+max_mod_qbits((1<<x.bit_length())-1, z)
#(a+b)(a-b)=a^2-b^2
#2019: 1005973 20-bit with 89 qubits https://link.springer.com/article/10.1007/s11433-018-9307-1
#2022: 1630729 21-bit with 94 qubits https://www.frontiersin.org/journals/physics/articles/10.3389/fphy.2022.914578/full
#print([(((i+1)//2)*((i+1)//2)+(i+1)//2*2, get_mul_verify_qbits((1<<i)-1)+(i+1)//2*2) for i in (24,)]); assert False
#print(get_mul_verify_mod_n_qbits(1005973, 521), get_mul_verify_mod_n_qbits(1005973, 523))
#print([(((i+1)//2)*((i+1)//2)+(i+1)//2*2, q[0]+(i+1)//2*2, q[1]) for i in (20,21,24,34,50) for q in (get_mul_verify_qbits((1<<i)-1),)]); assert False
#print([(((i+1)//2)*((i+1)//2)+(i+1)//2*2, q[0]+(i+1)//2*2) for i in range(2, 128) for q in (get_mul_verify_qbits((1<<i)-1),)])
#print([(((i+1)//2)*((i+1)//2)+(i+1)//2*2, q[0]+(i+1)//2*2)  for i in (50, 64, 128, 330, 862, 1024, 2048, 4096) for q in (get_mul_verify_qbits((1<<i)-1),)])
#by the Prime Number Theorem, number of primes k = O(log n / log log n) as P_k ~ e^k (p_k ~= k ln k) so average bit length is log2(k ln k)
def factor_chinese_remainder_theorem(n):
  from sympy import randprime
  import functools, itertools
  f1, f2 = randprime(1<<(n-1), 1<<n), randprime(1<<(n-1), 1<<n)
  c = f1 * f2
  #allprimes = ((1<<i)-1 for i in itertools.count(2, 1)) #efficient algo for 2^i-1
  #allprimes = (j for i in itertools.count(2, 1) for j in ((1<<i)-1, (1<<i)+1)) #efficient algo for 2^i+1
  primes = get_covering_primes(c, target=c)
  print(n, c, primes, n**2, get_mul_verify_qbits(c))
  for p in range(1<<n):
    for q in range(1<<n):
      if all((p % r) * (q % r) % r == (c % r) for r in primes): print(p, q)
#factor_chinese_remainder_theorem(512)
def limit_var(x, coeffs): #[0, val) so inclusive to exclusive but this gives ambiguous result, only for slack
  # A redundant radix can have fewer digits than the binary width of one of
  # its weights (for example the square-32 output radix (9, 13, 16, 27)).
  # Allocating only ``len(x)`` columns silently discarded those high weight
  # bits and made the compact-square CRT adapter inconsistent.
  width = max(
    len(x),
    max((abs(int(coeff)).bit_length() for coeff in coeffs), default=0),
  )
  s = [[] for _ in range(width)]
  return [
    [
      y
      for j, coeff in enumerate(coeffs)
      if (coeff & (1 << i)) != 0
      for y in x[j]
    ]
    for i in range(width)
  ]
def mod_n_qubo(psub, n, coeffs, bqm, const, submap, subidx, pnegsub=[], target=None, lbl="", extradata=[], limitfunc=None, neqaddsub=False, blocksize=32):
  assert (extradata == []) == (limitfunc is None)
  if n & (n-1) == 0:
    psub = psub[:n.bit_length()-1]
    pnegsub = pnegsub[:n.bit_length()-1]
  if n & (n-1) == 0 and all(len(x)<=1 and len(x[0])==1 and x[0][0][:2]==(CONSTP, 1) for x in psub) and all(x==1<<i for i, x in enumerate(coeffs)) and len(pnegsub)==0:
    return [x[0][0][2] for x in psub], None, bqm, const, submap, subidx
  lbl = f'{lbl}{len(psub)}_{n}_' if len(pnegsub)==0 else f'{lbl}{len(psub)}_{len(pnegsub)}_{n}_'
  powers_of_2_mod_n = [pow(2, i, n) for i in range(len(psub))]
  negpowers_of_2_mod_n = [pow(2, i, n) for i in range(len(pnegsub))]
  possum, negsum, adjcoeffs = 0, 0, [x for x in coeffs]
  for i in sorted(range(len(coeffs)), key=lambda x: coeffs[x]):
    if possum + coeffs[i] < n: possum += coeffs[i]
    else: negsum += n - coeffs[i]; adjcoeffs[i] -= n
  negoffset = (sum(negpowers_of_2_mod_n[i]*len(ps) for i, ps in enumerate(pnegsub))+n-1)//n
  klimit = (sum(powers_of_2_mod_n[i]*len(ps) for i, ps in enumerate(psub))+(n-1+negsum)//n*n)//n+negoffset+1 #force positive remainder
  if negoffset != 0: psub = add_cols(psub, [[[(CONST, negoffset*int(x))]] if x else [] for x in integer_to_bits(n)])
  powers_of_2_mod_n = [pow(2, i, n) for i in range(len(psub))]
  k = var_to_bits(f'k_{lbl}', (klimit-1).bit_length()) #limiting here creates ambiguity that should make solve easier
  k = [x[0] for x in k]
  kcoeffs = [] if len(k)==0 else [1<<i for i in range(len(k))] if neqaddsub else [1<<i for i in range(len(k)-1)] + [klimit-(1<<(len(k)-1))]
  def getdiv(x):
    red = sum(powers_of_2_mod_n[i]*xi for i, xi in enumerate(x[:len(psub)]))
    redneg = sum(negpowers_of_2_mod_n[i]*xi for i, xi in enumerate(x[len(psub):len(psub)+len(pnegsub)]))
    adj = num_limit_to_num(limitfunc(x[:len(psub)], x[len(psub):len(psub)+len(pnegsub)], x[len(psub)+len(pnegsub):]), adjcoeffs) if target is None else target
    return (red-redneg+(n-1-min(0, adj))//n*n) // n
  for i, ki in enumerate(k):
    submap[ki] = (psub+pnegsub+extradata, NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(getdiv(vs), kcoeffs) >> i) & 1)
  ksub = limit_var([[[(CONSTP, 1, x)]] for x in k], kcoeffs)

  if target is None:
    r = var_to_bits(f'r_{lbl}', len(coeffs)) #r = var_to_bits(f'r_{lbl}', (n-1).bit_length()) #must limit to r to n-1
    r = [x[0] for x in r]
  else: r = None
  def bits_to_int(x):
    return sum(x<<i for i,x in enumerate(x))
  if limitfunc is None:
    limmap = get_num_limit_map(coeffs, n)
    limitfunc = lambda vs, ns, es: limmap[(bits_to_int(vs)-bits_to_int(ns)) % n]
  if target is None:
    for i, ri in enumerate(r):
      submap[ri] = (psub+pnegsub+extradata, NARYFUNC, lambda vs, i=i: (limitfunc(vs[:len(psub)], vs[len(psub):len(psub)+len(pnegsub)], vs[len(psub)+len(pnegsub):]) >> i) & 1)
    #print(coeffs, adjcoeffs, n)
    #rsub = limit_var([[[(CONSTP, 1 if c >= 0 else -1, x)]] for x, c in zip(r, adjcoeffs)], [abs(x) for x in adjcoeffs])
    #radd = [[[(y[0][0], -y[0][1], y[0][2])] for y in x if y[0][1] < 0] for x in rsub]
    #rsub = [[y for y in x if y[0][1] >= 0] for x in rsub]
    radd = limit_var([[[(CONSTP, 1, x)]] if c < 0 else [] for x, c in zip(r, adjcoeffs)], [-x if x < 0 else 0 for x in adjcoeffs])
    rsub = limit_var([[[(CONSTP, 1, x)]] if c >= 0 else [] for x, c in zip(r, adjcoeffs)], [x if x >= 0 else 0 for x in adjcoeffs])
  columns = [[] for _ in range((n-1).bit_length())]
  #sum(p_i*n_i)-kn-r==0
  for p_i, n_i in zip(psub, powers_of_2_mod_n):
    n_i_cols = [[[(CONST, int(x))]] if x else [] for x in integer_to_bits(n_i)]
    c, _, bqm, const, submap, subidx = gradeschool_mul_qubo([p_i], n_i_cols, bqm, const, submap, subidx, delayprop=True)
    columns = add_cols(columns, c)
  negcols = [[] for _ in range((n-1).bit_length())]
  for p_i, n_i in zip(pnegsub, negpowers_of_2_mod_n):
    n_i_cols = [[[(CONST, int(x))]] if x else [] for x in integer_to_bits(n_i)]
    c, _, bqm, const, submap, subidx = gradeschool_mul_qubo([p_i], n_i_cols, bqm, const, submap, subidx, delayprop=True)
    negcols = add_cols(negcols, c)
  n_cols = [[[(CONST, int(x))]] if x else [] for x in integer_to_bits(n)]
  subcols, _, bqm, const, submap, subidx = gradeschool_mul_qubo(ksub, n_cols, bqm, const, submap, subidx, delayprop=True)
  subcols = add_cols(subcols, negcols)
  if target is None: subcols = add_cols(subcols, rsub); columns = add_cols(columns, radd)
  _, _, bqm, const, submap, subidx = qubo_column_addsub(columns, subcols, bqm, const, submap, subidx, target=integer_to_bits(0 if target is None else target), onlycarry=False, blocksize=blocksize, delayprop=False)
  if neqaddsub:
    kbound = integer_to_bits(negoffset)
    popksub = [[(CONST, 1), (CONSTP, -1, x)] if i >= len(kbound) or not kbound[i] else [(CONSTP, 1, x)] for i, x in enumerate(k)] #column sum to do NAND formula across equality
    slack = var_to_bits(f'slack_{lbl}', (len(popksub)-1).bit_length()) #optimal encoding is of course (x-k)(x-k-1)//2 not (x-k)^2==0
    slack = [x[0] for x in slack]
    slacksub = [[[(CONSTP, 1, x)]] for x in slack]
    slackcoeffs = [] if (len(popksub)-1).bit_length()==0 else [1<<i for i in range((len(popksub)-1).bit_length()-1)] + [1+(len(popksub)-1)-(1<<((len(popksub)-1).bit_length()-1))]
    slacksub = limit_var(slacksub, slackcoeffs)
    for i, xi in enumerate(slack):
      submap[xi] = ([popksub], NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(vs[0], slackcoeffs) >> i) & 1 if vs[0] != len(popksub) else 0)
    _, _, bqm, const, submap, subidx = qubo_column_addsub([popksub], slacksub, bqm, const, submap, subidx, target=[], delayprop=False)      
  return r, k, bqm, const, submap, subidx
def test_mod_n_qubo(pbits, n, coeffs):
  p = var_to_bits('p', pbits)
  p = [x[0] for x in p]
  psub = [[[(CONSTP, 1, x)]] for x in p]
  bqm, const = {}, 0
  submap, subidx = {}, 0

  res, k, bqm, const, submap, subidx = mod_n_qubo(psub, n, coeffs, bqm, const, submap, subidx)
  if n & (n-1) == 0: assert len(bqm)==0; return
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  Q = Q + np.diag(h_qubo)
  revmap = {Qvarmap[k]: k for k in Qvarmap}
  powers_of_2_mod_n = [pow(2, i, n) for i in range(len(p))]
  for pval in range(1<<pbits):
    check_bqm(load_num(p, pval), bqm, const, submap)
    #for rraw in range(1<<(n-1).bit_length()):
    #  rval = num_limit_to_num(rraw, coeffs)
    #  check_bqm({**load_num(p, pval), **load_num(res, rraw)}, bqm, const, submap, iseq=pval % n == rval)
  #solmapq = get_check_bqm({**load_num(p, pval), **load_num(res, rval)}, bqm, const, submap)
  #solution = np.array([solmapq[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)
  print(len(p), len(res), subidx, len(Q), const, coeffs)
  return
  sol = qubo_to_gurobi(Q, const=const)
  sol = {x: sol[Qvarmap[x]] for x in Qvarmap}
  #sat, sol = do_qbsolvq(bqm, const=const)
  prec, rrec = sum(int(sol[x] if x in sol else 0)<<i for i, x in enumerate(p)), sum(int(sol[x] if x in sol else 0)<<i for i, x in enumerate(res))
  print(prec, rrec)
def partition_int_sum(n, k, start=1):
  if k == 1:
    if n >= start: yield [n]
    return
  for i in range(start, n - k + 2):
    for tail in partition_int_sum(n - i, k - 1, i): yield [i] + tail
def _complete_basis_partitions(total, length, start=1, prefix_sum=0, prefix=()):
  """Enumerate sorted complete sequences with a prescribed sum.

  A sorted positive sequence is complete on ``[0, sum(sequence)]`` exactly
  when its first term is 1 and every later term is no larger than one plus
  the preceding prefix sum.  Applying that criterion while constructing the
  sequence avoids enumerating the overwhelmingly larger set of integer
  partitions which cannot possibly be number bases.
  """
  if length == 0:
    if total == 0: yield prefix
    return

  # Nondecreasing terms need at least ``length * value`` of the remaining
  # total.  Completeness supplies the other, usually much tighter, bound.
  stop = min(total // length, prefix_sum + 1)
  for value in range(start, stop + 1):
    new_sum = prefix_sum + value
    # If every later coefficient is chosen as large as completeness permits,
    # t further coefficients grow S to (S + 1) * 2**t - 1.
    max_final_sum = (new_sum + 1) * (1 << (length - 1)) - 1
    if prefix_sum + total > max_final_sum: continue
    yield from _complete_basis_partitions(
      total - value, length - 1, value, new_sum, prefix + (value,)
    )

def _ordered_factorizations(n):
  """Yield ordered mixed-radix factorizations of n, fine-grained first."""
  for radix in range(2, n):
    if n % radix != 0: continue
    for tail in _ordered_factorizations(n // radix):
      yield (radix,) + tail
  yield (n,)

def _bounded_compositions(total, lower_bounds, index=0, prefix=()):
  """Yield compositions, assigning redundant bits to low positions first."""
  if index + 1 == len(lower_bounds):
    if total >= lower_bounds[index]: yield prefix + (total,)
    return
  remaining_minimum = sum(lower_bounds[index + 1:])
  for value in range(total - remaining_minimum, lower_bounds[index] - 1, -1):
    yield from _bounded_compositions(
      total - value, lower_bounds, index + 1, prefix + (value,)
    )

def _mixed_radix_bases(n, k):
  """Generate structured bases by independently encoding mixed-radix digits."""
  import itertools
  for radices in _ordered_factorizations(n):
    minimum_bits = tuple((radix - 1).bit_length() for radix in radices)
    if sum(minimum_bits) > k: continue
    for bit_counts in _bounded_compositions(k, minimum_bits):
      digit_bases = []
      for radix, nbits in zip(radices, bit_counts):
        choices = []
        # A total of radix gives a useful one-value redundancy (and is where
        # the compact modular QUBO bases tend to occur); radix-1 is canonical.
        for total in (radix, radix - 1):
          if nbits <= total <= (1 << nbits) - 1:
            choices.extend(_complete_basis_partitions(total, nbits))
        if not choices: break
        digit_bases.append(choices)
      else:
        for digits in itertools.product(*digit_bases):
          place, basis = 1, []
          for radix, digit_basis in zip(radices, digits):
            basis.extend(place * coefficient for coefficient in digit_basis)
            place *= radix
          yield tuple(sorted(basis))

def _add_subset_sum(mask, coefficient, modulus):
  """Add one 0/1 coefficient to a cyclic subset-sum bitset."""
  coefficient %= modulus
  if coefficient == 0: return mask
  full_mask = (1 << modulus) - 1
  rotated = ((mask << coefficient) | (mask >> (modulus - coefficient))) & full_mask
  return mask | rotated

def find_valid_bases(n, k=None, cover=None, nowrap=True):
  """Enumerate sorted coefficient bases whose subset sums cover ``cover``.

  Mixed-radix and complete-sequence bases are emitted first.  Both families
  are constructed directly from their mathematical characterizations.  A
  bitset backtracker then supplies non-complete modular bases when a partial
  cover needs them.  This replaces repeated integer-partition enumeration and
  repeated construction of all 2**k subset tuples.
  """
  if n <= 0: raise ValueError("n must be positive")
  if k is None: k = (n-1).bit_length()
  if k < 0: raise ValueError("k must be nonnegative")
  if cover is None: cover = set(range(n))
  else: cover = set(cover)
  if not nowrap: cover = {value % n for value in cover}
  if k == 0:
    if not cover or cover <= {0}: yield ()
    return
  if not cover:
    yield tuple(1 for _ in range(k))
    return

  cover_limit = max(cover)
  cover_mask = sum(1 << value for value in cover)
  integer_mask = (1 << (cover_limit + 1)) - 1
  results = set()

  def subset_sum_mask(basis):
    mask = 1
    if nowrap:
      for coefficient in basis:
        mask = (mask | (mask << coefficient)) & integer_mask
    else:
      for coefficient in basis:
        mask = _add_subset_sum(mask, coefficient, n)
    return mask

  def emit(basis):
    basis = tuple(sorted(coefficient % n if not nowrap else coefficient
                         for coefficient in basis))
    if basis in results: return None
    if subset_sum_mask(basis) & cover_mask != cover_mask: return None
    results.add(basis)
    return basis

  # Conventional mixed-radix digit encodings directly produce the important
  # prime-power bases (binary, limited-binary, and redundant variants).
  for basis in _mixed_radix_bases(n, k):
    basis = emit(basis)
    if basis is not None: yield basis

  # For a one-value modular redundancy, total n is generally more useful than
  # n-1.  It is deliberately tried first, followed by every other complete
  # sequence total.  Construction is output-sensitive and needs no subset-sum
  # test to reject incomplete integer partitions.
  maximum_complete_total = (1 << k) - 1
  minimum_complete_total = max(k, n - 1)
  preferred_totals = [total for total in (n, n - 1)
                      if minimum_complete_total <= total <= maximum_complete_total]
  complete_totals = preferred_totals + [
    total for total in range(minimum_complete_total, maximum_complete_total + 1)
    if total not in preferred_totals
  ]
  for total in complete_totals:
    for basis in _complete_basis_partitions(total, k):
      basis = emit(basis)
      if basis is not None: yield basis

  if nowrap: return

  # Partial residue covers can also have genuinely modular (non-complete)
  # bases.  Enumerate those exactly over canonical residues, maintaining the
  # reachable residue set as a machine-word bitset and pruning branches which
  # cannot possibly grow enough to cover the target.
  cover_size = len(cover)
  def modular_backtrack(prefix, start, reachable):
    remaining = k - len(prefix)
    if reachable.bit_count() * (1 << remaining) < cover_size: return
    if remaining == 0:
      if reachable & cover_mask == cover_mask:
        basis = emit(prefix)
        if basis is not None: yield basis
      return
    for coefficient in range(start, n):
      yield from modular_backtrack(
        prefix + (coefficient,), coefficient,
        _add_subset_sum(reachable, coefficient, n)
      )
  yield from modular_backtrack((), 1, 1)
def find_best_basis(n, k=None, cover=None, nowrap=True):
  import itertools
  if k is None: k = (n-1).bit_length()
  if cover is None: cover = set(range(n))
  def do_mod(x): return x if nowrap else x%n
  best = None
  for part in find_valid_bases(n, k, cover, nowrap):
    allc = {x: [] for x in cover}
    for coeffs in itertools.product([0, 1], repeat=k):
      v = do_mod(sum(c*x for c, x in zip(coeffs, part)))
      if v in cover:
        allc[v].append(coeffs)
    chk = (sum([min(sum(x) for x in allc[v]) for v in allc]), sum([sum(sum(x) for x in allc[v]) for v in allc]), part)
    if best is None or chk < best: best = chk
    print(chk, best)

#find_best_basis(29, 6); assert False
#find_best_basis(31, 5, {x*x%31 for x in range(31)}); assert False
def breadth_first_permutations(n, length):
  import itertools
  for curn in range(1, n+1):
    for i in range(1 if curn==1 else length):
      yield from itertools.product(*(range(curn if i==j else 1, curn+1) for j in range(length)))
#for n in range(2, 16):
#  for coeffs in find_valid_bases(n):
#    test_mod_n_qubo((n-1).bit_length()*4, n, coeffs)
#assert False

def get_subsets_with_k_bits(value, k):
    import itertools
    # Find the indices of the bits set to 1
    bit_indices = [i for i in range(value.bit_length()) if (value >> i) & 1]
    
    # Generate all combinations of k indices
    subsets = []
    for combo in itertools.combinations(bit_indices, k):
        # Convert the indices back to a value
        subset_value = sum(1 << i for i in combo)
        subsets.append(subset_value)
    
    return subsets
def lex_sort_func(f, n):
  import itertools
  truth_table = [x for x in itertools.product((0, 1), repeat=n) if f(*x)]
  if len(truth_table) == 0: return f
  truth_cols = list(zip(*truth_table))
  perm = list(sorted(range(n), key=lambda x: truth_cols[x]))
  if perm == list(range(n)): return f
  rev_perm = {perm[x]: x for x in range(n)}
  return lambda *args: f(*(args[rev_perm[i]] for i in range(n)))
def remove_fixed_alias(f, n): #remove always true/false, alias and inverse alias variables
  import itertools
  truth_table = [x for x in itertools.product((0, 1), repeat=n) if f(*x)]
  if len(truth_table) == 0: return f, n
  truth_cols = list(zip(*truth_table))
  removeidxs = {}
  for i in range(n):
    if all(x for x in truth_cols[i]): removeidxs[i] = lambda x: 1
    elif all(1-x for x in truth_cols[i]): removeidxs[i] = lambda x: 0
  for i in range(n):
    for j in range(i+1, n):
      if j in removeidxs: continue
      if all(x==y for x, y in zip(truth_cols[i], truth_cols[j])): removeidxs[j] = lambda x, i=i: removeidxs[i](x) if i in removeidxs else x[idxs[i]]
      elif all(x==1-y for x, y in zip(truth_cols[i], truth_cols[j])): removeidxs[j] = lambda x, i=i: 1-(removeidxs[i](x) if i in removeidxs else x[idxs[i]])
  if len(removeidxs) == 0: return f, n
  idxs = {x: j for j, x in enumerate(sorted(set(range(n))-set(removeidxs)))}
  return lambda *args: f(*(removeidxs[i](args) if i in removeidxs else args[idxs[i]] for i in range(n))), n-len(removeidxs)
def disp_mterms(num, n):
  import itertools
  return [x+tuple(x[j]*x[k] for j in range(n) for k in range(j+1, n)) for i, x in enumerate(itertools.product((0,1), repeat=n)) if (1<<i)&num]
@lru_cache(None)
def all_bases(n):
  import itertools
  def get_row(i, x):
    return tuple(-1 if q==i and y==x else 1+len(x)*(len(x)-3)//2 if q==0 else 1 if len(y)==2 and set(y).issubset(set(x)) else 2-len(x) if len(y)==1 and set(y).issubset(set(x)) else 0 for q in range(n+1) for y in itertools.combinations(range(n), q))
  lbls = [tuple(1 if z in y else 0 for z in range(n)) for q in range(n+1) for y in itertools.combinations(range(n), q)]
  lbls = [sum(z<<(n-1-i) for i, z in enumerate(x)) for x in lbls]
  rows = [get_row(i, x) for i in range(3, n+1) for x in itertools.combinations(range(n), i)]
  def lineqs(x): return [sum(col) for col in zip(*([xc*c for c in row] for xc, row in zip(x, rows)))]
  def checkpos(x, isneg=False): return sum(1 for xc in x if (xc < 0 if isneg else xc > 0))
  found = set()
  print(lbls, rows)
  for numnegs in range(1, (1<<n)-n*(n+1)//2-1):
    for negpos in itertools.combinations(range((1<<n)-n*(n+1)//2-1), numnegs):
      for z in itertools.product(*(range(0, 3, 1) if not x in negpos else range(-1, -3, -1) for x in range((1<<n)-n*(n+1)//2-1))):
        lz = lineqs(z)
        if checkpos(lz)==n+1: # and checkpos(lz, True)==(1<<n)-n-1:
          s = sum(1<<lbls[i] for i, x in enumerate(lz) if x > 0)
          if not s in found:
            f = get_nary_func(s, n)
            if not is_qubo_unencodable_reduce(f, n):
              found.add(s)
              assert ilp_ideal_qubo_encoding(f, n, [[]], nomin=True) == [None]
              print(s, z, lz)
  base = {x: [(sum([1<<sum(1<<z for z in comb[3:]), *(1<<sum(1<<z for z in y+comb[3:]) for y in itertools.combinations(comb[:3], 2))]),
        sum([1<<sum(1<<z for z in comb), *(1<<sum(1<<z for z in y+comb[3:]) for y in itertools.combinations(comb[:3], 1))]))
         for comb in itertools.combinations(range(n), x)] for x in range(3, n+1)}
  def transform_cube(x, n, newcolf):
    return sum(1<<((newcolf(z)<<n)|i) for i, z in enumerate(itertools.product((0, 1), repeat=n)) if (1<<i)&x)
  def merge_terms(xm, ym, bitcounts=(0, 0, 2, 2)):
    t = set()
    for x, y in itertools.product(xm, ym):
      if (x[0] & y[0]) != 0 and (x[1] & y[1]) != 0 and ((x[0] & y[1]).bit_count(), (x[1] & y[0]).bit_count(), (x[0] & y[0]).bit_count(), (x[1] & y[1]).bit_count()) == bitcounts:
        t.add((x[0]&(x[0]^y[0])|y[1]&(x[1]^y[1]), y[0]&(x[0]^y[0])|x[1]&(x[1]^y[1])))
      if (x[0] & y[1]) != 0 and (x[1] & y[0]) != 0 and ((x[0] & y[0]).bit_count(), (x[1] & y[1]).bit_count(), (x[0] & y[1]).bit_count(), (x[1] & y[0]).bit_count()) == bitcounts:
        t.add((x[0]&(x[0]^y[1])|y[0]&(x[1]^y[0]), y[1]&(x[0]^y[1])|x[1]&(x[1]^y[0])))
    return t  
  allcubes = {(0x69, 0x96)}
  for i in range(3, n):
    allcubes = [tuple(nary_func_to_num(lambda *args: args[j]==g(args[:j]+args[j+1:]) and get_nary_func(q, i)(*args[:j], *args[j+1:]), i+1) for q in z)
                for j in range(i+1) for z in allcubes for g in (lambda x: 0, lambda x: 1, *(lambda x,k=k: x[k] for k in range(i)), *(lambda x,k=k: 1-x[k] for k in range(i)))]
    allcubes = {x for x in allcubes if not (x[1], x[0]) in allcubes}
    #assert all(ilp_ideal_qubo_encoding(get_nary_func(q, i+1), i+1, [[]], nomin=True) == [None] for x in allcubes for q in x)
  minset, minterms = set(), []
  for cubes in itertools.combinations(allcubes, n-2):
    t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), ((cube,) for cube in cubes))
    #t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
    t = {x for term in t for x in term}
    #assert all(ilp_ideal_qubo_encoding(get_nary_func(q, n), n, [[]], nomin=True) == [None] for q in t)
    if len(t) != 0 and len(t-minset)!=0: minset |= t; minterms.append(cubes)
  print(minset)
  #print(minset)
  #if n == 5: print([x.bit_count() for x in minset])
  return minset  
  if n == 4:
    minset, minterms = set(), []
    for i in range(1, 5+1):
      for j in range(1, 5+1):
        for ts1 in itertools.combinations(((4, 0), (3, 0), (3, 1), (3, 2), (3, 3)), i):
          for termset1 in itertools.permutations(ts1):
            for ts2 in itertools.combinations(((4, 0), (3, 0), (3, 1), (3, 2), (3, 3)), j):
              for termset2 in itertools.permutations(ts2):
                t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), [functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in (termset1, termset2)])
                t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
                if len(t) != 0 and len(t&minset)==0: minset |= t; minterms.append((termset1, termset2))
                #if len(t) != 0: print(t, termset1, termset2)
    allterms = set()
    for terms in ((((4, 0),), ((3, 1), (3, 2)),), #only need one of two from the first two here
                  (((4, 0),), ((4, 0), (3, 1), (3, 0), (3, 2))), (((3, 0),), ((4, 0), (3, 1), (3, 0), (3, 2)))):
      print([functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in terms])
      t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), [functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in terms])
      t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
      print(t, terms)
      allterms |= t
    print(allterms)
    if any(term&num==term for term in allterms) and num!=0xFFFF: return True
  return any((x&num==x or y&num==y) and (x|y)&num!=(x|y) for z in base for x,y in base[z])
  if n == 3: #unsolvable symmetric core
    return (any(all(f(*x) for x in itertools.product((0, 1), repeat=n) if sum(x) in pop) for pop in ({0, 2}, {1, 3}))
            and not all(f(*x) for x in itertools.product((0, 1), repeat=n)))          
  return False  
def is_qubo_unencodable(f, n): return is_qubo_unencodable_core(f, n) #is_qubo_unencodable_core(*remove_fixed_alias(lex_sort_func(f, n), n))
def is_qubo_unencodable_reduce(f, n):
  return any(is_qubo_unencodable_core(lambda *x, colidx=colidx: f(*x[:colidx], 1, *x[colidx:]), n-1) or
        is_qubo_unencodable_core(lambda *x, colidx=colidx: f(*x[:colidx], 0, *x[colidx:]), n-1) or
        any(is_qubo_unencodable_core(lambda *x, colidx=colidx, aliasidx=aliasidx: f(*x[:colidx], x[aliasidx-1], *x[colidx:]), n-1) for aliasidx in range(colidx+1, n)) or
        any(is_qubo_unencodable_core(lambda *x, colidx=colidx, aliasidx=aliasidx: f(*x[:colidx], 1-x[aliasidx-1], *x[colidx:]), n-1) for aliasidx in range(colidx+1, n)) for colidx in range(n))

def is_qubo_unencodable_core(f, n):
  import itertools
  if n <= 2: return False
  #if 3 or less minterms remain, should also return false
  if is_qubo_unencodable_reduce(f, n): return True
  #Boolean hypercube: (0, 1)**n and looking for any pattern of 1, -1, -1, 1, -1, 1, 1, -1 which simplifies to starting pairs of 1, -1, -1, 1
  num = nary_func_to_num(f, n)
  return num != (1<<(1<<n))-1 and any(x&num==x for x in all_bases(n))
  """
  for swapidx in range(n):
    for i in range(1<<(1<<(n+1))):
      newf = get_nary_func(i, n+1)
      bad = False
      for colidx in range(n):
         bad |= all(newf(*x) == newf(*x[:colidx], 0, *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
         bad |= all(newf(*x) == newf(*x[:colidx], 1, *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
         for j in range(colidx+1, n):
          bad |= all(newf(*x) == newf(*x[:colidx], x[j], *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
          bad |= all(newf(*x) == newf(*x[:colidx], 1-x[j], *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
      if bad: continue
      if any(f(*x) and not newf(*x, 0) and not newf(*x, 1) or newf(*x, 0) and newf(*x, 1) for x in itertools.product((0, 1), repeat=n)): continue
      if all(newf(*x) == newf(*x[:swapidx], x[-1], *x[swapidx+1:-1], x[swapidx]) for x in itertools.product((0, 1), repeat=n+1)): #two symmetric columns
        if (all(f(*x[:swapidx], x[-1]|x[swapidx], *x[swapidx+1:-1]) or not newf(*x) for x in itertools.product((0, 1), repeat=n+1)) or
            all(f(*x[:swapidx], x[-1]&x[swapidx], *x[swapidx+1:-1]) or not newf(*x) for x in itertools.product((0, 1), repeat=n+1))):
          print(i in a, swapidx, hex(i), [x for j, x in enumerate(itertools.product((0, 1), repeat=n+1)) if i&(1<<j)])
  """
def draw_unsolvable_core():
  import matplotlib.pyplot as plt
  vertices = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]

  # Define edges (Hamming distance of 1)
  edges = [
      (v1, v2)
      for v1 in vertices
      for v2 in vertices
      if sum(a != b for a, b in zip(v1, v2)) == 1
  ]

  # Define positions for the vertices in 3D
  pos = {v: v for v in vertices}

  # Draw the graph
  fig = plt.figure(figsize=(8, 6))
  ax = fig.add_subplot(111, projection="3d")

  # Draw edges
  for edge in edges:
      x_coords, y_coords, z_coords = zip(*[pos[edge[0]], pos[edge[1]]])
      ax.plot(x_coords, y_coords, z_coords, color="black", alpha=0.7)

  # Draw nodes with labels
  for v in vertices:
      x, y, z = pos[v]
      popcount = sum(v)  # Count of 1s in the vertex
      color = "green" if popcount % 2 == 0 else "red"
      ax.scatter(x, y, z, color=color, s=100)  # Node
      ax.text(x, y, z, str(v), color=color, fontsize=10)  # Label

  # Set plot limits and labels
  ax.tick_params(axis='both', left=False, top=False, right=False, bottom=False, labelleft=False, labeltop=False, labelright=False, labelbottom=False)
  ax.set_xticks([])
  ax.set_yticks([])
  ax.set_zticks([])
  ax.grid(False)
  ax.set_xlabel("X")
  ax.set_ylabel("Y")
  ax.set_zlabel("Z")
  ax.set_title("QUBO Unsolvable Core as 3D Boolean Hypercube (0,1)^3")

  fig.savefig("qubounsolvecore.png", format='png')
  fig.savefig("qubounsolvecore.svg", format='svg')
#draw_unsolvable_core(); assert False
def gen_cnf_system(n, elim=False, cube=False):
  import itertools
  def get_row(i, x):
    if elim:
      return (tuple(1 if q==i and y==x else 0 for q in range(3) for y in itertools.combinations(range(n), q)) + 
              tuple(-1 if q==i and y==x else (-1 if len(x)==2 else 1+len(x)*(len(x)-3)//2) if q==0 else 1 if len(y)==2 and set(y).issubset(set(x)) else (len(y) if len(x)==2 else 2-len(x)) if len(y)==1 and set(y).issubset(set(x)) else 0 for q in range(n+1) for y in itertools.combinations(range(n), q)))
    elif cube:
      return (tuple(1 if q==i and y==x else 0 for q in range(3) for y in itertools.combinations(range(n), q)) + 
              tuple(0 if not set(x[3:]).issubset(set(y)) or not (set(y)-set(x[3:])).issubset(set(x[:3])) else -1 if q==i and y==x else 1 if len(y)==len(x)-3 else 1 if len(y)==len(x)-1 else -1 for q in range(n+1) for y in itertools.combinations(range(n), q)))
    else:
      return ((1,) + tuple(1 if j in x else 0 for j in range(n)) + tuple(1 if j in x and k in x else 0 for j in range(n) for k in range(j+1, n)) +
           tuple(-1 if q==i and y==x else 0 for q in range(n+1) for y in itertools.combinations(range(n), q)))
  rows = ([["\\rot{$" + z + "$}" for z in ("C",) + tuple(f"C_{j}" for j in range(n)) + tuple(f"C_{{{j}\\times {k}}}" for j in range(n) for k in range(j+1, n)) +
            tuple(f"S_{{{','.join(str(1 if z in y else 0) for z in range(n))}}}" for q in range(n+1) for y in itertools.combinations(range(n), q))]] + 
    [[str(z) for z in get_row(i, x)] for i in range(n+1) for x in itertools.combinations(range(n), i)])
  return '|' + ''.join("l" + ("|" if not cube and (i == 0 or i == n or i == n*(n+1)//2) else "") for i in range(len(rows[0])-(n*(n+1)//2+1 if cube else 0))) + "|\n" + '\\\\\n'.join(' & '.join(col[n*(n+1)//2+1:] if cube else col) for col in (rows[:1] + rows[n*(n+1)//2+2:] if cube else rows))
#print(gen_cnf_system(4), gen_cnf_system(4, elim=True), gen_cnf_system(4, cube=True)); assert False
def shuffle_coeffs(coeffres, n, nsubs):
  fincoeffs = []
  for i in range(1, n+1): fincoeffs.append(coeffres[i])
  for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
    if i < n and j < n: fincoeffs.append(coeffres[1+n+nsubs+k])
  for m in range(nsubs):
    for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
      if i < n and j == n+m: fincoeffs.append(coeffres[1+n+nsubs+k])
  for i in range(n+1, n+nsubs+1): fincoeffs.append(coeffres[i])
  for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
    if i >= n and j >= n: fincoeffs.append(coeffres[1+n+nsubs+k])
  fincoeffs.append(coeffres[0])
  return fincoeffs  
def do_get_qubo_unenc_solve(f, n, greedy=True, mtermgroups=None, maxslack=None):
  import itertools, functools, operator
  nsubs = 0
  if greedy:
    assert mtermgroups is None #not yet implemented
    slacks = []
    num_minterms = sum(1 for x in itertools.product((0, 1), repeat=n) if f(*x))
    while True:
      if nsubs == 0:
        res = get_qubo_unenc_solve(f, n, 0, nomin=True, mtermgroups=mtermgroups)
        if not res is None: break
        nextf = f
      else:
        res = get_qubo_unenc_solve(nextf, n+nsubs-1, 1, nomin=True, maxmterms=True, mtermgroups=mtermgroups)
        slacks += [functools.reduce(operator.or_, (1<<(i>>(nsubs-1)) for i, x in enumerate(itertools.product((0, 1), repeat=n+nsubs-1)) if (1<<i) & res[1][0] == (1<<i) and nextf(*x)))]
        res = (res[0], slacks)
        #delete all mtermgroups that are decided by slack variable, and increase groups by 0, 1 for all those not decided
        #print(nsubs, num_minterms, res, len(check_minterms(shuffle_coeffs(res[0], n, nsubs), f, n, nsubs)) if not res is None else res)
        if len(check_minterms(shuffle_coeffs(res[0], n, nsubs), f, n, nsubs)) == num_minterms: break
        nextf = lambda *args, res=res: 0 if f(*args[:n])==False else (1 if all(get_nary_func(x, n)(*args[:n])==args[n+i] for i, x in enumerate(res[1])) else None)
      nsubs += 1
      if not maxslack is None and nsubs > maxslack: return None
  else:
    while True:
      res = get_qubo_unenc_solve(f, n, nsubs, nomin=True, mtermgroups=mtermgroups)
      if not res is None: break
      nsubs += 1
      if nsubs > maxslack: return None
  if not mtermgroups is None:
    solvedgroups = {mtermgroups[z] for z in mtermgroups if any(get_nary_func(x, n)(*z) for x in res[1])}
    mtermgroups = {z+s: mtermgroups[z] for z in mtermgroups if not mtermgroups[z] in solvedgroups for s in itertools.product((0, 1), repeat=nsubs)}
  print(res)
  coeffres = get_qubo_unenc_solve(lambda *args: 0 if f(*args[:n])==False else (1 if all(get_nary_func(x, n)(*args[:n])==args[n+i] for i, x in enumerate(res[1])) else None), n+nsubs, 0, mtermgroups=mtermgroups)
  fincoeffs = shuffle_coeffs(coeffres[0], n, nsubs)
  assert check_encoding(fincoeffs, f, n, nsubs)
  return fincoeffs, res[1]
def get_qubo_unenc_solve(
    f, n, nsubs, nomin=False, maxmterms=False, mtermgroups=None,
    coefficient_bound=None, timeout=None, threads=None,
    relax_integrality=False, status_only=False, return_status=False,
    msg=True,
):
  import itertools
  #res = fraction_free_gaussian_elim(func_to_quadratic_matrix(lambda *x: False, n+nsubs))
  #print(res); assert False
  #3 var: [1, -1, -1, 1, -1, 1, 1, -1]
  #4 var:
  #[1, -1, -1, 1, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0, 0, 0],
  #[0, 1, 0, -1, -1, 0, 1, 0, 0, -1, 0, 1, 1, 0, -1, 0],
  #[0, 0, 1, -1, -1, 1, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0],
  #[0, 0, 0, 0, -1, 1, 1, -1, 1, -1, -1, 1, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 1, -1, -1, 1, -1, 1, 1, -1]
  encvars = (n+nsubs)*(n+nsubs+1)//2+1
  #conds = [[(x, y) for x, y in zip(z[encvars:], itertools.product((0, 1), repeat=n+nsubs)) if x!=0] for z in res[encvars:]]
  import pulp
  from pulp import LpProblem, LpVariable, lpSum, LpStatus, value
  minterms = {i for i, x in enumerate(itertools.product((0, 1), repeat=n)) if f(*x)}
  discrete_category = 'Continuous' if relax_integrality else 'Integer'
  selector_category = 'Continuous' if relax_integrality else 'Binary'
  slacks = [0 if nsubs==0 and i in minterms else LpVariable(f"c_{i}", 0, cat=discrete_category) for i in range(1<<(n+nsubs))]
  dontcares = {i for i, x in enumerate(itertools.product((0, 1), repeat=n)) if f(*x) is None}
  subs = {} if nsubs==0 else {x: [LpVariable(f"s_{x}_{i}", 0, 1, cat=selector_category) for i in range(1<<nsubs)] for x in minterms}
  prob = LpProblem("QUBO_Slack_Encoding")
  #n-ary has n linear 1-(n-1)==2-n times, n(n-1)/2 quadratic once, 1 constant - n choose 2 + 2*(n choose 2)/n = 1-n(n-1)/2-n(2-n)=1-n(n-1+2(2-n))/2=1+n(n-3)/2
  for popcount in range(3, n+nsubs+1):
    for z in itertools.combinations(range(n+nsubs), popcount):
      zidxs = max(itertools.combinations(z, 3), key=lambda chk: sum(i>>nsubs in minterms or i>>nsubs in dontcares for i in (sum(1<<x for x in y) for j in range(4) for y in itertools.combinations(chk, j))))
      #zidxs = z[:3]
      zrem = tuple(set(z) - set(zidxs))
      prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1))
                    for i, x in (
                      (sum(1<<x for x in zrem), 1),
                      *((sum(1<<x for x in y+zrem), -1) for y in itertools.combinations(zidxs, 1)),
                      *((sum(1<<x for x in y+zrem), 1) for y in itertools.combinations(zidxs, 2)),
                      (sum(1<<x for x in z), -1)
                    )) == 0
      #prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1))
      #              for i, x in (
      #                (0, 1+popcount*(popcount-3)//2),
      #                *((1<<i, 2-popcount) for i in z),
      #                *(((1<<i)|(1<<j), 1) for i, j in itertools.combinations(z, 2)),
      #                (sum(1<<x for x in z), -1))) == 0
  #for z in res[encvars:]:
  #  prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in enumerate(z[encvars:])) == 0
  notfoundmterm = {x: LpVariable(f"f_{x}", 0, 1, cat=selector_category) if maxmterms else 0 for x in subs}
  M = min(1<<10, 1<<(2*(n+nsubs-1)))
  for s in subs:
    for i, x in enumerate(subs[s]):
      prob += slacks[(s<<nsubs) | i] <= x*M
    prob += lpSum(subs[s]) <= len(subs[s])-(1-notfoundmterm[s])
  if len(minterms) != 0:
    for i in range(nsubs):
      prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1) >= 1 #prevent always False
      prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1) <= 1<<len(minterms)-1 #prevent always True
      for k in range(n):
        prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1==s>>(nsubs+k)&1) <= 1<<len(minterms)-1 #prevent alias
        prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1==1-(s>>(nsubs+k)&1)) <= 1<<len(minterms)-1 #prevent anti-alias
  if not mtermgroups is None:
    mtermgroupvars = {x: [] for x in set(mtermgroups.values())}
    for i, x in enumerate(itertools.product((0, 1), repeat=n)):
      if x in mtermgroups:
        for j in range(1<<nsubs):
          v = LpVariable(f"s_{i}_{j}", 0, 1, cat=selector_category)
          prob += slacks[(i<<nsubs) | j] <= v*M
          mtermgroupvars[mtermgroups[x]].append(v)
        if nsubs != 0: subs[i] = mtermgroupvars[mtermgroups[x]][-1<<nsubs:]
    for x in mtermgroupvars:
      prob += lpSum(mtermgroupvars[x]) <= len(mtermgroupvars[x])-1
  coeffs = []
  if not nomin:
    abscoeffs = [LpVariable(f"a_{i}", 0, cat='Integer') for i in range(encvars)]
    zerocoeffs = [LpVariable(f"z_{i}", 0, 1, cat='Binary') for i in range(encvars)]
  #for j, z in enumerate(res[:encvars]):
    #v = -lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in enumerate(z[encvars:]))
  for j, z in enumerate((((0, 1),), *(((0, -1), (1<<i, 1)) for i in range(n+nsubs-1,-1,-1)), *(((0, 1), (1<<i, -1), (1<<j, -1), ((1<<i) | (1<<j), 1)) for i in range(n+nsubs-1,-1,-1) for j in range(i-1,-1,-1)))):
    v = lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in z)
    coeffs.append(v)
    if coefficient_bound is not None:
      prob += v <= coefficient_bound
      prob += v >= -coefficient_bound
    if not nomin:
      prob += abscoeffs[j] >= v
      prob += abscoeffs[j] >= -v
      prob += abscoeffs[j] <= zerocoeffs[j]*M
  if maxmterms: prob.setObjective(lpSum(notfoundmterm[x] for x in notfoundmterm))
  elif not nomin: prob.setObjective(lpSum(abscoeffs) + lpSum(zerocoeffs)*M*encvars)
  solver_options = {
    "IntegralityFocus": 1,
    "MIPFocus": 1 if nomin and not maxmterms else 0,
  }
  if timeout is not None:
    solver_options["TimeLimit"] = timeout
  if threads is not None:
    solver_options["Threads"] = threads
  status = solve_pulp_with_gurobi_fallback(
    prob, msg=msg, **solver_options,
  )
  prob.sol_status
  if status_only:
    if status == 1:
      return "feasible"
    if status == -1:
      return "infeasible"
    return "unknown"
  status_name = "feasible" if status == 1 else (
    "infeasible" if status == -1 else "unknown"
  )
  if status == 1 or status == 0 and (not nomin or maxmterms) and not prob.objective.value() is None:
    #print([[int(value(v)) for v in subs[s]] for s in subs], [int(value(v)) for v in slacks], [int(value(v)) for v in coeffs])
    #if not nomin: print([int(value(v)) for v in abscoeffs], [int(value(v)) for v in zerocoeffs])
    #num_minterms = sum(1 for v in slacks if int(value(v))==0)
    result = ([1 if value(v) is None else int(value(v)) for v in coeffs], [sum(1<<s for s in subs if next(iter(((j>>i)&1)!=0 for j, v in enumerate(subs[s]) if int(value(v))==0), False)) for i in range(nsubs)])
  else:
    result = None
  return (result, status_name) if return_status else result

  print(res, conds, [z[encvars:] for z in res[encvars:]]); assert False  
  #print([sum(x for x, y in z if not f(*y)) for z in conds])
  unencs = []
  for i in range(1<<(1<<n)):
    f = get_nary_func(i, n)
    #if any(len(set(1 if x >= 0 else -1 for x, y in z if not f(*y)))==1 for z in conds): unencs.append(i)
    test = fraction_free_gaussian_elim([[0 if f(*y) else x for x, y in zip(z[encvars:], itertools.product((0, 1), repeat=n))] for z in res[encvars:]], backsub=False)
    if any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test): unencs.append(i)
    if is_qubo_unencodable_core(f, n) != any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test):
      print(i, test, is_qubo_unencodable_core(f, n), any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test))
    #if any(len(set(1 if x >= 0 else -1 for x, y in z if not f(*(y[comb[j]] for j in range(n)))))==1 for z in conds for comb in itertools.permutations(range(n))): unencs.append(i)
  return unencs
#print([len(get_qubo_unenc_solve(n)) for n in range(4, 6)]); assert False
def num_bool_func(n): #https://oeis.org/A000133
  return ((1<<(1<<n))+((1<<n)-1)*(1<<((1<<(n-1))+1)))//(1<<(n+1))
#def partition(n, d, depth=0):
#    if d == depth: return [[]]
#    return [item + [i] for i in range(n+1) for item in partition(n-i, d, depth=depth+1)]
#def non_neg_partition(n, d): return [[n-sum(p)] + p for p in partition(n, d-1)]
def partition(n, I=1):
    yield () if n==0 else (n,)
    for i in range(I, n//2 + 1):
        for p in partition(n-i, i):
            yield (i,) + p
def partition_lin(n, d, depth=0):
  if d == depth:
    if n==0: yield ()
  else: yield from (item + (i,) for i in range(n+1) for item in partition_lin(n-i*(depth+1), d, depth=depth+1))
def get_num_p_equiv_bool_func(n):
  import math, operator, functools
  fracs = [(1<<(sum(functools.reduce(operator.mul, (1<<math.gcd(t, li) for li in l), 1) for t in range(1, w+1))//w),
             functools.reduce(operator.mul, (j**c*math.factorial(c) for j in range(1, max(l,default=0)+1) for c in (sum(li==j for li in l),)), 1))
              for l in partition(n) for w in (math.lcm(*l),)]
  return next(iter(sum(x*(m//y) for x, y in fracs)//m//2 for m in (math.lcm(*(z for _, z in fracs)),)))
#print([get_num_p_equiv_bool_func(n) for n in range(13)]); assert False
def mobius(x):
  import math
  fs, i = {}, 2
  while i <= math.isqrt(x):
    while x % i == 0:
      fs[i], x = fs.get(i, 0) + 1, x // i
    i += 1
  if x != 1: fs[x] = 1
  return (1 if (len(fs)&1)==0 else -1) if all(fs[z]==1 for z in fs) else 0
def get_num_equiv_bool_func(n, sc=False):
  import math, operator, functools
  def e(k): return sum((1<<d)*mobius(k//d) for d in range(1, k+1) if k % d == 0)//k
  def g(two_k): return sum((1<<(d//2))*mobius(two_k//d) for d in range(1, two_k+1) if two_k % d == 0 and two_k//2 % d != 0)//two_k
  return sum(math.factorial(n)*(1<<n)//functools.reduce(operator.mul, (math.factorial(ji)*(2*(n-i))**ji for i, ji in enumerate(j)), 1)*
    sum(functools.reduce(operator.mul, (0 if sc and d&1 else 1<<x for d, x in a), 1) for a in
        ([[(1,1)]] if n==0 else functools.reduce(lambda x,y: [[(math.lcm(p,q),math.gcd(p,q)*ip*jq) for p, ip in a for q, jq in b] for a in x for b in y],
                         ([[(d, e(d)) for d in range(1, i+1) if i % d ==0],
                           [(d, g(d)) for d in range(1, 2*i+1) if 2*i % d == 0 and i % d != 0]]
                                    for i in range(1, n+1) for _ in range(j[n-i]))))) for j in partition_lin(n, n))//(math.factorial(n)*(1<<n))
#print([get_num_equiv_bool_func(n,True) for n in range(1,10)]); assert False #https://oeis.org/A000610
#print([get_num_equiv_bool_func(n) for n in range(0,10)]); assert False #https://oeis.org/A000616
#print([(get_num_equiv_bool_func(n)+get_num_equiv_bool_func(n,True))//2 for n in range(0,10)]); assert False #https://oeis.org/A000370 == (https://oeis.org/A000616 + https://oeis.org/A000610)//2
def get_num_self_comp_bool_func(n): #https://oeis.org/A001320
  return ((1<<n)-1)*(1<<((1<<(n-1))-n))
def get_num_nondegen_bool_func(n): #https://oeis.org/A000371
  import math
  return sum((-1 if (n-k)&1 else 1)*math.comb(n, k)*(1<<(1<<k)) for k in range(n+1))
#print([get_num_nondegen_bool_func(n) for n in range(8)]); assert False
#print(is_qubo_unencodable(get_nary_func(0x61281, 5), 5)); assert False
#for i in (0x10168, 0x31442, 0x80040142, 0xc0040142,    0x61281, 0x5120126, 0x5320526, 0x1904400a, 0x2c400a32): #5 var counter examples
#  print(is_qubo_unencodable(get_nary_func(i, 5), 5))
#print(do_get_qubo_unenc_solve(lambda a,b,c,d,e,f,g,h,i,j,k,l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, False)); assert False
#print(do_get_qubo_unenc_solve(lambda a,b,c,d: a|b|c|d, 4)); assert False
#print(do_get_qubo_unenc_solve(lambda a,b,c,d,e,f,g: a|b|c|d|e|f|g, 7)); assert False
#for n in range(1,5):
#  for x in range(1<<(1<<n)): print(n, x, do_get_qubo_unenc_solve(get_nary_func(x, n), n))
#  #print(sum([get_qubo_unenc_solve(get_nary_func(x, n), n, 0) for x in range(1<<(1<<n))]))
#  print(len([x for x in range(1<<(1<<n)) if is_qubo_unencodable(get_nary_func(x, n), n)]))
#assert False

def num_func_to_pop_sort_num_func(s, n):
  import itertools
  d = {sum(1<<j for j in x): i for i, x in enumerate(x for i in range(n+1) for x in itertools.combinations(range(n), i))}
  return sum(1<<d[x] for x in d if s&(1<<x))
def check_all_minterms(n):
  #[x for x in range(256) if ((x & 0x69)==0x69 or (x & 0x96)==0x96) and (x&0xFF)!=0xFF] #30 3-variable functions not encodable without slack minterms contain (sum(x) in {0,2} or sum(x) in {1,3}) and not contain sum(x) in {0,1,2,3}
  import itertools, functools, operator, random
  #res = [i for i in range(1<<(1<<n)) if ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]]
  affine5 = [0x00000000, 0x80000000, 0x80008000, 0x00808080, 0x80808080, 0x08888000, 0xaa2a2a80, 0x88080808,
             0x2888a000, 0xf7788000, 0xa8202020, 0x08880888, 0xbd686868, 0xaa808080, 0x7e686868, 0x2208a208,
             0x08888888, 0x88888888, 0xea404040, 0x2a802a80, 0x73d28c88, 0xea808080, 0xa28280a0, 0x13284c88,
             0xa2220888, 0xaae6da80, 0x58d87888, 0x8c88ac28, 0x8880f880, 0x9ee8e888, 0x4268c268, 0x16704c80,
             0x78888888, 0x4966bac0, 0x372840a0, 0x5208d288, 0x7ca00428, 0xf8880888, 0x2ec0ae40, 0xf888f888,
             0x58362ec0, 0x0eb8f6c0, 0x567cea40, 0xf8887888, 0x78887888, 0xe72890a0, 0x268cea40, 0x6248eac0]
  res = set()  
  for idxs in itertools.combinations(range(1<<n), n+1):
    break
    s = sum(1<<((1<<n)-i-1) for i in idxs)
    f = get_nary_func(s, n)
    if ilp_ideal_qubo_encoding(f, n, [[]], nomin=True) == [None]:
      if is_qubo_unencodable_reduce(f, n): continue
      res.add(s)
      print(hex(s))
      #with open("res5.txt", "w") as f:
      #  f.write(str(res))
  #assert False, res
  #for i in (0x10168, 0x31442, 0x80040142, 0xc0040142,    0x61281, 0x5120126, 0x5320526, 0x1904400a, 0x2c400a32): #range(0x80040142, 1<<(1<<n)): #for i in affine5:
  #  #i = random.randrange(0, 1<<(1<<n))
  #  #i = 0x2c400a32    
  #  if is_qubo_unencodable_core(get_nary_func(i, n), n) != (ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]):
  #    print((i, is_qubo_unencodable_core(get_nary_func(i, n), n), ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True)))
  #  #assert is_qubo_unencodable_core(get_nary_func(i, n), n) == (ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]), (i, is_qubo_unencodable_core(get_nary_func(i, n), n), ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True))
  import os
  namespace = {'res': {}}
  if os.path.exists("res.txt"):
    with open("res.txt", "r") as file:
      exec(file.read(), namespace)
  res = namespace['res']
  res=set(res); notinset=set(range((1<<(1<<n))-1))-res
  print(anf_to_formula(gen_anf(nary_func_to_num(lambda *args: sum(x<<i for i, x in enumerate(args)) in res, 1<<n), 1<<n), 1<<n)); assert False
  print(num_func_to_formula(nary_func_to_num(lambda *args: sum(x<<i for i, x in enumerate(args)) in res, 1<<n), 1<<n, to_anf=True)); assert False
  #sols = {}
  #for i in itertools.combinations(range(1<<n), 8):
  #  s = sum(1<<x for x in i)
  #  for j in itertools.combinations(range(8), 4):
  #    p = sum(1<<i[x] for x in j)
  #    if not any(x for x in notinset if x & p == p and x & s != s):
  #      if not s in sols: sols[s] = []
  #      sols[s].append(p)
  #  if s in sols: print(hex(s), len(sols[s]), sols[s])
  #assert False, len(sols)
  #s = {0xff: [105, 150], 0xf0f: [1545, 2310], 0xf00f: [24585, 36870], 0x3333: [4641, 8466],
  #    0xcc33: [18465, 33810], 0xc3c3: [17025, 33090], 0x5555: [5185, 16660], 0xaa55: [10305, 33300],
  #    0xa5a5: [9345, 33060], 0x9999: [6273, 33048], 0x6666: [9282, 16932], 0x5a5a: [6210, 16920],
  #    0x55aa: [5250, 16680], 0xaaaa: [10370, 33320], 0x3c3c: [6180, 9240], 0x33cc: [4740, 8520],
  #    0xcccc: [18564, 33864], 0xff0: [1680, 2400], 0xf0f0: [24720, 36960], 0xff00: [26880, 38400]}
  #known = [x for x in range(1<<(1<<n)) if any((x&s[v][0]==s[v][0] or x&s[v][1]==s[v][1]) and x&v!=v for v in s)]
  #print([hex(x) for x in set(res)-set(known)]); assert False
  #print(num_func_to_formula(functools.reduce(operator.or_, (1<<x for x in (set(res) - set()))), 1<<n, to_cnf=False)); assert False
  #with open("res.txt", "w") as f:
  #  f.write(str(res))
  allwts, wts = {i: 0 for i in range((1<<n)+1)}, {i: 0 for i in range((1<<n)+1)}
  for i in range(1<<(1<<n)): allwts[i.bit_count()] += 1
  for i in res: wts[i.bit_count()] += 1
  vals = []
  for comb in itertools.combinations(range(n), 3):
    for alias in (lambda x, j: not x[j], lambda x, j: x[j], #always false/true, alias and inverse aliases
                  lambda x, j: x[j]==x[comb[0]], lambda x, j: x[j]==x[comb[1]], lambda x, j: x[j]==x[comb[2]], #some ambiguous with combs
                  lambda x, j: x[j]!=x[comb[0]], lambda x, j: x[j]!=x[comb[1]], lambda x, j: x[j]!=x[comb[2]]): #some ambiguous with combs
      d = {i: 0 for i in range(n+1)}
      for i, x in enumerate(itertools.product((0, 1), repeat=n)):
        if all(alias(x, j) or j in comb for j in range(n)): d[sum(x[j] for j in comb)] |= 1<<i
      vals.append((d[0]|d[2], d[1]|d[3], functools.reduce(operator.or_, d.values())))
    for st, col, sym, jn in (((0, 2), 0, lambda x, j: x[j] == ((1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                        ((0, 2), 2, lambda x, j: x[j] == ((1-x[comb[0]])&x[comb[1]]&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((0, 2), 0, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) == 2 or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.and_),
                    ((1, 3), 0, lambda x, j: x[j] == ((1-x[comb[0]])&x[comb[1]]&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 1, lambda x, j: x[j] == (x[comb[0]]&(1-x[comb[1]])&x[comb[2]] or (1-x[comb[0]])&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 2, lambda x, j: x[j] == ((1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 0, lambda x, j: x[j] == (x[comb[0]]&x[comb[1]]&x[comb[2]] or (1-x[comb[0]])&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 0, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) in (1, 3) and not (1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&x[comb[2]]), operator.and_),
                    ((1, 3), 2, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) in (1, 3) and not x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]]) or x[comb[0]]&(1-x[comb[1]])&x[comb[2]]), operator.and_)
                    ):
      z, y = 0, next(iter(set(range(n))-set(comb)))
      for i, x in enumerate(itertools.product((0, 1), repeat=n)):
        if sym(x, y) and sum(jn(x[comb[j]], x[y]) if j==col else x[comb[j]] for j in range(3)) in st: z |= 1<<i
      vals.append((z, z, (1<<(1<<n))-1))
  known = [x for x in range(1<<(1<<n)) if any((x&v[0]==v[0] or x&v[1]==v[1]) and x&v[2]!=v[2] for v in vals)]
  assert set(known)==set(res), len(known) #set(known).issubset(set(res))
  #print(num_func_to_formula(functools.reduce(operator.or_, (1<<x for x in (set(res) - set(known)))), 1<<n, to_cnf=False)); assert False
  #res=set(res); notinset=set(range((1<<(1<<n))-1))-res
  #base = {x for x in sorted(range(1<<(1<<n)), key=lambda x: x.bit_count()) if all(x&z!=x for z in notinset)}
  #base2={x for x in sorted(range(1<<(1<<n)), key=lambda x: x.bit_count()) if all(x|z!=x for z in res)}
  #{x for x in set(base) if not any(z!=x and z&x==z for z in base)}
  #{x for x in set(base2) if not any(z!=x and z|x==z for z in base2)}
  #print(res, [[z for i, z in enumerate(itertools.product((0, 1), repeat=n)) if x&(1<<i)] for x in res], allwts, wts)
#4 3-cores {38400, 26880, 17025, 10370, 18564, 9345, 36870, 6273, 5250, 24585, 4740, 2310, 1545, 24720, 1680, 33810, 8466, 33300, 16660, 150, 16920, 33048, 9240, 18465, 4641, 33060, 16932, 6180, 33320, 16680, 10305, 33090, 9282, 6210, 5185, 33864, 8520, 36960, 2400, 105}
#4 4-cores {26753, 37954, 24856, 37412, 18724, 10562, 6278, 33128, 16937, 9289, 6241, 9362, 17044, 33046, 34328, 5761}
#check_all_minterms(4); assert False
def find_lin_eq_mod_n_eq_k(nbits1, nbits2, modn, eqval, limited=True):
  import itertools
  def bits_to_int(x, limited=limited):
    if limited and not modn is None and (1<<len(x)) != modn and len(x) > 1:
      highlimit = modn-(1<<(len(x)-1))
      return sum((1<<i)*x for i,x in enumerate(x[:-1])) + highlimit*x[-1]
    else: return sum((1<<i)*x for i,x in enumerate(x))
  def do_mod_n(x): return x if modn is None else x % modn
  def do_mul(x, y, z):
    return do_mod_n(x*y)==(z if eqval is None else eqval)
  outbits = 0 if not eqval is None else nbits1+nbits2 if modn is None else (modn-1).bit_length()
  #return ilp_linear_eq_encoding(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:])), nbits1+nbits2+outbits, Cmin=1, Cmax=8*modn-1, Cmaxr=(modn-1)*(modn-1)*8)
  #return ilp_linear_eq_encoding(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:])), nbits1+nbits2+outbits, Cmin=1, Cmax=2*modn-1, Cmaxr=(modn-1)*(modn-1))
  minterms = set(xy for xy in itertools.product(*([[0,1]]*(nbits1+nbits2+outbits))) if do_mul(bits_to_int(xy[:nbits1]), bits_to_int(xy[nbits1:nbits1+nbits2]), bits_to_int(xy[nbits1+nbits2:])))
  print(minterms) #([n*n]*nbits1+[n]*nbits2+[1]*outbits,): 
  for cd in itertools.product(*(range(modn*2) for i in range(nbits1+nbits2+outbits))): #breadth_first_permutations(modn*2-1, nbits1+nbits2):
    gs, bs = set(), set()
    for xy in itertools.product(*([[0,1]]*(nbits1+nbits2+outbits))):
      #print(xy)
      s = sum(c*x for c,x in zip(cd, xy))
      if xy in minterms:
        if s in bs: break
        gs.add(s)
      else:
        if s in gs: break
        bs.add(s)
    else: return (cd, gs, bs)
    #print(cd, gs, bs)
  #[(cd,sg,sb) for cd in list(itertools.product(*([range(0,8)]*4))) for sg, sb in ((set(sum(c*x for c,x in zip(xy, (cd[0],cd[1],cd[0],cd[2],cd[3],cd[2]))) for xy in itertools.product(*([[0,1]]*6)) if (xy[0]+2*xy[1]+xy[2])*(xy[3]+2*xy[4]+xy[5]) % 5 == 4), set(sum(c*x for c,x in zip(xy, (cd[0],cd[1],cd[0],cd[2],cd[3],cd[2]))) for xy in itertools.product(*([[0,1]]*6)) if (xy[0]+2*xy[1]+xy[2])*(xy[3]+2*xy[4]+xy[5]) % 5 != 4)),) if len(sg.intersection(sb))==0]
#for n in (5,): #(2, 3, 5, 7, 11, 13, 15):
#  for i in (None,): #range(n):
#    print(n, i, find_lin_eq_mod_n_eq_k((n-1).bit_length(), (n-1).bit_length(), n, i, limited=True))
#assert False
def get_qubo_enc_decompose(f, n):
  import itertools
  import numpy as np
  #minterms = np.array([x for x in itertools.product((0,1), repeat=n) if f(*x)], dtype=np.uint8)
  #maxterms = np.array([x for x in itertools.product((0,1), repeat=n) if not f(*x)], dtype=np.uint8)
  minterms = {tuple(x) for x in itertools.product((0,1), repeat=n) if f(*x)}
  def check_dontcare(x): return True if x is None else x
  maxterms = {tuple(x) for x in itertools.product((0,1), repeat=n) if not check_dontcare(f(*x))}
  solution = [0]*(n*(n+1)//2+1)
  def compute_index(n, i, j): return n*(n-1)//2 - (n-i-1)*(n-i)//2 + (j-i-1)
  def evalquboenc(*args): return sum(c*d for c,d in zip(args, solution[:n])) + sum(args[i]*args[j]*solution[n+k] for k, (i, j) in enumerate((i, j) for i in range(n) for j in range(i+1, n))) + solution[-1]
  for tryslack in (False, True):
    for k in range(n+1, 0, -1):
      for comb in itertools.combinations(range(n), k):
        #maxterm = np.unique(maxterms[:,comb], axis=0)
        #minterm = np.unique(minterms[:,comb], axis=0)
        #maxterm = maxterm.view([('', maxterm.dtype)] * maxterm.shape[1])
        #minterm = minterm.view([('', minterm.dtype)] * minterm.shape[1])      
        #elimmaxterms = np.setdiff1d(maxterm, minterm, assume_unique=True).view(maxterm.dtype).reshape(-1, maxterm.shape[1])
        maxterm = {tuple(row[i] for i in comb): row for row in maxterms}
        minterm = {tuple(row[i] for i in comb): row for row in minterms}
        elimmaxterms = maxterm.keys() - minterm.keys()
        if len(elimmaxterms)==0: continue
        #dontcare = np.setdiff1d(np.unique(maxterms[:,comb], axis=0), elimmaxterms)
        fnew = lambda *args: 0 if args in elimmaxterms else 1 if args in minterm else None
        if tryslack:
          ret = iqp_ideal_qubo_encoding_allsubs(fnew, k, 1)
        else: ret = (ilp_ideal_qubo_encoding(fnew, k, [[]])[0], [])
        print(comb, ret, len(elimmaxterms), len(maxterms))
        if not ret is None and not ret[0] is None:
          for term in elimmaxterms: maxterms.remove(maxterm[term])
          print(comb, ret, len(elimmaxterms), len(maxterms))
          if tryslack:
            def handle_slack(x, s): return None if x and not s else x==s
            return get_qubo_enc_decompose(lambda *args: f(*args[:n]) and handle_slack(get_nary_func(ret[1][0], k)(*(args[i] for i in comb)), args[n]), n+1)
          for i in range(k):
            solution[comb[i]] += ret[0][i]
            for j in range(i+1, k):
              solution[n+compute_index(n, comb[i], comb[j])] += ret[0][k+compute_index(k, i, j)]
          solution[-1] += ret[0][-1]
          if len(maxterms) == 0: break
      else: continue
      break
    else: continue
    break
  assert all(evalquboenc(*x) == 0 for x in itertools.product((0,1), repeat=n) if f(*x))
  assert all(evalquboenc(*x) > 0 for x in itertools.product((0,1), repeat=n) if not f(*x))
  return solution
#print(get_qubo_enc_decompose(lambda a,b,c,d,e,f: b|(1-c) and (2*a+1*b+c)*(2*d+1*e+f)%5==1, 6)); assert False
#print(get_qubo_enc_decompose(lambda a,b,c,d,e,f,g,h,i,j: (15*a+8*b+4*c+2*d+e)*(15*f+8*g+4*h+2*i+j)%31==1, 10)); assert False
@functools.lru_cache(maxsize=1)
def get_qubo_ilp_mul_mod_n_eq_k_sols():
  """Load the verified modular certificate database from versioned JSON."""
  from .modular_cache import load_modular_cache
  return load_modular_cache()


@functools.lru_cache(maxsize=None)
def _direct_power_of_two_modular_entry(modn, eqval, square):
  """Generate cheap proved power-of-two classes without static caching."""
  if (
      square
      or eqval is None
      or modn < 4
      or (modn & (modn-1)) != 0
  ):
    return None
  exponent = modn.bit_length()-1
  # The generic catalog adapter requires an explicit witness table.  The
  # direct API verifies exponents 13--20 algebraically and intentionally does
  # not retain their exponentially large tables.
  if exponent > 12:
    return None
  if eqval == 1:
    from .modular_qubo import direct_power_of_two_unit_product_qubo
    try:
      problem, encoding = direct_power_of_two_unit_product_qubo(exponent)
    except ValueError:
      return None
  elif eqval == modn//2:
    from .modular_qubo import direct_prime_power_top_gcd_product_qubo
    problem, encoding = direct_prime_power_top_gcd_product_qubo(2, exponent)
  else:
    return None
  left_bits = len(problem.left_basis)
  right_bits = len(problem.right_basis)

  def raw_word(bits):
    return sum(int(bit) << index for index, bit in enumerate(bits))

  mterms = tuple(
    (
      raw_word(original[:left_bits]),
      raw_word(original[left_bits:]),
      0,
    )
    for _semantic, original, _auxiliary in encoding.zero_witnesses
  )
  raw_witnesses = tuple(
    (
      raw_word(original[:left_bits]),
      raw_word(original[left_bits:]),
      tuple(map(int, auxiliary)),
    )
    for _semantic, original, auxiliary in encoding.zero_witnesses
  )
  subterms = [
    {
      (left, right)
      for left, right, auxiliary in raw_witnesses
      if auxiliary[index]
    }
    for index in range(encoding.nsubs)
  ]
  return (
    left_bits,
    right_bits,
    tuple(problem.left_basis),
    tuple(problem.right_basis),
    (),
    mterms,
    list(encoding.coefficients),
    subterms,
  )


def check_submodularity(f, n):
  import itertools
  mterms = {S for S in itertools.product((0, 1), repeat=n) if f(*S)}
  for S in itertools.product((0, 1), repeat=n):
    for T in itertools.product((0, 1), repeat=n):
      if T < S: continue
      if (S in mterms) + (T in mterms) < (tuple(x|y for x, y in zip(S, T)) in mterms) + (tuple(x&y for x, y in zip(S, T)) in mterms): return False
  return True
def solve_grouped_ideal_qubo_cutting_plane(n, mtermgroups, max_constraints=1900):
  """Find a grouped ideal QUBO while staying below restricted Gurobi limits.

  The original finite-difference formulation creates one integer energy
  variable for every truth-table row.  Here the quadratic coefficients are
  the only integer variables.  Invalid-row inequalities are added as cutting
  planes until the candidate is valid over the complete truth table.
  """
  import functools, itertools, math
  from fractions import Fraction
  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError:
    return None

  valid = tuple(mtermgroups)
  valid_set = set(valid)
  groups = {}
  for assignment, group in mtermgroups.items():
    groups.setdefault(group, []).append(assignment)
  invalid = [
    assignment for assignment in itertools.product((0, 1), repeat=n)
    if assignment not in valid_set
  ]
  ncoeffs = n + n*(n-1)//2 + 1
  coefficient_bound = min(1 << 10, 1 << (2*(n-1)))

  def features(assignment):
    return assignment + tuple(
      assignment[i]*assignment[j]
      for i in range(n) for j in range(i+1, n)
    ) + (1,)

  def energy(assignment, coefficients):
    index = 0
    result = 0
    for value in assignment:
      result += value*coefficients[index]
      index += 1
    for i in range(n):
      for j in range(i+1, n):
        result += assignment[i]*assignment[j]*coefficients[index]
        index += 1
    return result + coefficients[-1]

  def solve_fixed_representatives(representatives):
    model = gp.Model("QUBO_Fixed_Representatives")
    model.Params.OutputFlag = 0
    model.Params.IntegralityFocus = 1
    coefficient_vars = model.addVars(
      ncoeffs, lb=-coefficient_bound, ub=coefficient_bound,
      vtype=GRB.CONTINUOUS, name="q"
    )
    for assignment in valid:
      expression = gp.quicksum(
        value*coefficient_vars[index]
        for index, value in enumerate(features(assignment)) if value
      )
      model.addConstr(expression >= 0)
    for assignment in representatives:
      expression = gp.quicksum(
        value*coefficient_vars[index]
        for index, value in enumerate(features(assignment)) if value
      )
      model.addConstr(expression <= 0)
    model.setObjective(0, GRB.MINIMIZE)
    model.update()
    available_cuts = max_constraints - model.NumConstrs
    if available_cuts <= 0:
      model.dispose()
      return None
    active_cuts = {}

    def add_cut(assignment):
      expression = gp.quicksum(
        value*coefficient_vars[index]
        for index, value in enumerate(features(assignment)) if value
      )
      active_cuts[assignment] = model.addConstr(expression >= 1)

    initial_count = min(256, available_cuts, len(invalid))
    for index in ({
      index*len(invalid)//initial_count for index in range(initial_count)
    } if initial_count else ()):
      add_cut(invalid[index])
    for _ in range(50):
      model.optimize()
      if model.Status == GRB.INFEASIBLE or model.SolCount == 0:
        model.dispose()
        return None
      rational = [
        Fraction(coefficient_vars[index].X).limit_denominator(4096)
        for index in range(ncoeffs)
      ]
      denominator = functools.reduce(
        math.lcm, (value.denominator for value in rational), 1
      )
      result = [
        value.numerator*(denominator//value.denominator) for value in rational
      ]
      divisor = functools.reduce(math.gcd, map(abs, result), 0)
      if divisor > 1:
        result = [value//divisor for value in result]
      if (any(energy(assignment, result) < 0 for assignment in valid)
          or any(energy(assignment, result) != 0
                 for assignment in representatives)):
        model.dispose()
        return None
      violations = sorted(
        (energy(assignment, result), assignment)
        for assignment in invalid
        if energy(assignment, result) < 1
      )
      if not violations:
        model.dispose()
        return result
      new_violations = [
        assignment for _, assignment in violations
        if assignment not in active_cuts
      ]
      free_slots = available_cuts-len(active_cuts)
      if len(new_violations) > free_slots:
        removable = sorted(
          (
            (energy(assignment, result), assignment)
            for assignment in active_cuts
            if energy(assignment, result) > 1
          ),
          reverse=True,
        )
        for _, assignment in removable[:len(new_violations)-free_slots]:
          model.remove(active_cuts.pop(assignment))
        model.update()
        free_slots = available_cuts-len(active_cuts)
      if free_slots == 0:
        model.dispose()
        return None
      for assignment in new_violations[:free_slots]:
        add_cut(assignment)
    model.dispose()
    return None

  try:
    sorted_groups = [sorted(assignments) for assignments in groups.values()]
    for offset in range(min(8, max(map(len, sorted_groups), default=0))):
      fixed_result = solve_fixed_representatives(
        [assignments[offset % len(assignments)] for assignments in sorted_groups]
      )
      if fixed_result is not None:
        return fixed_result

    model = gp.Model("QUBO_Grouped_Cutting_Plane")
    model.Params.OutputFlag = 0
    model.Params.IntegralityFocus = 1
    model.Params.MIPFocus = 1
    coefficients = model.addVars(
      ncoeffs, lb=-coefficient_bound, ub=coefficient_bound,
      vtype=GRB.INTEGER, name="q"
    )
    valid_expressions = {}
    for assignment in valid:
      expression = gp.quicksum(
        value*coefficients[index]
        for index, value in enumerate(features(assignment)) if value
      )
      valid_expressions[assignment] = expression
      model.addConstr(expression >= 0)
    for assignments in groups.values():
      # Energies are nonnegative integers.  A sum below the group cardinality
      # therefore forces at least one representative to have exactly zero
      # energy without introducing one binary selector per truth-table row.
      model.addConstr(
        gp.quicksum(valid_expressions[assignment]
                    for assignment in assignments) <= len(assignments)-1
      )
    model.setObjective(0, GRB.MINIMIZE)
    model.update()

    available_cuts = max_constraints - model.NumConstrs
    if available_cuts <= 0:
      return None
    initial_count = min(256, available_cuts, len(invalid))
    initial_indices = {
      index*len(invalid)//initial_count for index in range(initial_count)
    } if initial_count else set()
    active_cuts = {}

    def add_cut(assignment):
      expression = gp.quicksum(
        value*coefficients[index]
        for index, value in enumerate(features(assignment)) if value
      )
      active_cuts[assignment] = model.addConstr(expression >= 1)

    for index in initial_indices:
      add_cut(invalid[index])

    for _ in range(100):
      model.optimize()
      if model.Status == GRB.INFEASIBLE or model.SolCount == 0:
        return None
      result = [int(round(coefficients[index].X)) for index in range(ncoeffs)]
      violations = [
        (energy(assignment, result), assignment)
        for assignment in invalid
        if energy(assignment, result) < 1
      ]
      if not violations:
        return result
      violations.sort()

      new_violations = [
        assignment for _, assignment in violations
        if assignment not in active_cuts
      ]
      free_slots = available_cuts - len(active_cuts)
      if len(new_violations) > free_slots:
        removable = sorted(
          (
            (energy(assignment, result), assignment)
            for assignment in active_cuts
            if energy(assignment, result) > 1
          ),
          reverse=True,
        )
        remove_count = min(len(removable), len(new_violations)-free_slots)
        for _, assignment in removable[:remove_count]:
          model.remove(active_cuts.pop(assignment))
        model.update()
        free_slots = available_cuts - len(active_cuts)
      if free_slots == 0:
        return None
      for assignment in new_violations[:free_slots]:
        add_cut(assignment)
    return None
  except gp.GurobiError:
    return None
def do_get_qubo_ilp_mul_mod_n_eq_k(nbits1, nbits2, modn=None, eqval=None, square=False, nowrap=True, usecoeffs=None, usecoeffs2=None, usecoeffs3=None, nsubs=0):
  import math, itertools
  if modn is not None:
    from .modular_cache import is_prime_power_modulus
    if not is_prime_power_modulus(modn):
      raise ValueError(
        "non-prime-power modular relations are CRT-derived; synthesize the "
        "missing prime-power component instead"
      )
  def disambiguate_int(x, coeffs, valid):
    if not valid is None: return x in valid
    if not coeffs is None:
      m = get_num_limit_map(coeffs, modn)
      return m[bits_to_int(x, coeffs)%modn] == bits_to_int(x, None)
    else: return bits_to_int(x, coeffs) < modn
  def bits_to_int(x, coeffs):
    if not coeffs is None: return sum(c*z for c,z in zip(coeffs, x))
    else: return sum((1<<i)*z for i,z in enumerate(x))
  def do_mod_n(x): return x if modn is None else x % modn
  def do_filter_mod_n(x): return True #if modn is None else x < modn
  def do_mul(x, y, z):
    return do_filter_mod_n(x) and do_filter_mod_n(y) and do_mod_n(x*(x if square else y))==do_mod_n(z if eqval is None else eqval)
  def handle_dont_care(args, valset, iseq):
    return None if iseq and not args in valset else iseq
  outbits = 0 if not eqval is None else nbits1+nbits2 if modn is None else (modn-1).bit_length()
  #slacklim = (modn-1)*(modn-1)//modn if limited else ((1<<nbits1)-1)*((1<<nbits2)-1)//modn
  #knownsubs = [lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:], None)) and ((bits_to_int(args[:nbits1])*bits_to_int(args[nbits1:nbits1+nbits2])//modn)>>i)&1!=0 for i in range(slacklim.bit_length())]
  #print(ilp_factor_qubo_encoding(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:], None)), nbits1+nbits2+outbits, nsubs=1, is_symmetric=False, is_square=False, lineq=None))
  #ret = iqp_ideal_qubo_encoding_allsubs(lambda *args: do_mul(bits_to_int(args[:nbits1]), bits_to_int(args[nbits1:nbits1+nbits2]), bits_to_int(args[nbits1+nbits2:], None)), nbits1+nbits2+outbits, nsubs=len(knownsubs), knownsubs=knownsubs)
  #ret = iqp_ideal_qubo_encoding_greedy(lambda *args: handle_dont_care(disambiguate_int(args[:nbits1], coeffs), disambiguate_int(args[nbits1:nbits1+nbits2], coeffs), do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs), bits_to_int(args[nbits1+nbits2:], None))), nbits1+nbits2+outbits)
  allcover = {(do_mod_n(x), do_mod_n(y), do_mod_n(z)) for args in itertools.product([0,1], repeat=nbits1+nbits2+outbits)
            for x, y, z in ((bits_to_int(args[:nbits1], None), bits_to_int(args[nbits1:nbits1+nbits2], None), bits_to_int(args[nbits1+nbits2:], None)),)
            if do_mul(x, y, z)}
  cover, cover2, cover3 = [{x[i] for x in allcover} for i in range(3)]
  for coeffs3 in find_valid_bases(modn, outbits, cover3, nowrap=nowrap) if usecoeffs3 is None else usecoeffs3:
    valid3 = {x: set() for x in range(modn)}
    for p in itertools.product([0,1], repeat=outbits): valid3[bits_to_int(p, coeffs3)%modn].add(p)
    for coeffs in find_valid_bases(modn, nbits1, cover, nowrap=nowrap) if usecoeffs is None else usecoeffs: #[[1<<i for i in range(nbits1)]]:
      #if outbits!=0 and sum(coeffs) > sum(coeffs3): continue
      valid = {x: set() for x in range(modn)}
      for p in itertools.product([0,1], repeat=nbits1): valid[bits_to_int(p, coeffs)%modn].add(p)
      for coeffs2 in find_valid_bases(modn, nbits2, cover2, nowrap=nowrap) if usecoeffs2 is None else usecoeffs2: #[[1<<i for i in range(nbits2)]]:
        if sum(coeffs2) > sum(coeffs): continue
        valid2 = {x: set() for x in range(modn)}
        for p in itertools.product([0,1], repeat=nbits2): valid2[bits_to_int(p, coeffs2)%modn].add(p)
        minterms = {
          (do_mod_n(x), do_mod_n(y), do_mod_n(z)) for args in itertools.product([0,1], repeat=nbits1+nbits2+outbits)
          for x, y, z in ((bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3)),)
          if do_mul(x, y, z)
        }
        #allvset = itertools.product(*(q for x, y, z in minterms for q in (sorted(valid[x]), sorted(valid2[y]), sorted(valid3[z]))))
        #for vset in (next(allvset),): #allvset: 
        #  valset = [vset[i*3]+vset[i*3+1]+vset[i*3+2] for i in range(len(minterms))]
        #  mterms = [(bits_to_int(vset[i*3], None), bits_to_int(vset[i*3+1], None), bits_to_int(vset[i*3+2], None)) for i in range(len(minterms))]
        mtermsets = {frozenset({q[0]+q[1]+q[2] for q in itertools.product(valid[x], valid2[y], valid3[z])}) for x, y, z in minterms}
        mtermgroups = {}
        for i, g in enumerate(mtermsets):
          for x in g: mtermgroups[x] = i
        print(coeffs, coeffs2, coeffs3, modn, eqval, cover, cover3, mtermgroups)
        #non_minterm_combs, remove_nminterms = find_quadratic_non_minterms(lambda *args: handle_dont_care(disambiguate_int(args[:nbits1], coeffs), disambiguate_int(args[nbits1:nbits1+nbits2], coeffs2), do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], None))), nbits1+nbits2+outbits)
        #print(non_minterm_combs, len(remove_nminterms))
        #print([fraction_free_rank_matrix(func_to_quadratic_matrix(lambda *args: handle_dont_care(disambiguate_int(args[:nbits1], coeffs), disambiguate_int(args[nbits1:nbits1+nbits2], coeffs2), do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], None))), nbits1+nbits2+outbits, usemaxterms)) for usemaxterms in (False, True)])
        direct = solve_grouped_ideal_qubo_cutting_plane(
          nbits1+nbits2+outbits, mtermgroups
        )
        ret = [(direct, [])] if direct is not None else [do_get_qubo_unenc_solve(lambda *args: None if do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3)) else False, nbits1+nbits2+outbits, greedy=False, mtermgroups=mtermgroups, maxslack=2)]
        #ret = [iqp_ideal_qubo_encoding_allsubs(lambda *args: None if do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3)) else False, nbits1+nbits2+outbits, nsubs=nsubs, mtermgroups=mtermgroups)]
        #ret = ilp_ideal_qubo_encoding(lambda *args: handle_dont_care(args, valset, do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3))), nbits1+nbits2+outbits, [[]], nomin=True)
        if ret != [None]:
          valset, mterms = [], []
          for x in mtermgroups:
            if sum(c*d for c, d in zip(x + tuple(x[i]*x[j] for i in range(len(x)) for j in range(i+1, len(x))) + (1,), ret[0][0])) == 0:
              valset.append(x)
              mterms.append((bits_to_int(x[:nbits1], None), bits_to_int(x[nbits1:nbits1+nbits2], None), bits_to_int(x[nbits1+nbits2:], None)))
          break
        #else: continue
        #break
      else: continue
      break
    else: continue
    break
  if ret == [None]: return None
  #if check_submodularity(lambda *args: not handle_dont_care(args, valset, do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3))), nbits1+nbits2+outbits):
  #  assert False, (nbits1, nbits2, coeffs, coeffs2, coeffs)
  #print(num_func_to_formula(nary_func_to_num(lambda *args: not handle_dont_care(args, valset, do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3))), nbits1+nbits2+outbits), nbits1+nbits2+outbits))
  #print(num_func_to_formula(nary_func_to_num(lambda *args: not handle_dont_care(args, valset, do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3))), nbits1+nbits2+outbits), nbits1+nbits2+outbits, to_cnf=True))
  #ret = ilp_ideal_qubo_encoding(lambda *args: handle_dont_care(args, valset, do_mul(bits_to_int(args[:nbits1], coeffs), bits_to_int(args[nbits1:nbits1+nbits2], coeffs2), bits_to_int(args[nbits1+nbits2:], coeffs3))), nbits1+nbits2+outbits, [[]])
  #ret = (ret, [])
  ret = [[ret[0][0]], ret[0][1]]
  mterms = []
  for x in mtermgroups:
    if any(sum(c*d for c, d in zip(x + tuple(x[i]*x[j] for i in range(len(x)) for j in range(i+1, len(x))) +
                                   tuple(x[i]*s[j] for i in range(len(x)) for j in range(len(ret[1]))) + s + tuple(s[i]*s[j] for i in range(len(ret[1])) for j in range(i+1, len(ret[1]))) + (1,), ret[0][0])) == 0
           for s in itertools.product((0, 1), repeat=len(ret[1]))): #if all(get_nary_func(z, nbits1+nbits2+outbits)(*x)==k for k, z in zip(s, ret[1])) or not any(get_nary_func(z, nbits1+nbits2+outbits)(*x) for z in ret[1])
      mterms.append((bits_to_int(x[:nbits1], None), bits_to_int(x[nbits1:nbits1+nbits2], None), bits_to_int(x[nbits1+nbits2:], None)))
  if eqval is None:
    minterms = [{(bits_to_int(y[:nbits1], None), bits_to_int(y[nbits1:nbits1+nbits2], None), bits_to_int(y[nbits1+nbits2:], None)) for y in itertools.product((0,1), repeat=nbits1+nbits2+outbits) if get_nary_func(x, nbits1+nbits2+outbits)(*y)} for x in ret[1]]
  else:
    minterms = [{(bits_to_int(y[:nbits1], None), bits_to_int(y[nbits1:nbits1+nbits2], None)) for y in itertools.product((0,1), repeat=nbits1+nbits2+outbits) if get_nary_func(x, nbits1+nbits2+outbits)(*y)} for x in ret[1]]
  soldict = get_qubo_ilp_mul_mod_n_eq_k_sols()
  soldict[(modn, -1 if eqval is None else eqval, square)] = (nbits1, nbits2, tuple(coeffs), tuple(coeffs2), tuple(coeffs3), tuple(mterms), list(ret[0][0]), minterms)
  print((modn, eqval, square), soldict[(modn, -1 if eqval is None else eqval, square)])
  from .modular_cache import DEFAULT_MODULAR_CACHE, save_modular_cache
  save_modular_cache(DEFAULT_MODULAR_CACHE, soldict)
  return (nbits1, nbits2, coeffs, coeffs2, coeffs3, mterms, list(ret[0][0]), minterms)
def get_qubo_ilp_mul_mod_n_eq_k(modn, eqval=None, square=False):
  soldict = get_qubo_ilp_mul_mod_n_eq_k_sols()
  lookup_target = -1 if eqval is None else eqval % modn
  unit = 1
  if not square and eqval is not None and lookup_target != 0:
    from .modular_qubo import canonical_modular_target
    lookup_target, unit = canonical_modular_target(modn, lookup_target)
  cached = soldict.get((modn, lookup_target, square))
  if cached is None:
    # Non-prime-power leaves are derived objects, not catalog atoms.  Compose
    # them solver-free from the prime-power catalog before considering any
    # direct ILP synthesis.  ``lookup_target`` is the canonical gcd class;
    # the existing unit retargeting below remains valid for the composite.
    from .modular_cache import (
      compose_crt_cache_entry,
      is_prime_power_modulus,
    )
    if not is_prime_power_modulus(modn):
      try:
        cached = compose_crt_cache_entry(
          soldict, modn, target=lookup_target, square=square,
        )
      except (KeyError, ValueError) as error:
        raise ValueError(
          f"cannot CRT-compose modulus {modn}: {error}; search the missing "
          "prime-power component, not the composite modulus"
        ) from error
  if cached is not None:
    if unit == 1:
      return cached
    # Retarget the canonical gcd-class certificate without duplicating it in
    # the cache. Coordinate order is preserved, so Q and raw witnesses remain
    # unchanged; only the semantic weights of the right operand are scaled.
    scaled_right = tuple(
      (unit * int(weight)) % modn or modn for weight in cached[3]
    )
    return (
      cached[0], cached[1], cached[2], scaled_right,
      cached[4], cached[5], cached[6], cached[7],
    )
  direct = _direct_power_of_two_modular_entry(modn, eqval, square)
  if direct is not None:
    return direct
  nbits = (modn-1).bit_length()
  while True:
    #res = do_get_qubo_ilp_mul_mod_n_eq_k(nbits, 0 if square else nbits, modn=modn, eqval=eqval, square=square)
    #if not res is None: return res
    res = do_get_qubo_ilp_mul_mod_n_eq_k(nbits, 0 if square else nbits, modn=modn, eqval=eqval, square=square, nowrap=False)
    if not res is None: return res    
    #res = do_get_qubo_ilp_mul_mod_n_eq_k(nbits, 0 if square else nbits, modn=modn, eqval=eqval, square=square, nsubs=1)
    #if not res is None: return res
    nbits += 1


@lru_cache(maxsize=None)
def _modular_leaf_override(modulus, target, cache_path):
  """Return one retargeted certificate from an explicit leaf catalog."""
  if cache_path is None:
    return None
  import math
  from .modular_cache import load_modular_cache
  normalized = 0 if target % modulus == 0 else math.gcd(modulus, target % modulus)
  entry = load_modular_cache(cache_path, missing_ok=False).get(
    (modulus, normalized, False)
  )
  if entry is None or target % modulus == 0:
    return entry
  unit = (target % modulus)//normalized
  if unit == 1:
    return entry
  scaled_right = tuple(
    (unit * int(weight)) % modulus or modulus for weight in entry[3]
  )
  return (
    entry[0], entry[1], entry[2], scaled_right,
    entry[4], entry[5], entry[6], entry[7],
  )


def mul_mod_n_eq_k_qubo(
    p, q, n, k, bqm, const, submap, subidx, outbits=None, lagrangian=1,
    encoding=None,
):
  import math #we assume coeffs are for p and q coeffs are coeffs*pow(k, -1, n)
  if (n & (n-1)) == 0: p, q = p[:n-1], q[:n-1] #simplify powers of 2
  enc = encoding or get_qubo_ilp_mul_mod_n_eq_k(
    n, k if k is None or k == 0 else math.gcd(n, k), square=len(q) == 0
  )
  #print(enc)
  assert len(p) == enc[0] and len(q) == enc[1]
  def bits_to_int(x):
    return sum((1<<i)*x for i,x in enumerate(x))
  res = [] if not k is None else outbits if isinstance(outbits, list) else var_to_bits('r', (n-1).bit_length() if outbits is None else outbits)
  res = [x[0] for x in res]
  bqm, const, submap, subidx = ilp_to_bqm(bqm, const, submap, subidx, {i: v for i, v in enumerate(p+q+res)}, [x*lagrangian for x in enc[6]],
    [lambda vs, x=x: 1 if ((bits_to_int(vs[:len(p)]), bits_to_int(vs[len(p):])) if not k is None else (bits_to_int(vs[:len(p)]), bits_to_int(vs[len(p):len(p)+len(q)]), bits_to_int(vs[len(p)+len(q):]))) in x else 0 for x in enc[7]])
  return res, bqm, const, submap, subidx
def test_mul_mod_n_eq_k_qubo(n, k, square=False):
  import math
  pbits, qbits, coeffs, coeffs2, coeffs3, mterms, _, _ = get_qubo_ilp_mul_mod_n_eq_k(n, k if k is None or k==0 else math.gcd(n, k), square=square)
  p, q = var_to_bits('p', pbits), var_to_bits('q', qbits)
  p, q = [x[0] for x in p], [x[0] for x in q]
  bqm, const = {}, 0
  submap, subidx = {}, 0
  kmul = 1 if k is None or k==0 else k//math.gcd(n, k) #must rebase k if starting from other than 0, 1 e.g. p^e where e>=2
  while math.gcd(n, kmul) != 1: kmul += n//kmul
  res, bqm, const, submap, subidx = mul_mod_n_eq_k_qubo(p, q, n, k, bqm, const, submap, subidx, outbits=len(coeffs3) if len(coeffs3)!=0 else None)
  covered = set()
  for praw in range(1<<pbits):
    for qraw in range(1<<qbits):
      for rraw in range(1<<len(res)):
        pval, qval = num_limit_to_num(praw, coeffs)%n, num_limit_to_num(qraw, [x*kmul for x in coeffs2])%n
        rval = k if not k is None else num_limit_to_num(rraw, coeffs3)%n
        if square: qval = pval
        if (praw, qraw, rraw) in mterms and pval*qval % n == rval: covered.add((pval, qval, rval)) #dont care if either greater than or equal to n
        if pval*qval % n == rval: print(n, k, kmul, praw, qraw, rraw, pval, qval, rval, coeffs, coeffs2, coeffs3, mterms)
        check_bqm({**load_num(p, praw), **load_num(q, qraw), **load_num(res, rraw)}, bqm, const, submap, iseq=(praw, qraw, rraw) in mterms and pval*qval % n == rval)
  if square:
    assert covered == {(x, x, y) for x in range(n) for y in range(n) if x*x%n==y}, (covered, {(x, x, y) for x in range(n) for y in range(n) if x*x%n==y})
  else:
    assert covered == {(x, y, k) for x in range(n) for y in range(n) if x*y%n==k}, covered
#get_qubo_ilp_mul_mod_n_eq_k(2, 2, ((1<<2)-1)**2+1, None, square=False)
#get_qubo_ilp_mul_mod_n_eq_k(3, 3, ((1<<3)-1)**2+1, None, square=False, usecoeffs=[[1,2,4]], usecoeffs2=[[1,2,4]])
#get_qubo_ilp_mul_mod_n_eq_k(4, 0, ((1<<4)-1)**2+1, None, square=True)
#get_qubo_ilp_mul_mod_n_eq_k(6, 6, 25, 5, square=False, usecoeffs=[[1,1,2,5,5,10]], usecoeffs2=[[1,1,2,5,5,10]])
#get_qubo_ilp_mul_mod_n_eq_k(6, 6, 27, 9, square=False, usecoeffs=[[1,1,3,3,9,9]], usecoeffs2=[[1,1,3,3,9,9]])
#get_qubo_ilp_mul_mod_n_eq_k(6, 6, 49, 1, square=False, usecoeffs=[[1,2,3,7,14,21]])
#get_qubo_ilp_mul_mod_n_eq_k(8, 8, 81, 1, square=False, usecoeffs=[[1,1,3,3,9,9,27,27]], usecoeffs2=[[1,1,3,3,9,9,27,27]])
#for n in (15, 29, 31): #(2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 53, 59, 61, 64):
  #for i in range(0, n): test_mul_mod_n_eq_k_qubo(n, i, square=False)
  #test_mul_mod_n_eq_k_qubo(n, None, True)
#assert False
def get_ineq_booleq(f, n):
  import itertools
  def LowerSet(X):
    return {{u for u in X if all(ui <= xi for ui, xi in zip(u, x))} for x in X}
  def MaxSet(X):
    return {u for u in X if not any(all(xi > ui for xi, ui in zip(u, x)) for x in X)}
  def LearnUp(x):
    for i in range(n):
      if not x[i]:
        newx = x[:i] + (1,) + x[i+1:]
        if not f(*newx): x = newx
  AllMinterms = list(itertools.product((0,1), repeat=n))
  def LearnUnknownLowerSet(L):
    Lh, Uh = set(), set()
    while len(Lh) + len(Uh) != 1<<n:
      x = min((x for x in AllMinterms - Lh - Uh), key=lambda z: sum(z))
      if not f(*x): Lh |= LearnUp(x)
      else: Uh.add(x)
    return Lh, Uh
  Gs, Bs = [x for x in itertools.product((0,1), repeat=n) if f(*x)], [x for x in itertools.product((0,1), repeat=n) if not f(*x)]
  C = {B: 0 for B in Bs}
  for s in itertools.product((0,1), repeat=n):
    L = max(LowerSet({s ^ B for B in Bs}), key=lambda x: len(x))
    Ss = LearnUnknownLowerSet(L)[0]
    for V in Ss: C[{si ^ vi for si, vi in zip(s, V)}] += 1
  S = set()
  for V in {V: C[V] for V in C if C[V]>0}:
    v = functools.reduce(lambda x, y: {xi&yi for xi, yi in zip(x, y)}, (v for v in MaxSet(V)))
    if C[V] == 1<<len(v): S.add(V)
  return S
def get_crt_recovery_mpliers(n):
  import functools, operator
  prod = functools.reduce(operator.mul, n, 1)
  v = []
  for n_i in n:
    p = prod // n_i
    v.append(pow(p, -1, n_i) * p % prod)
  return v


@lru_cache(maxsize=None)
def _cached_square_crt_moduli():
  """Return the largest cached square modulus for each prime-power family.

  Distinct prime powers are pairwise coprime, so they are directly usable as
  CRT factors.  Smaller powers are dominated for coverage and composite
  multi-prime entries can conflict with more than one family.  Deriving this
  list from the verified cache lets future modular-square discoveries become
  available without another hard-coded edit.
  """
  from sympy import factorint

  largest = {}
  for (modulus, target, square), entry in (
      get_qubo_ilp_mul_mod_n_eq_k_sols().items()
  ):
    if not square or target != -1 or len(entry[7]) > 2:
      continue
    factors = factorint(modulus)
    if len(factors) != 1:
      continue
    prime = next(iter(factors))
    if modulus > largest.get(prime, 0):
      largest[prime] = modulus
  return tuple(sorted(largest.values()))


def get_crt_factoring_qubo_sqr(
    p, q, mulsquare=False, simplecrt=False, verbose=False,
):
  import functools, operator, math
  from sympy import prevprime, nextprime
  if p > q:
    p, q = q, p
  n = p * q
  sqrprimes = list(_cached_square_crt_moduli())
  if not sqrprimes:
    raise RuntimeError("the modular-square cache has no CRT-compatible entries")
  #Jacobi symbol of fixing a number e.g. 1 *may* be quadratic residue, not guaranteed as n is composite!
  num1, num2 = var_to_bits('p', (p-1).bit_length()), var_to_bits('q', (q-1).bit_length())
  num1, num2 = [x[0] for x in num1], [x[0] for x in num2]
  bqm, const = {}, 0
  submap, subidx = {}, 0
  #p*p % N==x so we do p*p==y
  maxp = functools.reduce(operator.mul, sqrprimes)
  def bits_to_int(x):
    return sum(x<<i for i,x in enumerate(x))
  def sqr_qubo(numsub, numlimit, xsub, bqm, const, submap, subidx, lbl=""):
    #p * p == x
    if simplecrt: #needs approx n=ln N/ln ln N primes
      primes, prod, mxp = [], 1, 1
      while prod < numlimit * numlimit:
        mxp = nextprime(mxp)
        primes.append(mxp)
        prod *= mxp
    elif numlimit*numlimit <= maxp:
      primes, prod = [], 1
      while prod < numlimit*numlimit:
        remaining = [x for x in sqrprimes if x not in primes]
        if not remaining:
          raise RuntimeError("cached square moduli do not cover the range")
        required = (numlimit*numlimit+prod-1) // prod
        chosen = min(
          (x for x in remaining if x >= required),
          default=max(remaining),
        )
        primes.append(chosen)
        prod *= chosen
    else: #log(N)//k k-bit pieces, and grade school is O(n^2/2) so log(N)//k*k^2/2=log(n)k/2.  Karatsuba is O(n^log2(3)=n^1.585) or log(n)k^0.585/2 both favoring small k
      primes, prod, mxp = [], 1, math.isqrt(maxp)
      while prod < numlimit*numlimit:
        if (numlimit*numlimit+prod-1) // prod < mxp: mxp = nextprime((numlimit*numlimit+prod-1) // prod)
        else: mxp = prevprime(mxp)
        primes.append(mxp)
        prod *= mxp
    if verbose:
      print(primes)
    for p in primes:
      if p in sqrprimes or p in [2, 3, 5]:
        _, _, numcoeffs, _, outcoeffs, mterms, _, _ = get_qubo_ilp_mul_mod_n_eq_k(p, None, square=True)
        mtermset = {(num_limit_to_num(x[0], numcoeffs)%p, num_limit_to_num(x[2], outcoeffs)%p): (x[0], x[2]) for x in mterms}
        numlimmap = get_num_limit_map(numcoeffs, p)
        r, _, bqm, const, submap, subidx = mod_n_qubo(numsub, p, numcoeffs, bqm, const, submap, subidx, lbl=f'r_{lbl}', extradata=xsub,
          limitfunc=lambda vs,ns,es,p=p,mtermset=mtermset,numlimmap=numlimmap: next(mtermset.get((z, bits_to_int(es)%p), (numlimmap[z], 0))[0] for z in (bits_to_int(vs)%p,)), blocksize=32)
        outlimmap = get_num_limit_map(outcoeffs, p)
        rout, _, bqm, const, submap, subidx = mod_n_qubo(xsub, p, outcoeffs, bqm, const, submap, subidx, lbl=f'x_{lbl}', extradata=numsub,
          limitfunc=lambda vs,ns,es,p=p,mtermset=mtermset,outlimmap=outlimmap: next(mtermset.get((bits_to_int(es)%p, z), (0, outlimmap[z]))[1] for z in (bits_to_int(vs)%p,)), blocksize=32)
        #(p % n)(p % n) % n == x % n
        _, bqm, const, submap, subidx = mul_mod_n_eq_k_qubo(r, [], p, None, bqm, const, submap, subidx, outbits=[[x] for x in rout], lagrangian=1)
      else:
        numcoeffs = [1<<i for i in range((p-1).bit_length()-1)] + [p-(1<<((p-1).bit_length()-1))]
        r, _, bqm, const, submap, subidx = mod_n_qubo(numsub, p, numcoeffs, bqm, const, submap, subidx, lbl=f'r_{lbl}')
        rsub = [[[(CONSTP, 1, x)]] for x in r]
        rsub = limit_var(rsub, numcoeffs)
        rout = var_to_bits(f'o_{lbl}{p}_', ((p-1)*(p-1)).bit_length())
        rout = [x[0] for x in rout]
        if simplecrt:
          routsub, routnegsub, bqm, const, submap, subidx = generic_mul_qubo(rsub, rsub, bqm, const, submap, subidx, delayprop=True)
        else:
          routsub, routnegsub = [[[(CONSTP, 1, x)]] for x in rout], []
          outcoeffs = [1<<i for i in range(((p-1)*(p-1)).bit_length()-1)] + [1+(p-1)*(p-1)-(1<<(((p-1)*(p-1)).bit_length()-1))]
          routsub = limit_var(routsub, outcoeffs)
          for i, xi in enumerate(rout):
            submap[xi] = (rsub, NARYFUNC, lambda vs, i=i, outcoeffs=outcoeffs: (num_to_num_limit_pow2(square(bits_to_int(vs)), outcoeffs) >> i) & 1)
          bqm, const, submap, subidx = sqr_qubo(rsub, p-1, routsub, bqm, const, submap, subidx, lbl=f'{lbl}{p}_')
        #res, _, bqm, const, submap, subidx = qubo_column_addsub(add_cols(xsub, [[[(CONST, int(x))]] if x else [] for x in integer_to_bits(((p-1)*(p-1)+p-1)//p*p)]), add_cols(routsub, []), bqm, const, submap, subidx, target=None, delayprop=False)
        #_, _, bqm, const, submap, subidx = mod_n_qubo(res, p, [], bqm, const, submap, subidx, target=0, lbl=f'g_{lbl}')
        _, _, bqm, const, submap, subidx = mod_n_qubo(add_cols(xsub, routnegsub), p, [], bqm, const, submap, subidx, pnegsub=routsub, target=0, lbl=f'g_{lbl}')
    return bqm, const, submap, subidx

  x1, x2 = var_to_bits('x1_', ((p-1)*(p-1)).bit_length()), var_to_bits('x2_', ((q-1)*(q-1)).bit_length())
  x1, x2 = [x[0] for x in x1], [x[0] for x in x2]
  square = lambda x: x*x

  num1sub = [[[(CONSTP, 1, x)]] for x in num1]
  numcoeffs1 = [1<<i for i in range((p-1).bit_length()-1)] + [p-(1<<((p-1).bit_length()-1))]
  num1sub = limit_var(num1sub, numcoeffs1)
  num2sub = [[[(CONSTP, 1, x)]] for x in num2]
  numcoeffs2 = [1<<i for i in range((q-1).bit_length()-1)] + [q-(1<<((q-1).bit_length()-1))]
  num2sub = limit_var(num2sub, numcoeffs2)

  if mulsquare:
    x1sub, x1negsub, bqm, const, submap, subidx = generic_mul_qubo(num1sub, num1sub, bqm, const, submap, subidx, delayprop=True)
    x2sub, x2negsub, bqm, const, submap, subidx = generic_mul_qubo(num2sub, num2sub, bqm, const, submap, subidx, delayprop=True)
    x1sub, x2sub = add_cols(x1sub, x2negsub), add_cols(x2sub, x1negsub)
  else:
    x1sub = [[[(CONSTP, 1, x)]] for x in x1]
    outcoeffs1 = [1<<i for i in range(((p-1)*(p-1)).bit_length()-1)] + [1+(p-1)*(p-1)-(1<<(((p-1)*(p-1)).bit_length()-1))]
    x1sub = limit_var(x1sub, outcoeffs1)
    for i, xi in enumerate(x1):
      submap[xi] = (num1sub, NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(square(bits_to_int(vs)), outcoeffs1) >> i) & 1)

    x2sub = [[[(CONSTP, 1, x)]] for x in x2]
    outcoeffs2 = [1<<i for i in range(((q-1)*(q-1)).bit_length()-1)] + [1+(q-1)*(q-1)-(1<<(((q-1)*(q-1)).bit_length()-1))]
    x2sub = limit_var(x2sub, outcoeffs2)
    for i, xi in enumerate(x2):
      submap[xi] = (num2sub, NARYFUNC, lambda vs, i=i: (num_to_num_limit_pow2(square(bits_to_int(vs)), outcoeffs2) >> i) & 1)
    bqm, const, submap, subidx = sqr_qubo(num1sub, p-1, x1sub, bqm, const, submap, subidx, lbl='x1_')
    bqm, const, submap, subidx = sqr_qubo(num2sub, q-1, x2sub, bqm, const, submap, subidx, lbl='x2_')

  #_, _, bqm, const, submap, subidx = qubo_column_addsub(add_cols(x2sub, []), add_cols(x1sub, []), bqm, const, submap, subidx, target=integer_to_bits(n), delayprop=False)
  #xsub = add_cols(x1sub, [[[(CONST, int(x))]] if x else [] for x in integer_to_bits(((q-1)*(q-1)+n-1)//n*n)])
  #xsub, _, bqm, const, submap, subidx = qubo_column_addsub(xsub, add_cols(x2sub, []), bqm, const, submap, subidx, target=None, delayprop=False)
  #xsub = add_cols(xsub, [[[(x[0], -x[1], *x[2:]) for x in z] for z in y] for y in x2sub])
  #_, _, bqm, const, submap, subidx = mod_n_qubo(xsub, n, [1<<i for i in range(len(xsub))], bqm, const, submap, subidx, target=0, lbl=f'cmp_')
  _, _, bqm, const, submap, subidx = mod_n_qubo(x1sub, n, [], bqm, const, submap, subidx, pnegsub=x2sub, target=0, lbl=f'cmp_', neqaddsub=True)
  #x1sub+qn-x2sub=kn or x1sub-x2sub == kn-qn==(k-q)n and k!=q
  #finally k!=x2bound ensures num1!=num2, x1!=x2 which could only be useful on a multiple of the prime, but not in this construct would need to solve non-trivial N % p == N % q == 0

  return num1, num2, numcoeffs1, numcoeffs2, bqm, const, submap, subidx
def _add_crt_modular_constraints(
    primes, num1, num2, k, coeffs1, coeffs2, bqm, const, submap, subidx,
    *, verbose=False, fallback_blocksize=4, lbl="", factor_ports=False,
    leaf_cache_path=None,
):
  """Add complete residue-reduction and fixed-product blocks for CRT moduli."""
  import math

  def bits_to_int(values):
    return sum(value << bit for bit, value in enumerate(values))

  if verbose:
    print(primes, k, get_crt_recovery_mpliers([x[0] for x in primes]))
  previous1, previous2 = list(num1), list(num2)
  for leaf_index, prime in enumerate(primes):
    modulus = prime[0]
    residue_target = k % modulus
    leaf_num1, leaf_num2 = list(num1), list(num2)
    if factor_ports and leaf_index:
      leaf_num1, leaf_num2 = [], []
      for side, originals, previous, destination in (
          ("p", num1, previous1, leaf_num1),
          ("q", num2, previous2, leaf_num2),
      ):
        for bit, (original, prior) in enumerate(zip(originals, previous)):
          port = f"fp_{side}_{bit}_{leaf_index}_{modulus}"
          destination.append(port)
          # (prior-port)^2 is an exact equality wire with coefficient two.
          add_bqm(bqm, (prior, prior), 1)
          add_bqm(bqm, (port, port), 1)
          add_bqm(bqm, (prior, port), -2)
          submap[port] = (
            {0: original}, NARYFUNC, lambda values: values[0]
          )
      previous1, previous2 = leaf_num1, leaf_num2
    num1sub = limit_var(
      [[[(CONSTP, 1, variable)]] for variable in leaf_num1], coeffs1
    )
    num2sub = limit_var(
      [[[(CONSTP, 1, variable)]] for variable in leaf_num2], coeffs2
    )
    compact = _modular_leaf_override(
      modulus, residue_target, leaf_cache_path
    )
    if compact is None and _compact_modular_auxiliary_count(modulus, k) is not None:
      normalized_target = (
        0 if residue_target == 0 else math.gcd(modulus, residue_target)
      )
      candidate = get_qubo_ilp_mul_mod_n_eq_k(
        modulus, normalized_target, square=False
      )
      if len(leaf_num1) >= candidate[0] and len(leaf_num2) >= candidate[1]:
        compact = candidate
    if compact is not None:
      _, _, newcoeffs1, newcoeffs2, _, mterms, _, _ = compact
      kmul = (
        1 if residue_target == 0
        else residue_target//math.gcd(modulus, residue_target)
      )
      while math.gcd(modulus, kmul) != 1:
        kmul += modulus//kmul
      newcoeffs2 = [coefficient*kmul % modulus
                    for coefficient in newcoeffs2]
      if verbose:
        print(
          modulus, residue_target, kmul, newcoeffs1, newcoeffs2
        )
      mtermset = {
        (
          num_limit_to_num(row[0], newcoeffs1) % modulus,
          num_limit_to_num(row[1], newcoeffs2) % modulus,
        ): (row[0], row[1])
        for row in mterms
      }
      numlimmap1 = get_num_limit_map(newcoeffs1, modulus)
      r1, _, bqm, const, submap, subidx = mod_n_qubo(
        num1sub, modulus, newcoeffs1, bqm, const, submap, subidx,
        lbl=f'p_{lbl}', extradata=num2sub,
        limitfunc=lambda vs,ns,es,modulus=modulus,mtermset=mtermset,numlimmap1=numlimmap1: next(
          mtermset.get(
            (value, bits_to_int(es) % modulus), (numlimmap1[value], 0)
          )[0]
          for value in (bits_to_int(vs) % modulus,)
        ),
        blocksize=1,
      )
      numlimmap2 = get_num_limit_map(newcoeffs2, modulus)
      r2, _, bqm, const, submap, subidx = mod_n_qubo(
        num2sub, modulus, newcoeffs2, bqm, const, submap, subidx,
        lbl=f'q_{lbl}', extradata=num1sub,
        limitfunc=lambda vs,ns,es,modulus=modulus,mtermset=mtermset,numlimmap2=numlimmap2: next(
          mtermset.get(
            (bits_to_int(es) % modulus, value), (0, numlimmap2[value])
          )[1]
          for value in (bits_to_int(vs) % modulus,)
        ),
        blocksize=1,
      )
    else:
      residue_bits = (modulus-1).bit_length()
      newcoeffs1 = (
        [1 << bit for bit in range(residue_bits-1)]
        + [modulus-(1 << (residue_bits-1))]
      )
      newcoeffs2 = list(newcoeffs1)
      if len(leaf_num1) > residue_bits:
        r1, _, bqm, const, submap, subidx = mod_n_qubo(
          num1sub, modulus, newcoeffs1, bqm, const, submap, subidx,
          lbl=f'p_{lbl}', blocksize=fallback_blocksize,
        )
      else:
        r1, newcoeffs1 = leaf_num1, coeffs1
      if len(leaf_num2) > residue_bits:
        r2, _, bqm, const, submap, subidx = mod_n_qubo(
          num2sub, modulus, newcoeffs2, bqm, const, submap, subidx,
          lbl=f'q_{lbl}', blocksize=fallback_blocksize,
        )
      else:
        r2, newcoeffs2 = leaf_num2, coeffs2
    if prime[1] is not None:
      # Recursive CRT blocks are reserved for a future implementation.
      continue
    if compact is not None:
      _, bqm, const, submap, subidx = mul_mod_n_eq_k_qubo(
        r1, r2, modulus, residue_target,
        bqm, const, submap, subidx, lagrangian=1, encoding=compact,
      )
    else:
      r1sub = limit_var(
        [[[(CONSTP, 1, variable)]] for variable in r1], newcoeffs1
      )
      r2sub = limit_var(
        [[[(CONSTP, 1, variable)]] for variable in r2], newcoeffs2
      )
      columns, _, bqm, const, submap, subidx = gradeschool_mul_qubo(
        r1sub, r2sub, bqm, const, submap, subidx, delayprop=True
      )
      _, _, bqm, const, submap, subidx = mod_n_qubo(
        columns, modulus, [], bqm, const, submap, subidx,
        target=residue_target, lbl=f'g_{lbl}',
        blocksize=fallback_blocksize,
      )
  return bqm, const, submap, subidx


@lru_cache(maxsize=None)
def get_crt_modulus_cost(
    pbits, qbits, modulus, residue_target, fallback_blocksize=4,
    leaf_cache_path=None,
):
  """Measure one complete CRT block before shared-input substitutions.

  The primary cost is the number of constructed auxiliary variables.  Inputs
  are excluded because all selected moduli share the same factor bits.
  Secondary structural metrics are returned for reporting and future
  tie-break experiments, but coefficient size is deliberately not part of
  discovery or covering selection.
  """
  if pbits < 1 or qbits < 1:
    raise ValueError("factor widths must be positive")
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  residue_target %= modulus
  num1 = [variable[0] for variable in var_to_bits("p", pbits)]
  num2 = [variable[0] for variable in var_to_bits("q", qbits)]
  bqm, const, submap, subidx = _add_crt_modular_constraints(
    [(modulus, None)],
    num1,
    num2,
    residue_target,
    [1 << bit for bit in range(pbits)],
    [1 << bit for bit in range(qbits)],
    {},
    0,
    {},
    0,
    fallback_blocksize=fallback_blocksize,
    leaf_cache_path=leaf_cache_path,
  )
  metrics = get_qubo_metrics(bqm, num1+num2)
  return {
    **metrics,
    "constant": const,
    "substitution_index": subidx,
  }


def get_crt_factoring_qubo(
    p, q, verbose=False, fallback_blocksize=4, factor_ports=False,
    maximum_abs_coefficient=None, leaf_cache_path=None,
):
  n = p * q
  max_verify = ((1<<p.bit_length())-1)*((1<<q.bit_length())-1)+1 #n
  primes = [
    (modulus, None)
    for modulus in get_covering_primes(
      max_verify,
      target=n,
      factor_bits=(p.bit_length(), q.bit_length()),
      fallback_blocksize=fallback_blocksize,
      maximum_abs_coefficient=maximum_abs_coefficient,
      leaf_cache_path=leaf_cache_path,
    )
  ] #cover max_p*max_q rather than n, or aliasing can occur
  if verbose:
    print(primes)
  #alternatively we could place a var_limit on p and q centered around isqrt(n)+1
  num1, num2 = var_to_bits('p', p.bit_length()), var_to_bits('q', q.bit_length())
  num1, num2 = [x[0] for x in num1], [x[0] for x in num2]
  bqm, const = {}, 0
  submap, subidx = {}, 0
  def bits_to_int(x):
    return sum(x<<i for i,x in enumerate(x))
  def mul_mod_n_eq_k_qubo_large(primes, num1, num2, k, coeffs1, coeffs2, bqm, const, submap, subidx, lbl=""): #pq % n - k == 0
    return _add_crt_modular_constraints(
      primes, num1, num2, k, coeffs1, coeffs2,
      bqm, const, submap, subidx,
      verbose=verbose, fallback_blocksize=fallback_blocksize, lbl=lbl,
      factor_ports=factor_ports,
      leaf_cache_path=leaf_cache_path,
    )
    import math
    if verbose:
      print(primes, k, get_crt_recovery_mpliers([x[0] for x in primes]))
    for prime in primes:
      modulus = prime[0]
      residue_target = k % modulus
      num1sub = [[[(CONSTP, 1, x)]] for x in num1]
      num1sub = limit_var(num1sub, coeffs1)
      num2sub = [[[(CONSTP, 1, x)]] for x in num2]
      num2sub = limit_var(num2sub, coeffs2)
      compact = None
      if _compact_modular_auxiliary_count(modulus, k) is not None:
        normalized_target = (
          0 if residue_target == 0 else math.gcd(modulus, residue_target)
        )
        candidate = get_qubo_ilp_mul_mod_n_eq_k(
          modulus, normalized_target, square=False
        )
        if len(num1) >= candidate[0] and len(num2) >= candidate[1]:
          compact = candidate
      if compact is not None:
        _, _, newcoeffs1, newcoeffs2, _, mterms, _, _ = compact
        kmul = (
          1 if residue_target == 0
          else residue_target//math.gcd(modulus, residue_target)
        )
        while math.gcd(modulus, kmul) != 1:
          kmul += modulus//kmul
        newcoeffs2 = [x*kmul % modulus for x in newcoeffs2]
        if verbose:
          print(modulus, residue_target, kmul, newcoeffs1, newcoeffs2)
        mtermset = {
          (
            num_limit_to_num(x[0], newcoeffs1) % modulus,
            num_limit_to_num(x[1], newcoeffs2) % modulus,
          ): (x[0], x[1])
          for x in mterms
        }
        numlimmap1 = get_num_limit_map(newcoeffs1, modulus)
        r1, _, bqm, const, submap, subidx = mod_n_qubo(
          num1sub, modulus, newcoeffs1, bqm, const, submap, subidx,
          lbl=f'p_{lbl}', extradata=num2sub,
          limitfunc=lambda vs,ns,es,modulus=modulus,mtermset=mtermset,numlimmap1=numlimmap1: next(
            mtermset.get(
              (z, bits_to_int(es) % modulus), (numlimmap1[z], 0)
            )[0]
            for z in (bits_to_int(vs) % modulus,)
          ),
          blocksize=1,
        )
        numlimmap2 = get_num_limit_map(newcoeffs2, modulus)
        r2, _, bqm, const, submap, subidx = mod_n_qubo(
          num2sub, modulus, newcoeffs2, bqm, const, submap, subidx,
          lbl=f'q_{lbl}', extradata=num1sub,
          limitfunc=lambda vs,ns,es,modulus=modulus,mtermset=mtermset,numlimmap2=numlimmap2: next(
            mtermset.get(
              (bits_to_int(es) % modulus, z), (0, numlimmap2[z])
            )[1]
            for z in (bits_to_int(vs) % modulus,)
          ),
          blocksize=1,
        )
      else:
        residue_bits = (modulus-1).bit_length()
        newcoeffs1 = (
          [1<<i for i in range(residue_bits-1)]
          + [modulus-(1<<(residue_bits-1))]
        )
        newcoeffs2 = list(newcoeffs1)
        if len(num1) > residue_bits:
          r1, _, bqm, const, submap, subidx = mod_n_qubo(
            num1sub, modulus, newcoeffs1, bqm, const, submap, subidx,
            lbl=f'p_{lbl}', blocksize=fallback_blocksize,
          )
        else:
          r1, newcoeffs1 = num1, coeffs1
        if len(num2) > residue_bits:
          r2, _, bqm, const, submap, subidx = mod_n_qubo(
            num2sub, modulus, newcoeffs2, bqm, const, submap, subidx,
            lbl=f'q_{lbl}', blocksize=fallback_blocksize,
          )
        else:
          r2, newcoeffs2 = num2, coeffs2
      if prime[1] is None:
        if compact is not None:
          _, bqm, const, submap, subidx = mul_mod_n_eq_k_qubo(
            r1, r2, modulus, residue_target,
            bqm, const, submap, subidx, lagrangian=1,
          )
        else:
          r1sub = [[[(CONSTP, 1, x)]] for x in r1]
          r2sub = [[[(CONSTP, 1, x)]] for x in r2]
          r1sub, r2sub = limit_var(r1sub, newcoeffs1), limit_var(r2sub, newcoeffs2)
          columns, _, bqm, const, submap, subidx = gradeschool_mul_qubo(r1sub, r2sub, bqm, const, submap, subidx, delayprop=True)
          _, _, bqm, const, submap, subidx = mod_n_qubo(
            columns, modulus, [], bqm, const, submap, subidx,
            target=residue_target, lbl=f'g_{lbl}',
            blocksize=fallback_blocksize,
          )
      else:
        #a*a%mi-a*a//N*N%mi)%mi==(b*b%mi-b*b//N*N%mi)%mi
        #pq % N == k % N === (p%N)(q%N)%N==k%N === (p%N)(q%N)%N%p==k%N%p===(p%N)(q%N)%N%p==k%N%p===((p%N)(q%N)-Nr)%p==k%N%p
        #(p%N)(q%N)-N*r+k==0 so can introduce r and compute (p%N)(q%N)%p-((N%p)*r)%p-k%p==0
        #for all m_i such prod(m_i)>=N if pq % m_i==N % m_i => pq == N but not bidirectional
        #aliasing will occur if not covering the maximum of pq rather than N for prime coverage!!!
        #N=14; [(x,y,not all(x*y%p==N%p for p in (3, 5)) or (x*y%N==0)) for x in range(7) for y in range(7)]
        #(x%N)(y%N)%N%p==k%N%p
        #N,k=14,8; [(x,y,not all((x%N)*(y%N)%p==k%p for p in (3, 5)) or (x*y%N==k)) for x in range(7) for y in range(7)]
        #pq == N, pq % N = 0, pq % m == N % m, (p % m)(q % m) % m == N % m
        pass #bqm, const, submap, subidx = mul_mod_n_eq_k_qubo_large(prime[1], r1, r2, prime[0], k % prime[0], newcoeffs, bqm, const, submap, subidx, lbl=f'{lbl}{prime[0]}_')
    return bqm, const, submap, subidx
  #primes = [(x, None) for x in (2, 3, 5, 7, 11, 13)]
  bqm, const, submap, subidx = mul_mod_n_eq_k_qubo_large(primes, num1, num2, n, [1<<i for i in range(len(num1))], [1<<i for i in range(len(num2))], bqm, const, submap, subidx) #always start without limits on p, q  
  provable_relations = get_low_bits_p_q(n)
  provable_relations[num1[-1]] = True
  provable_relations[num2[-1]] = True
  def apply_to_bqm(bqm, const, relations):
    newbqm = {}
    for key in bqm:
      value = bqm[key]
      while not key is None and (key[0] in provable_relations or key[1] in provable_relations):
        r1 = provable_relations[key[0]] if key[0] in provable_relations else None
        r2 = provable_relations[key[1]] if key[0] != key[1] and key[1] in provable_relations else None
        if r1 is None: pass
        elif isinstance(r1, tuple):
          if key[0] == key[1]:
            key = (r1[1], r1[1])
            if r1[0]: const += value; value = -value #(1-p)(1-p)=1-p
          else:
            key = (r1[1], key[1])
            if r1[0]:
              if r2 is None: add_bqm(newbqm, (key[1], key[1]), value); value = -value #(1-p)q
              elif isinstance(r2, tuple):
                if r2[0]: const += value; add_bqm(newbqm, (r2[1], r2[1]), -value); value = -value #(1-p)(1-q)=1-p-q+pq=1-q-p(1-q)
                else: add_bqm(newbqm, (r2[1], r2[1]), value); value = -value
              elif r2:
                const += value; value = -value
              else: key = None
              if not r2 is None and verbose: print(r1, r2, key, value)
        elif r1:
          if key[0] == key[1]: key = None; const += value
          else: key = (key[1], key[1])
        else: key = None
        if r2 is None: pass
        elif isinstance(r2, tuple):
          if key[0] == key[1]:
            key = (r2[1], r2[1])
            if r2[0]: const += value; value = -value
          else:
            key = (key[0], r2[1])
            if r2[0]: add_bqm(newbqm, (key[0], key[0]), value); value = -value
        elif r2:
          if key[0] == key[1]: key = None; const += value
          else: key = (key[0], key[0])
        else: key = None
      if not key is None: add_bqm(newbqm, key, value)
    return newbqm, const
  if verbose:
    print(provable_relations)
  bqm, const = apply_to_bqm(bqm, const, provable_relations)
  if maximum_abs_coefficient is not None:
    assembled_maximum = max((abs(value) for value in bqm.values()), default=0)
    if assembled_maximum > maximum_abs_coefficient:
      raise RuntimeError(
        "assembled CRT QUBO exceeds maximum_abs_coefficient: "
        f"{assembled_maximum} > {maximum_abs_coefficient}"
      )
  #for n in range(1025,1035,2): print(n, get_low_bits_p_q(n))
  #N%8==1 p0=q0=1, q1=p1, q2=p2
  #N%8==3 p0=q0=1, q1=~p1, q2=p2, q3=p3, q4=p4
  #N%8==5 p0=q0=1, q1=p1, q2=~p2, q3=p3
  #N%8==7 p0=q0=1, q1=~p1, q1=~p2
  return num1, num2, provable_relations, bqm, const, submap, subidx
def bqm_to_dwave(bqm, const, usehybrid=True, lbl='QUBO Test'):
  import dwavelic #export DWAVE_API_TOKEN=<token> #pip install dwave-system dwave-hybrid
  from dwave.system import DWaveSampler, EmbeddingComposite, FixedEmbeddingComposite
  from dwave.preprocessing import ScaleComposite
  from dwave.embedding.chain_strength import uniform_torque_compensation, scaled
  from dwave.embedding.chain_breaks import MinimizeEnergy, majority_vote
  import minorminer, dimod, hybrid
  from functools import partial
  adv_sampler = DWaveSampler(solver=dict(topology__type="pegasus"), token=dwavelic.get_dwave_lic())
  dwavebqm = dimod.binary.as_bqm(bqm, 'BINARY')
  if usehybrid:
    iteration = hybrid.RacingBranches(
      hybrid.InterruptableTabuSampler(tenure=20),
      hybrid.InterruptableSimulatedAnnealingProblemSampler(),
      #hybrid.EnergyImpactDecomposer(size=50)
      #| hybrid.QPUSubproblemAutoEmbeddingSampler(qpu_sampler=adv_sampler, sampling_params={'label': lbl})
      #| hybrid.SplatComposer()
    ) | hybrid.ArgMin()
    workflow = hybrid.LoopUntilNoImprovement(iteration, convergence=1000, terminate=lambda x: round(x)+const<=0)
    #init_state = hybrid.State.from_problem(dwavebqm)
    #final_state = workflow.run(init_state).result()
    sampleset = hybrid.HybridSampler(workflow).sample(dwavebqm)
  else:
    embedding = minorminer.find_embedding(
      dimod.to_networkx_graph(dwavebqm), adv_sampler.to_networkx_graph())
    physqbit = len(set.union(*(set(embedding[x]) for x in embedding)))
    max_chain_length = max(len(chain) for chain in embedding.values())
    chain_strength = 2*max(abs(bqm[x]) for x in bqm) #value between [1, 2*max(bqm)] after scaling!
    #chain_strength = partial(uniform_torque_compensation, prefactor=2)
    print(physqbit, chain_strength, max_chain_length, adv_sampler.properties["extended_j_range"], adv_sampler.properties["h_range"]) #extended_j_range [-2.0, 1.0] h_range [-4.0, 4.0]
    composite = FixedEmbeddingComposite(
                ScaleComposite(adv_sampler),
                embedding=embedding)
    composite = EmbeddingComposite(ScaleComposite(adv_sampler))
    sampleset = composite.sample(
                dwavebqm,
                quadratic_range=adv_sampler.properties["extended_j_range"],
                bias_range=adv_sampler.properties["h_range"],
                #chain_strength=chain_strength,
                num_reads=100,
                chain_break_fraction=True,
                return_embedding=True,
                auto_scale=False,
                label=lbl,
            )
    print(sampleset.info)
  sol = sampleset.first.sample
  print("dwave", sol, sampleset.first.energy, const)
  return sol
def solve_crt(a, n):
  import functools, operator
  return sum(ai*mi for ai, mi in zip(a, get_crt_recovery_mpliers(n))) % functools.reduce(operator.mul, n)
def test_mul_qubo(p, q, delayprop=False, basecase=15):
  num1, num2 = var_to_bits('p', p.bit_length()), var_to_bits('q', q.bit_length())
  num1, num2 = [x[0] for x in num1], [x[0] for x in num2]
  bqm, const = {}, 0
  submap, subidx = {}, 0
  num1sub = [[[(CONSTP, 1, x)]] for x in num1]
  numcoeffs1 = [1<<i for i in range(p.bit_length()-1)] + [1+p-(1<<(p.bit_length()-1))]
  num1sub = limit_var(num1sub, numcoeffs1)
  num2sub = [[[(CONSTP, 1, x)]] for x in num2]
  numcoeffs2 = [1<<i for i in range(q.bit_length()-1)] + [1+q-(1<<(q.bit_length()-1))]
  num2sub = limit_var(num2sub, numcoeffs2)
  columns, subcols, bqm, const, submap, subidx = generic_mul_qubo(num1sub, num2sub, bqm, const, submap, subidx, delayprop=delayprop, basecase=basecase)
  if delayprop:
    columns, _, bqm, const, submap, subidx = qubo_column_addsub(columns, subcols, bqm, const, submap, subidx, delayprop=False)
  def bits_to_int(x):
    return sum(x<<i for i,x in enumerate(x))
  for i, xi in enumerate(columns):
    if xi[0][0][0] == CONSTP:
      submap[xi[0][0][2]] = (num1sub+num2sub, NARYFUNC, lambda vs, i=i: ((bits_to_int(vs[:len(num1sub)]) * bits_to_int(vs[len(num1sub):])) >> i) & 1)
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  if len(Q)!=0: print(p, q, subidx, len(Q), np.max(np.abs(Q)), np.max(np.abs(h_qubo)), const, basecase)
  return
  for pv in range(p):
    for qv in range(q):
      print(pv, qv, numcoeffs1, numcoeffs2)
      check_bqm({**load_num(num1, num_to_num_limit_pow2(pv, numcoeffs1)), **load_num(num2, num_to_num_limit_pow2(qv, numcoeffs2))}, bqm, const, submap)
if __name__ == '__main__':
    test_mul_qubo(0xFFFFFFFF, 0xFFFFFFFF, delayprop=True, basecase=128)
    for basecase in range(3, 40):
      test_mul_qubo(0xFFFFFFFF, 0xFFFFFFFF, delayprop=False, basecase=basecase)
    for p in range(1,20):
      for q in range(1,20):
        test_mul_qubo(p, q, delayprop=False, basecase=3)
def test_crt_factoring_qubo_sqr(p, q, mulsquare=False, simplecrt=False):
  import itertools
  ps, qs, coeffs1, coeffs2, bqm, const, submap, subidx = get_crt_factoring_qubo_sqr(p, q, mulsquare=mulsquare, simplecrt=simplecrt)
  n = p * q
  qv = (p+q)//2
  pv = q-qv
  assert pv!=qv and pv*pv%n==qv*qv%n
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  print(p.bit_length(), q.bit_length(), pv, qv, subidx, len(Q), np.max(np.abs(Q)), np.max(np.abs(h_qubo)), const)
  check_bqm({**load_num(ps, num_to_num_limit_pow2(pv, coeffs1)), **load_num(qs, num_to_num_limit_pow2(qv, coeffs2))}, bqm, const, submap)
  print(pv, qv); assert False
  for pv in range(p):
    for qv in range(q):
      check_bqm({**load_num(ps, num_to_num_limit_pow2(pv, coeffs1)), **load_num(qs, num_to_num_limit_pow2(qv, coeffs2))}, bqm, const, submap, iseq=pv!=qv and pv*pv%n==qv*qv%n)
  #totient(n)//2==(p-1)(q-1)//2 quadratic residues
  """
  for i in range(1, n):
    print(list(sorted(solve_crt([i0, i1], [p, q]) for i0, i1 in itertools.product((i, -i), repeat=2))))
    pv, qv = list(sorted(solve_crt([i0, i1], [p, q]) for i0, i1 in itertools.product((i, -i), repeat=2)))[:2]
    assert pv!=qv and pv*pv%n==qv*qv%n
    if pv >= p or qv >= q: continue
    print(p, q, pv, qv)
    check_bqm({**load_num(ps, num_to_num_limit_pow2(pv, coeffs1)), **load_num(qs, num_to_num_limit_pow2(qv, coeffs2))}, bqm, const, submap)
  """
#test_crt_factoring_qubo_sqr(17, 19, mulsquare=True)
#test_crt_factoring_qubo_sqr(23, 29, mulsquare=True)
#test_crt_factoring_qubo_sqr(151, 163, mulsquare=True)
#test_crt_factoring_qubo_sqr(997, 1009, mulsquare=True)
#test_crt_factoring_qubo_sqr(22303, 32653, mulsquare=True, simplecrt=False)
#test_crt_factoring_qubo_sqr(313783919, 469900919, mulsquare=True, simplecrt=False)
#test_crt_factoring_qubo_sqr(37975227936943673922808872755445627854565536638199, 40094690950920881030683735292761468389214899724061, mulsquare=False, simplecrt=True)
if __name__ == '__main__':
    test_crt_factoring_qubo_sqr(5846418214406154678836553182979162384198610505601062333, 6122421090493547576937037317561418841225758554253106999, simplecrt=True)
#test_crt_factoring_qubo_sqr(33372027594978156556226010605355114227940760344767554666784520987023841729210037080257448673296881877565718986258036932062711, 64135289477071580278790190170577389084825014742943447208116859632024532344630238623598752668347708737661925585694639798853367, simplecrt=True)
#test_crt_factoring_qubo_sqr(12700258948530715238021169312033271661464477103734159723131609048118638681837449109560289431198056368842368504910299904576978739804366977318142532575809813, 7033130243049392581280347422600874723892863576408854053922325452474638495359177270125339657764592024176285977764986431537401551694842242999977557022055523, simplecrt=True)
#test_crt_factoring_qubo_sqr(162966748215726362749583803450665667606296608867270676725793861727598679057293600571918957701678467098164681628551829270461376549203819012911782772340155953558156449077883260620329083393668468839096711860065082533711741720216319372042068741852571707366969257267691319318769529490371246663129729334967813935507, 163004656291621400758779430384304803257386288313746242976196140043417742387620751401367105191355639734854446702425987839088497478899654669159696490624560100201335489814719402480245749463672727446088576227993022242137496554350334816769925785059163550266883028501684098757319774255562015263340681059252381344013, simplecrt=True)
if __name__ == '__main__':
    test_crt_factoring_qubo_sqr(17507292244668541997618867731450557759347214554024693430147136512194936267695535354257586045518031071073700319957942248629869124784396205463031708422373299163122455923336121508864295790445695413853274317492195698058307458502851871821925620156509859819456590146722136966249979306722834557092828612993144768198938556187041658600792937218046350375018166059337023432524283346338709873382686825619331981094866855425275816713180369788752871422522517880226894790378966648918712988318008949515398654626421715050845607679310920914872926492626651664141547640085394052153055527802969707690568837611729534126932990885263122758579, 31236903296665716968467763451296995325740907885201223223608262627173572019553910589905356785340518073308468995389016856532921906628505529773327532207611223379922369934969690142885031664585569557929554819883343008222009725056761108494442834152619864959933521341560921750770284922099589728134471668955276564635834361758109527132571230119324595985416762176798103407423886084405520296314728955225989483441579957359486107318741334328161990210796602142609180669992145077260315334015475684967663324860451140556617672068762586700174780364641927350763638475556645365988522332298279647221533192471801923031296216710309611944641, simplecrt=True)
#from sympy import randprime; randprime(1<<511, 1<<512)
def test_crt_factoring_qubo(p, q):
  ps, qs, provable_relations, bqm, const, submap, subidx = get_crt_factoring_qubo(p, q)
  pbits, qbits = p.bit_length(), q.bit_length()
  from qubo_ising import get_Q_from_BQM
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  print(len(Q))
  check_bqm({**load_num(ps, p), **load_num(qs, q)}, bqm, const, submap)
  #for pval in range(1<<pbits):
  #  for qval in range(1<<qbits):
  #    check_bqm({**load_num(ps, pval), **load_num(qs, qval)}, bqm, const, submap, iseq=pval*qval == p*q)
  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  print([(x, bqm[x]) for x in bqm if abs(bqm[x])>=64])
  print(len(ps), len(qs), subidx, len(Q), np.max(np.abs(Q)), np.max(np.abs(h_qubo)), const)
  Q = Q + np.diag(h_qubo)
  revmap = {Qvarmap[k]: k for k in Qvarmap}
  #sol = qubo_to_gurobi(Q, const=const)
  sol = bqm_to_dwave(bqm, const, usehybrid=True)
  #sol = bqm_to_dwave(bqm, const, usehybrid=False)

  provsol = {x: (1-sol[provable_relations[x][1]] if provable_relations[x][0] else sol[provable_relations[x][1]])
    if isinstance(provable_relations[x], tuple) else int(provable_relations[x]) for x in provable_relations}
  sol.update(provsol)
  #print(sol)
  #sol = {x: sol[Qvarmap[x]] for x in Qvarmap}
  #sat, sol = do_qbsolvq(bqm, const=const)
  prec, qrec = sum(int(sol[x] if x in sol else 0)<<i for i, x in enumerate(ps)), sum(int(sol[x] if x in sol else 0)<<i for i, x in enumerate(qs))
  print(prec, qrec)

#[factor_chinese_remainder_theorem(i) for i in range(4, 15)]; assert False
#assert all([test_mod2rmin1(r) for r in range(1, 6)])
#test_crt_factoring_qubo(17, 19)
#test_crt_factoring_qubo(151, 163)
if __name__ == '__main__':
    test_crt_factoring_qubo(997, 1009)
#test_crt_factoring_qubo(32653, 22303)
#test_crt_factoring_qubo(469900919, 313783919) #(7*11*13*17*19*23*25*27*29*31*37*41*64).bit_length()==59
def get_rsa_prime_pair(n): from sympy import randprime; return (randprime(1<<(n-1), 1<<n), randprime(1<<(n-1), 1<<n))
def get_efficient_factoring_qubo(
    p, q, method="karatsuba", basecase=18, blocksize=1,
):
  """Compatibility entry point for the side-effect-free product builder."""
  return get_multiplication_factoring_qubo(
    p*q, p.bit_length(), q.bit_length(),
    method=method, basecase=basecase, blocksize=blocksize,
  )


def _legacy_get_efficient_factoring_qubo(p, q):
  n = p * q
  num1, num2 = var_to_bits('p', p.bit_length()), var_to_bits('q', q.bit_length())
  num1, num2 = [x[0] for x in num1], [x[0] for x in num2]
  provable_relations = {} #get_low_bits_p_q(n)
  num1sub, num2sub = [[provable_relation_subst(x, provable_relations)] for x in num1], [[provable_relation_subst(x, provable_relations)] for x in num2]
  nbits = integer_to_bits(n)
  bqm, const = {}, 0
  submap = {}, subidx
  use_karatsuba = True
  if use_karatsuba:
    columns, subcols, bqm, const, submap, subidx = generic_mul_qubo(num1sub, num2sub, bqm, const, submap, subidx, delayprop=False)
  else:
    columns, subcols, bqm, const, submap, subidx = gradeschool_mul_qubo(num1sub, num2sub, bqm, const, submap, subidx, delayprop=True)
  _, _, bqm, const, submap, subidx = qubo_column_addsub(columns, subcols, bqm, const, submap, subidx, target=nbits, delayprop=False)
  #chkcolumns, _, bqm, const, submap, subidx = qubo_column_addsub(columns, subcols, bqm, const, submap, subidx, delayprop=False)
  #for qc in range(1<<q.bit_length()):
  #  for pc in range(1<<p.bit_length()):
  #    checkvals = get_check_bqm(pc, p.bit_length(), qc, q.bit_length(), bqm, const, submap)
  #    assert [check_sum([x for y in col for x in y], checkvals) for col in chkcolumns] == [int(x) for x in integer_to_bits(pc*qc, len(chkcolumns))], (pc, qc, [check_sum([x for y in col for x in y], checkvals) for col in chkcolumns], [int(x) for x in integer_to_bits(pc*qc, len(chkcolumns))])

  check_bqm(p, p.bit_length(), q, q.bit_length(), bqm, const, submap)

  from qubo_ising import get_Q_from_BQM, qubo_sol_tobitstring
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  Q = Q + np.diag(h_qubo)
  bqm_to_qubo_file(bqm, Qvarmap, "QuboTests/factoring-" + str(n) + ".qubo",
                   [f"p*q=={n} where p is {p.bit_length()} bits and q is {q.bit_length()} bits",
                    "p, q Solution: " + str(p) + ", " + str(q), "MIN problem, Optimal Energy: " + str(-const),
                    f"p Values: {[(('1-' if provable_relations[x][0] else '') + str(provable_relations[x][1]) if isinstance(provable_relations[x], tuple) else provable_relations[x]) if x in provable_relations else 'x['+str(Qvarmap[x])+']' for x in num1]}",
                    f"q Values: {[(('1-' if provable_relations[x][0] else '') + str(provable_relations[x][1]) if isinstance(provable_relations[x], tuple) else provable_relations[x]) if x in provable_relations else 'x['+str(Qvarmap[x])+']' for x in num2]}"])
  revmap = {Qvarmap[k]: k for k in Qvarmap}
  solmapq = get_check_bqm(p, p.bit_length(), q, q.bit_length(), bqm, const, submap)
  solution = np.array([solmapq[revmap[i]] for i in range(len(Q))], dtype=Q.dtype)

  with open("QuboTests/factoring-" + str(n) + ".sol", 'w') as f:
    f.write(qubo_sol_tobitstring(solution))
  #return Q, const, Qvarmap
  print(len(num1), len(num2), subidx, len(Q), const)
  sol = qubo_to_gurobi(Q, const=const)
  sol = {x: sol[Qvarmap[x]] for x in Qvarmap}
  #sat, sol = do_qbsolvq(bqm, const=const)
  provsol = {x: (1-sol[provable_relations[x][1]] if provable_relations[x][0] else sol[provable_relations[x][1]])
    if isinstance(provable_relations[x], tuple) else int(provable_relations[x]) for x in provable_relations}
  sol.update(provsol)
  prec, qrec = sum(int(sol[x])<<i for i, x in enumerate(num1)), sum(int(sol[x])<<i for i, x in enumerate(num2))
  print(prec, qrec)
def get_montgomery_factoring_qubo(p, q, uniquediff=False, solve=False):
  """Build the Montgomery difference-of-squares factoring QUBO.

  Solving is opt-in so model generation can be tested and benchmarked without
  requiring Gurobi or mutating external state.
  """
  n = p * q
  if p < q: p, q = q, p
  if uniquediff:
    n1bits, n2bits = (n.bit_length()+1)//2, n.bit_length()//2
  else:
    n1bits, n2bits = n.bit_length()-1, n.bit_length()//2
  num1, num2 = var_to_bits('p', n1bits), var_to_bits('q', n2bits)
  num1, num2 = [x[0] for x in num1], [x[0] for x in num2]
  provable_relations = {num1[0]: (True, num2[0])} if uniquediff or True else {} #is one difference always odd, the other even for simple difference?
  num1sub, num2sub = [[provable_relation_subst(x, provable_relations)] for x in num1], [[provable_relation_subst(x, provable_relations)] for x in num2]
  #p != q is simple as using p+q-pq for each bit to get a bit vector that is 0 if p==q else 1
  #(p != q) != 0 and pmod != 0 is just a k-CNF clause
  bqm, const = {}, 0
  submap, subidx = {}, 0
  B, R, Np, R2 = toMontgomery(n)
  #max_ksat_to_qubo(num1, ) #p!=0
  #calculate p^2
  columns, subcols, bqm, const, submap, subidx = generic_mul_qubo(num1sub, num1sub, bqm, const, submap, subidx, delayprop=True)
  #calculate q^2
  qcolumns, qsubcols, bqm, const, submap, subidx = generic_mul_qubo(num2sub, num2sub, bqm, const, submap, subidx, delayprop=True)
  #assert len(columns) == B
  if uniquediff:
    pval, qval = (p+q)//2, (p-q)//2
    pmod = montgomeryREDC_mul_eff(pval, pval, B, R, n, Np)
    qmod = montgomeryREDC_mul_eff(qval, qval, B, R, n, Np)
    _, _, bqm, const, submap, subidx = qubo_column_addsub(add_cols(columns, qsubcols) + [[]], add_cols(qcolumns, subcols), bqm, const, submap, subidx, target=integer_to_bits(n), delayprop=False)
    cnfmap, satmap = None, None
  else:
    nbits = [[[(CONST, int(x))]] for x in integer_to_bits(n)]
    npbits = [[[(CONST, int(x))]] for x in integer_to_bits(Np)]
    pval, qval = (p+q)//2, (p-q)//2
    """
    for qval in range(1<<n2bits):
      qmod = montgomeryREDC_mul_eff(qval, qval, B, R, n, Np)
      for pval in range(qval+1, 1<<n1bits):
        #pmod = montgomeryREDC_mul_eff(pval, pval, B, R, n, Np)
        pmod = montgomeryREDC(pval * pval, B, R, n, Np)
        if pval != qval and pval != n-qval and pmod == qmod:
          import math
          if not math.gcd(pval-qval, n) in (0, 1) and not math.gcd(pval+qval, n) in (0, 1):
            print(pval, qval, pmod, qmod, math.gcd(pval-qval, n), math.gcd(pval+qval, n))
            break
          else:
            assert False, ("wrong", pval, qval, pmod, qmod, math.gcd(pval-qval, n), math.gcd(pval+qval, n))
      else: continue
      break
    else: assert False
    """
    #it seems for now resolution or onlycarry=False is needed here as ambiguity due to negations will occur if constraining based on following multiply
    columns, _, bqm, const, submap, subidx = qubo_column_addsub(add_cols(columns, qsubcols) + [[]], add_cols(qcolumns, subcols), bqm, const, submap, subidx, onlycarry=False, delayprop=False)
    #for qc in range(1<<n2bits):
    #  for pc in range(qc, 1<<n1bits):
    #    s = pc*pc-qc*qc
    #    checkvals = get_check_bqm(pc, n1bits, qc, n2bits, bqm, const, submap)
    #    assert [check_sum([x for y in col for x in y], checkvals) for col in columns] == [int(x) for x in integer_to_bits(s, len(columns))], (pc, qc, [check_sum([x for y in col for x in y], checkvals) for col in columns], [int(x) for x in integer_to_bits(s, len(columns))])
    #high bit is sign which must be 0 otherwise q < p
    col = [x for y in columns[-1] for x in y]
    col = consolidate_col(col) #col = mul_pq(col, [(CONST, 16)])
    bqm, const, submap, subidx = mul_for_bqm(bqm, const, submap, subidx, col, col)
    columns = columns[:-1]
    #calculate (((p^2)*Np)&(R-1))*N
    npcolumns, _, bqm, const, submap, subidx = gradeschool_mul_qubo(columns, npbits, bqm, const, submap, subidx, delayprop=True)
    npcolumns, _, bqm, const, submap, subidx = qubo_column_addsub(npcolumns[:B], [], bqm, const, submap, subidx, onlycarry=False, delayprop=False)
    npcolumns = npcolumns[:B]
    #for qc in range(1<<n2bits):
    #  for pc in range(qc, 1<<n1bits):
    #    if qc&1==pc&1: continue
    #    s = pc*pc-qc*qc
    #    s = (s*Np)&(R-1)
    #    checkvals = get_check_bqm(pc, n1bits, qc, n2bits, bqm, const, submap)
    #    assert [check_sum([x for y in col for x in y], checkvals) for col in npcolumns] == [int(x) for x in integer_to_bits(s, len(npcolumns))], (pc, qc, [check_sum([x for y in col for x in y], checkvals) for col in npcolumns], [int(x) for x in integer_to_bits(s, len(npcolumns))])
    npcolumns, _, bqm, const, submap, subidx = gradeschool_mul_qubo(npcolumns, nbits, bqm, const, submap, subidx, delayprop=True)
    # Add T=p^2-q^2 to mN.  Constraining the complete sum to N*R
    # simultaneously proves divisibility by R and the Montgomery result N;
    # the former ``onlycarry`` path discarded the low columns and produced a
    # false model.
    npcolumns = add_cols(npcolumns, columns)
    #for i, col in enumerate(npcolumns[:B]): #shift right requires that we still guarantee each column sum is either 0 or 1, in fact only 0 per REDC
    #  col = [x for y in col for x in y]
    #  col = consolidate_col(col)
    #  bqm, const, submap, subidx = mul_for_bqm(bqm, const, submap, subidx, col, col) # consolidate_col(col + [(CONST, -1)]))
    #assert len(npcolumns[B:]) == B
    #columnsmin, _, bqm, const, submap, subidx = qubo_column_addsub(npcolumns[B:], nbits, bqm, const, submap, subidx, onlycarry=False, delayprop=True)
    #npcolumns, _, bqm, const, submap, subidx = gradeschool_mul_qubo(npcolumns[B:], columnsmin, bqm, const, submap, subidx, delayprop=True)
    
    _, _, bqm, const, submap, subidx = qubo_column_addsub(npcolumns, [], bqm, const, submap, subidx, target=integer_to_bits(n<<B), delayprop=False)

    #npcolumns, _, bqm, const, submap, subidx = qubo_column_addsub(npcolumns[B:], [], bqm, const, submap, subidx, delayprop=False)
    #for qc in range(1<<n2bits):
    #  for pc in range(qc+1, 1<<n1bits):
    #    if qc&1==pc&1: continue
    #    s = pc*pc-qc*qc
    #    s = (((s*Np)&(R-1))*n+s)>>B
    #    if s == n: print(pc, qc); check_bqm(pc, n1bits, qc, n2bits, bqm, const, submap)
    #    #if s == n: print(pc, qc)
    #    #checkvals = get_check_bqm(pc, n1bits, qc, n2bits, bqm, const, submap)
    #    #assert [check_sum([x for y in col for x in y], checkvals) for col in npcolumns] == [int(x) for x in integer_to_bits(s, len(npcolumns))], (pc, qc, [check_sum([x for y in col for x in y], checkvals) for col in npcolumns], [int(x) for x in integer_to_bits(s, len(npcolumns))])

    #check_bqm(pval, n1bits, qval, n2bits, bqm, const, submap)
    cnfmap, satmap = None, None
    """
    p_neq_q = any_(binary_apply(xor, [[x] for x in num2] + [False]*(n1bits-n2bits), [[x] for x in num1]))
    n_min_q, _, bqm, const, submap, subidx = qubo_column_addsub(nbits, num2sub, bqm, const, submap, subidx, onlycarry=False, delayprop=False) 
    p_neq_n_min_q = any_(binary_apply(xor, [[x[0][0][2]] for x in n_min_q], [[x] for x in num1] + [False]*(len(n_min_q)-n1bits)))
    assert len(npcolumns) == n.bit_length()
    eqzero = all_(binary_apply(equal_, integer_to_bits(0, l=n.bit_length()), [[x[0][0][2]] for x in npcolumns]))
    eqn = all_(binary_apply(equal_, integer_to_bits(n), [[x[0][0][2]] for x in npcolumns]))
    cnf, varmap, cnfmap, formmaps = wff_to_cnf(and_(and_(p_neq_q, p_neq_n_min_q), or_(eqzero, eqn)))
    #print(do_pycryptosat(cnf))
    print(reduce_sat(cnf))
    #solved_vars, elimvars, cnfred = reduce_sat(cnf)
    #cnf, varmap, formmaps = renumber_sat(cnfred, varmap, formmaps)
    #cnf, varmap = {frozenset([-x-1 if (qval&(1<<x)) != 0 else x+1 for x in range(n1bits)]) for x in num1}, {i+1: num1[i] for i in range(n1bits)}  
    satbqm, satconst, varmap, satmap = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False)
    #print(satbqm, satconst, satmap, cnfmap)
    for x in satbqm: add_bqm(bqm, x, satbqm[x]*1)
    const += satconst*1

    #p_gt_q - cnfmap[-1][1][1], or_(eqzero, eqn) - cnfmap[-1][1][2]
    #print(bqm[(cnfmap[-1][1][1], cnfmap[-1][1][1])], bqm[(cnfmap[-1][1][2], cnfmap[-1][1][2])])
    #add_bqm(bqm, (cnfmap[-1][1][1], cnfmap[-1][1][1]), -n); const += n
    #add_bqm(bqm, (cnfmap[-1][1][2], cnfmap[-1][1][2]), -n); const += n

    for qc in range(1<<n2bits):
      qm = montgomeryREDC_mul_eff(qc, qc, B, R, n, Np)
      for pc in range(qc+1, 1<<n1bits):
        pm = montgomeryREDC_mul_eff(pc, pc, B, R, n, Np)
        if pc != qc and pc != n-qc and pm == qm:
          print(pc, qc)
          check_bqm(pc, n1bits, qc, n2bits, bqm, const, submap, cnfmap, satmap)

    check_bqm(pval, n1bits, qval, n2bits, bqm, const, submap, cnfmap, satmap)
    """
  if not solve:
    return num1, num2, provable_relations, bqm, const, submap, subidx

  from qubo_ising import get_Q_from_BQM
  import numpy as np
  Q, h_qubo, Qvarmap = get_Q_from_BQM(bqm)
  Q = Q + np.diag(h_qubo)
  #return Q, const, Qvarmap
  print(len(Q), const, subidx)
  #return Q, const, Qvarmap
  #m = ((T & (R-1)) * Np) & (R-1)
  #t = (T + m * N) >> B
  #return montgomeryBound(t, N) #t - N if t >= N else t
  #pmod != 0 and p != q and pmod == qmod
  #sat, sol = do_qbsolvq(bqm, const)
  sol = qubo_to_gurobi(Q, const=None)
  sol = {x: sol[Qvarmap[x]] for x in Qvarmap}

  provsol = {x: (1-sol[provable_relations[x][1]] if provable_relations[x][0] else sol[provable_relations[x][1]])
    if isinstance(provable_relations[x], tuple) else int(provable_relations[x]) for x in provable_relations}
  sol.update(provsol)
  prec = sum(int(sol[x])<<i for i, x in enumerate(num1))
  qrec = sum(int(sol[x])<<i for i, x in enumerate(num2))
  checkvals = get_check_bqm(prec, n1bits, qrec, n2bits, bqm, const, submap, cnfmap, satmap)
  for x in sol:
    if sol[x] != checkvals[x]: print(x, sol[x], checkvals[x])

  import math
  print(prec, qrec, math.gcd(prec-qrec, n), math.gcd(prec+qrec, n))
def totalcarries(n): #unclear if there is a way to tighten this
  carries, cols = 0, [0 for _ in range(n+n)]
  for i in range(n):
    for j in range(n):
      cols[i+j] += 1
  allsubs = []
  for colidx, col in enumerate(cols):
    subs = col.bit_length()
    allsubs.append(subs)
    for i in range(1, subs):
      if colidx+i < len(cols): cols[colidx+i] += 1
    if subs > 1: carries += subs-1
  return carries, allsubs
#[totalcarries(n) for n in range(1,100)] approx equal to [int(1.825*math.log2(n)*n) for n in range(1,100)]
def split_fp32(x):
    x_fp16 = np.where(np.isnan(x), x, (x.view(np.uint32) & np.uint32(~0x1FFF)).view(np.float32)).astype(np.float16) # x.astype(np.float16)
    x_trunc = (x - x_fp16.astype(np.float32)).astype(np.float16)
    return x_fp16, x_trunc
#x=np.random.random(10).astype(np.float32)
#split_fp32(x), np.sum([z.astype(np.float32) for z in split_fp32(x)], axis=0)-x
#x*=np.finfo(np.float16).max
#split_fp32(x), np.sum([z.astype(np.float32) for z in split_fp32(x)], axis=0)-x
#get_efficient_factoring_qubo(11, 13)
#get_efficient_factoring_qubo(17, 19)
#get_efficient_factoring_qubo(23, 29)
#get_efficient_factoring_qubo(47, 53)
#get_efficient_factoring_qubo(229, 197)
#get_efficient_factoring_qubo(659, 571)
#get_efficient_factoring_qubo(22027, 31957)
#get_efficient_factoring_qubo(165437, 259379)
#get_efficient_factoring_qubo(847919304581, 921402892973)
#get_efficient_factoring_qubo(37975227936943673922808872755445627854565536638199, 40094690950920881030683735292761468389214899724061)
#get_efficient_factoring_qubo(64135289477071580278790190170577389084825014742943447208116859632024532344630238623598752668347708737661925585694639798853367,
#  33372027594978156556226010605355114227940760344767554666784520987023841729210037080257448673296881877565718986258036932062711)
#get_montgomery_factoring_qubo(17, 19)
#get_montgomery_factoring_qubo(29, 31)
#get_montgomery_factoring_qubo(229, 197)
#get_montgomery_factoring_qubo(659, 571) #best on Dwave are 376289 (94 qbits) #https://www.nature.com/articles/s41598-018-36058-z
#get_montgomery_factoring_qubo(1277, 1277) #1630729 https://www.frontiersin.org/articles/10.3389/fphy.2022.914578/full
#get_montgomery_factoring_qubo(22027, 31957)
#get_montgomery_factoring_qubo(165437, 259379)
#get_montgomery_factoring_qubo(847919304581, 921402892973)
#get_montgomery_factoring_qubo(37975227936943673922808872755445627854565536638199, 40094690950920881030683735292761468389214899724061)
