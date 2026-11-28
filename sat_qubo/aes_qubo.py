from functools import lru_cache

from .ksat_qubo import *

try:
  from Crypto.Cipher import AES
except ModuleNotFoundError as exc:
  AES = None
  AES_IMPORT_ERROR = exc
else:
  AES_IMPORT_ERROR = None

# AES basis-change matrices (affine<->XOR representation over GF(2^8))
A2X, X2A, X2S, S2X = [0x98, 0xF3, 0xF2, 0x48, 0x09, 0x81, 0xA9, 0xFF], [0x64, 0x78, 0x6E, 0x8C, 0x68, 0x29, 0xDE, 0x60], [0x58, 0x2D, 0x9E, 0x0B, 0xDC, 0x04, 0x03, 0x24], [0x8C, 0x79, 0x05, 0xEB, 0x12, 0x04, 0x51, 0x53]
# Frobenius-power-two standard/tower maps selected by the exact compiler
# search.  The inverse tables use the same ``newbasis_gf2_8`` column
# convention and make the construction available in both AES directions.
AES_FROBENIUS2_INPUT = [0x15, 0x74, 0x07, 0x9A, 0x35, 0x17, 0x48, 0xFF]
AES_FROBENIUS2_OUTPUT = [0x2A, 0x89, 0x77, 0x9F, 0xB7, 0xA6, 0xF3, 0xB6]
AES_FROBENIUS2_INPUT_INV = [0x8F, 0x3D, 0x88, 0x24, 0x3F, 0xD1, 0x84, 0x75]
AES_FROBENIUS2_OUTPUT_INV = [0xEF, 0xC7, 0xBE, 0x05, 0xA6, 0xCD, 0x98, 0x09]
AES_FROBENIUS_MAPS = (
  (A2X, X2S, X2A, S2X),
  (
    [0x70, 0x35, 0x89, 0x17, 0xF3, 0x48, 0x81, 0xFF],
    [0xED, 0xA1, 0x7F, 0x51, 0xDD, 0x3A, 0x49, 0xD3],
    [0xCF, 0x26, 0xDA, 0x7C, 0x22, 0x2B, 0x8A, 0xCD],
    [0x3E, 0xE6, 0x39, 0xB1, 0xA3, 0x85, 0x2F, 0x47],
  ),
  (
    AES_FROBENIUS2_INPUT, AES_FROBENIUS2_OUTPUT,
    AES_FROBENIUS2_INPUT_INV, AES_FROBENIUS2_OUTPUT_INV,
  ),
  (
    [0xF2, 0x90, 0x51, 0x18, 0x74, 0x9A, 0x17, 0xFF],
    [0xD2, 0x78, 0x6F, 0x15, 0xE4, 0xFA, 0x5F, 0x8E],
    [0x87, 0x2D, 0x7E, 0xC7, 0xD7, 0x9C, 0x93, 0xCA],
    [0x34, 0xFD, 0x1B, 0x39, 0x9F, 0xDA, 0x70, 0xF3],
  ),
  (
    [0x89, 0x3F, 0x2F, 0x84, 0x90, 0x18, 0x9A, 0xFF],
    [0xDC, 0x04, 0x03, 0x24, 0x58, 0x2D, 0x9E, 0x0B],
    [0x68, 0x29, 0xDE, 0x60, 0x64, 0x78, 0x6E, 0x8C],
    [0xC8, 0x97, 0x50, 0xBE, 0x21, 0x40, 0x15, 0x35],
  ),
  (
    [0x07, 0x53, 0x98, 0x71, 0x3F, 0x84, 0x18, 0xFF],
    [0xDD, 0x3A, 0x49, 0xD3, 0xED, 0xA1, 0x7F, 0x51],
    [0x22, 0x2B, 0x8A, 0xCD, 0xCF, 0x26, 0xDA, 0x7C],
    [0xE3, 0x6E, 0x93, 0x1B, 0x3A, 0x58, 0xF2, 0x74],
  ),
  (
    [0x51, 0x47, 0x70, 0xA9, 0x53, 0x71, 0x84, 0xFF],
    [0xB7, 0xA6, 0xF3, 0xB6, 0x2A, 0x89, 0x77, 0x9F],
    [0x3F, 0xD1, 0x84, 0x75, 0x8F, 0x3D, 0x88, 0x24],
    [0xFE, 0x7C, 0xEB, 0x50, 0x6A, 0xDC, 0x89, 0x90],
  ),
  (
    [0x2F, 0x09, 0x15, 0x81, 0x47, 0xA9, 0x71, 0xFF],
    [0xE4, 0xFA, 0x5F, 0x8E, 0xD2, 0x78, 0x6F, 0x15],
    [0xD7, 0x9C, 0x93, 0xCA, 0x87, 0x2D, 0x7E, 0xC7],
    [0x43, 0xDF, 0xB1, 0x93, 0xF9, 0xAD, 0x07, 0x3F],
  ),
)
# Optimized full-rank basis of the eight affine output equations for the
# existing (untwisted) tower.  The row masks address little-endian direct
# S-box outputs; pivots select the favorable even-parity orientation.
AES_SBOX_OUTPUT_BASIS = [
  (0x03, 0),
  (0x18, 4),
  (0x19, None),
  (0x20, None),
  (0x40, None),
  (0x50, None),
  (0x90, 4),
  (0xA4, None),
]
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
  return qubologicmarker(
    *qubo_formula_lib[MUL_GF2_2],
    x+y,
    [(MUL_GF2_2,j) for j in range(2)],
    [
      lambda a, b, c, d, j=j: mul_gf2_2_funcs(j, a, b, c, d)
      for j in range(2)
    ],
  )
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
  return qubologicmarker(
    *qubo_formula_lib[MODINV_GF2_4],
    x,
    [(MODINV_GF2_4,j) for j in range(4)],
    [
      lambda a, b, c, d, j=j: modinv_gf2_4_funcs(j, a, b, c, d)
      for j in range(4)
    ],
  )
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
def basis_source_masks(columns):
  masks = [0] * 8
  for input_index in range(8):
    column = columns[7 - input_index]
    for output_index in range(8):
      if column & (1 << output_index):
        masks[output_index] |= 1 << input_index
  return tuple(masks)
def aes_s_box_direct(n):
  n = modinv_gf2_8(newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in A2X]))
  n = binary_apply(xor, newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in X2S]), integer_to_bits(0x63, 8))
  return n
def aes_s_box_frobenius(n, power):
  input_columns, output_columns, _input_inverse, _output_inverse = (
    AES_FROBENIUS_MAPS[power]
  )
  n = modinv_gf2_8(newbasis_gf2_8(
    n, [integer_to_bits(x, 8) for x in input_columns]
  ))
  return binary_apply(
    xor,
    newbasis_gf2_8(
      n, [integer_to_bits(x, 8) for x in output_columns]
    ),
    integer_to_bits(0x63, 8),
  )
def aes_s_box_frobenius2(n):
  return aes_s_box_frobenius(n, 2)
def aes_s_box_output_basis(n):
  n = modinv_gf2_8(newbasis_gf2_8(
    n,
    [integer_to_bits(x, 8) for x in A2X],
  ))
  return affine_output_basis(
    n,
    basis_source_masks(X2S),
    tuple(bool(0x63 & (1 << index)) for index in range(8)),
    AES_SBOX_OUTPUT_BASIS,
  )

def _qubo_coefficients_for_variable_order(encoding, semantic_variables):
  """Serialize a sparse compiler QUBO in ``ilp_to_bqm`` coefficient order."""
  semantic_variables = tuple(semantic_variables)
  auxiliary_variables = tuple(encoding.auxiliary_variables)
  terms = {
    tuple(sorted((first, second))): int(coefficient)
    for first, second, coefficient in encoding.terms
  }

  def coefficient(first, second):
    return terms.get(tuple(sorted((first, second))), 0)

  coefficients = [
    coefficient(variable, variable)
    for variable in semantic_variables
  ]
  coefficients.extend(
    coefficient(semantic_variables[first], semantic_variables[second])
    for first in range(len(semantic_variables))
    for second in range(first + 1, len(semantic_variables))
  )
  coefficients.extend(
    coefficient(semantic, auxiliary)
    for auxiliary in auxiliary_variables
    for semantic in semantic_variables
  )
  coefficients.extend(
    coefficient(variable, variable)
    for variable in auxiliary_variables
  )
  coefficients.extend(
    coefficient(auxiliary_variables[first], auxiliary_variables[second])
    for first in range(len(auxiliary_variables))
    for second in range(first + 1, len(auxiliary_variables))
  )
  coefficients.append(int(encoding.constant))
  return tuple(coefficients)

def _byte_permutation_truth_tables(permutation):
  return tuple(
    sum(
      ((permutation[value] >> (7 - output_index)) & 1) << value
      for value in range(256)
    )
    for output_index in range(8)
  )

def _compiler_encoding_formula(encoding, inverse):
  """Translate an exact 8x8 compiler permutation into a legacy marker."""
  forward_semantic = tuple(encoding.semantic_variables)
  if len(forward_semantic) != 16:
    raise AssertionError("unexpected compiler byte-permutation dimensions")
  input_names = forward_semantic[:8]
  output_names = forward_semantic[8:]
  semantic = output_names + input_names if inverse else forward_semantic
  coefficients = _qubo_coefficients_for_variable_order(encoding, semantic)
  permutation = tuple(getattr(encoding, "semantic_permutation", ()))
  if not permutation:
    derived = []
    for source in range(256):
      input_bits = tuple(
        (source >> shift) & 1 for shift in reversed(range(8))
      )
      values = encoding.satisfying_assignment(input_bits)
      target = 0
      for name in output_names:
        target = (target << 1) | int(values[name])
      derived.append(target)
    permutation = tuple(derived)
  inverse_permutation = [0] * 256
  for source, target in enumerate(permutation):
    inverse_permutation[target] = source
  marker_permutation = (
    tuple(inverse_permutation) if inverse else permutation
  )
  output_tables = _byte_permutation_truth_tables(marker_permutation)

  # The QUBO auxiliaries are functions of the complete valid 16-bit
  # input/output trace.  Values on the other 65,280 semantic rows are
  # irrelevant because exactness keeps all of those rows above zero.
  auxiliary_tables = [0] * len(encoding.auxiliary_variables)
  for source in range(256):
    input_bits = tuple(
      (source >> shift) & 1 for shift in reversed(range(8))
    )
    values = encoding.satisfying_assignment(input_bits)
    target = permutation[source]
    trace_index = (
      (target << 8) | source if inverse else (source << 8) | target
    )
    trace_bit = 1 << trace_index
    for index, name in enumerate(encoding.auxiliary_variables):
      if values[name]:
        auxiliary_tables[index] |= trace_bit
  return (
    coefficients,
    tuple(auxiliary_tables),
    tuple((TRUTHTABLE, table) for table in output_tables),
    output_tables,
  )

@lru_cache(maxsize=2)
def _compiler_aes_sbox_formula(inverse=False):
  """Return the exact 85-auxiliary compiler S-box in legacy marker format."""
  from compiler.gf2_circuit_qubo import aes_sbox_eliminated_xor_qubo

  encoding = aes_sbox_eliminated_xor_qubo()
  if len(encoding.auxiliary_variables) != 85:
    raise AssertionError("unexpected compiler AES S-box auxiliary count")
  return _compiler_encoding_formula(encoding, bool(inverse))

@lru_cache(maxsize=2)
def _xag_aes_sbox_formula(inverse=False):
  """Return the exact QUBO-optimized NIST XAG S-box marker."""
  from compiler.aes_xag_qubo import aes_sbox_nist32_qubo

  encoding = aes_sbox_nist32_qubo()
  if len(encoding.auxiliary_variables) != 118:
    raise AssertionError("unexpected XAG AES S-box auxiliary count")
  return _compiler_encoding_formula(encoding, bool(inverse))

@lru_cache(maxsize=2)
def _compiler_modinv_gf2_8_formula(inverse=False):
  """Return the exact 63-auxiliary tower inverse in marker format."""
  from compiler.gf2_circuit_qubo import modinv_gf2_8_eliminated_xor_qubo

  encoding = modinv_gf2_8_eliminated_xor_qubo()
  if len(encoding.auxiliary_variables) != 63:
    raise AssertionError("unexpected compiler GF(2^8) inverse auxiliary count")
  return _compiler_encoding_formula(encoding, bool(inverse))

def _truth_table_callable(table):
  def evaluate(*args):
    index = 0
    for value in args:
      index = (index << 1) | int(value)
    return bool((table >> index) & 1)
  return evaluate

def _apply_compiler_byte_marker(n, formula):
  n = unary_apply(multi_input_reduce, n)
  coefficients, subfunctions, output_functions, output_tables = formula
  outputs_msb = qubologicmarker(
    coefficients,
    subfunctions,
    tuple(reversed(n)),
    output_functions,
    tuple(_truth_table_callable(table) for table in output_tables),
  )
  return list(reversed(outputs_msb))

def aes_s_box_compiler(n):
  return _apply_compiler_byte_marker(
    n, _compiler_aes_sbox_formula(False)
  )

def aes_s_box_xag(n):
  return _apply_compiler_byte_marker(n, _xag_aes_sbox_formula(False))

def modinv_gf2_8_compiler(n):
  n = unary_apply(multi_input_reduce, n)
  coefficients, subfunctions, output_functions, output_tables = (
    _compiler_modinv_gf2_8_formula(False)
  )
  return qubologicmarker(
    coefficients,
    subfunctions,
    tuple(n),
    output_functions,
    tuple(_truth_table_callable(table) for table in output_tables),
  )

def aes_s_box_compiler_core(n):
  n = modinv_gf2_8_compiler(newbasis_gf2_8(
    n, [integer_to_bits(x, 8) for x in A2X]
  ))
  return binary_apply(
    xor,
    newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in X2S]),
    integer_to_bits(0x63, 8),
  )

def aes_s_box_compiler_core_output_basis(n):
  n = modinv_gf2_8_compiler(newbasis_gf2_8(
    n, [integer_to_bits(x, 8) for x in A2X]
  ))
  return affine_output_basis(
    n,
    basis_source_masks(X2S),
    tuple(bool(0x63 & (1 << index)) for index in range(8)),
    AES_SBOX_OUTPUT_BASIS,
  )

def aes_inverse_s_box_direct(n):
  n = modinv_gf2_8(newbasis_gf2_8(binary_apply(xor, n, integer_to_bits(0x63, 8)), [integer_to_bits(x, 8) for x in S2X]))
  return newbasis_gf2_8(n, [integer_to_bits(x, 8) for x in X2A])

def aes_inverse_s_box_frobenius(n, power):
  _input_columns, _output_columns, input_inverse, output_inverse = (
    AES_FROBENIUS_MAPS[power]
  )
  n = newbasis_gf2_8(
    binary_apply(xor, n, integer_to_bits(0x63, 8)),
    [integer_to_bits(x, 8) for x in output_inverse],
  )
  n = modinv_gf2_8(n)
  return newbasis_gf2_8(
    n, [integer_to_bits(x, 8) for x in input_inverse]
  )
def aes_inverse_s_box_frobenius2(n):
  return aes_inverse_s_box_frobenius(n, 2)

def aes_inverse_s_box_compiler(n):
  return _apply_compiler_byte_marker(
    n, _compiler_aes_sbox_formula(True)
  )

def aes_inverse_s_box_xag(n):
  return _apply_compiler_byte_marker(n, _xag_aes_sbox_formula(True))

def aes_inverse_s_box_compiler_core(n):
  n = modinv_gf2_8_compiler(newbasis_gf2_8(
    binary_apply(xor, n, integer_to_bits(0x63, 8)),
    [integer_to_bits(x, 8) for x in S2X],
  ))
  return newbasis_gf2_8(
    n, [integer_to_bits(x, 8) for x in X2A]
  )

# Choose only whole-cipher Pareto improvements.  AES-256 retains the original
# basis because every Frobenius alternative tested worse on variables or
# couplers; AES-128 decryption keeps the original inverse while improving the
# forward key schedule.
_AES_DEFAULT_SBOX_MODE = "auto"
def _default_aes_sbox_mode(keysize, is_enc):
  if keysize == 128:
    return "frobenius4" if is_enc else "frobenius4_inverse0"
  if keysize == 192:
    return "frobenius4"
  return "direct"
_AES_S_BOX_IMPLEMENTATION = aes_s_box_direct
_AES_INVERSE_S_BOX_IMPLEMENTATION = aes_inverse_s_box_direct
def aes_s_box(n):
  return _AES_S_BOX_IMPLEMENTATION(n)
def aes_inverse_s_box(n):
  return _AES_INVERSE_S_BOX_IMPLEMENTATION(n)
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

def _inv_mix_single_column_expanded(a):
  # see Sec 4.1.3 in The Design of Rijndael
  u = xtime(xtime(binary_apply(xor, a[0], a[2])))
  v = xtime(xtime(binary_apply(xor, a[1], a[3])))
  a[0] = binary_apply(xor, a[0], u)
  a[1] = binary_apply(xor, a[1], v)
  a[2] = binary_apply(xor, a[2], u)
  a[3] = binary_apply(xor, a[3], v)
  mix_single_column(a)

def inv_mix_columns_expanded(s):
  """The conventional forward expansion, retained as a reference."""
  for column in s:
    _inv_mix_single_column_expanded(column)

def _column_linear_source_masks(transform):
  """Recover a 32-bit linear map from its action on the standard basis."""
  source_masks = [0] * 32
  for input_index in range(32):
    inputs = [False] * 32
    inputs[input_index] = True
    column = [inputs[offset:offset + 8] for offset in range(0, 32, 8)]
    transform(column)
    outputs = [bit for byte in column for bit in byte]
    for output_index, value in enumerate(outputs):
      if value:
        source_masks[output_index] |= 1 << input_index
  return tuple(source_masks)

# InvMixColumns is computed as y = M^-1 x, but constrained using the
# equivalent reverse equations M y = x.  Their rows have exactly the same
# sparsity as forward MixColumns, instead of the much denser direct inverse.
AES_MIX_COLUMN_SOURCE_MASKS = _column_linear_source_masks(mix_single_column)
AES_INV_MIX_COLUMN_SOURCE_MASKS = _column_linear_source_masks(
  _inv_mix_single_column_expanded
)
AES_INV_MIX_COLUMN_REVERSED_BASIS = tuple(
  (row_mask, None)
  for row_mask in AES_MIX_COLUMN_SOURCE_MASKS
)

def inv_mix_columns_reversed(s):
  """Apply InvMixColumns with sparse reverse-oriented parity equations."""
  for column_index, column in enumerate(s):
    inputs = [bit for byte in column for bit in byte]
    outputs = affine_output_basis(
      inputs,
      AES_INV_MIX_COLUMN_SOURCE_MASKS,
      (0,) * 32,
      AES_INV_MIX_COLUMN_REVERSED_BASIS,
    )
    s[column_index] = [
      outputs[offset:offset + 8]
      for offset in range(0, 32, 8)
    ]

def inv_mix_columns(s):
  """Default inverse mix using the sparse reverse equation basis."""
  inv_mix_columns_reversed(s)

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
def require_crypto_aes():
  if AES is None:
    raise ModuleNotFoundError("install pycryptodome to use AES reference encrypt/decrypt helpers") from AES_IMPORT_ERROR
def pad(s):
  require_crypto_aes()
  return s + bytes((AES.block_size - len(s) % AES.block_size) * [AES.block_size - len(s) % AES.block_size])
def unpad(s):
  return s[:-ord(s[len(s)-1:])]
def aes_encrypt(data, key, pad=False):
  require_crypto_aes()
  if pad: data = globals()['pad'](data)
  cipher = AES.new(key, AES.MODE_ECB)
  return cipher.encrypt(data)
def aes_decrypt(data, key, pad=False):
  require_crypto_aes()
  cipher = AES.new(key, AES.MODE_ECB)
  if pad: return unpad(cipher.decrypt(data))
  else: return cipher.decrypt(data)
def modinv_gf2_4_to_bqm(bqm, const, submap, subidx, x, z):
  #print(find_ideal_qubo_encoding_allsubs_tree(lambda a, b, c, d, e, f, g, h: invgf2_4[8*a+4*b+2*c+d]==8*e*4*f+2*g+h, 8, 1)); assert False #s=Or(And(~h, ~g, ~f, ~d, ~c, ~b, ~a), And(~h, ~g, ~e, ~d, ~c, ~b, ~a))
  coeffs = [-3, -9, 36, 35, -7, -3, 32, -3, 35, -26, -22, 38, 8, -38, -3, -12, -14, 21, 3, -27, 2, 17, -38, -17, 16, 0, -31, -7, 9, -6, 19, -19, 3, -5, 1, 5, 38, 38, -16, -34, 38, 9, 38, 38, -10, 10]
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
    n = min(S)
    S.remove(n)
    L.append(n)
    for m in sorted(g[n]):
      gpred[m].remove(n)
      if len(gpred[m]) == 0: S.add(m)
  assert all(len(gpred[x]) == 0 for x in gpred)
  return L
def canonical_xor_vars(vs):
  return tuple(sorted(vs, key=lambda x: (type(x).__name__, repr(x))))
def _simplify_xor_system_pass(submap):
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
      # Build the dependency graph from an inverted variable index.  The old
      # all-pairs scan was quadratic even though almost all AES parity rows
      # are disjoint; affine output groups made thousands of rows ready at
      # once and turned a fixed-point pass into an hour-scale operation.
      g = {i: set() for i in range(len(tosort))}
      row_vars = [
        frozenset(item[1][1][1][1])
        for item in tosort
      ]
      incidence = {}
      for i, zvars in enumerate(row_vars):
        overlaps = {}
        for variable in zvars:
          for j in incidence.get(variable, ()):
            overlaps[j] = overlaps.get(j, 0) + 1
        lz = len(zvars)
        for j, ls in overlaps.items():
          lq = len(row_vars[j])
          if 2*ls > lz and 2*ls > lq:
            if lz != lq: g[j if lq > lz else i].add(i if lq > lz else j)
          elif 2*ls > lz: g[j].add(i)
          elif 2*ls > lq: g[i].add(j)
        for variable in zvars:
          incidence.setdefault(variable, []).append(i)
      for i in reversed(kahn_topo(g)):
        x, val = tosort[i]
        resubmap.append(val); processed |= x
      for i in reversed(toremove): submapitems.pop(i)
    submap = resubmap
    xor_variables = canonical_xor_vars({
      variable
      for relation in submap
      if len(relation) == 2
      and relation[1][0] in (MULTIXOR, MULTIXNOR)
      for variable in tuple(relation[0]) + tuple(relation[1][1][1])
    })
    xor_positions = {
      variable: position
      for position, variable in enumerate(xor_variables)
    }
    candidate_masks = []
    candidate_parities = []
    candidate_weights = []
    candidate_incidence = [[] for _ in xor_variables]
    resubmap = []
    for x in submap:
      if len(x) != 2 or not x[1][0] in (MULTIXOR, MULTIXNOR):
        resubmap.append(x)
      else:
        original_mask = sum(
          1 << xor_positions[variable]
          for variable in x[1][1][1]
        )
        new_mask, xtype = original_mask, x[1][0]
        while True:
          candidates = set()
          pending = new_mask
          while pending:
            bit = pending & -pending
            candidates.update(candidate_incidence[bit.bit_length() - 1])
            pending ^= bit
          best_idx, best_score = None, 0
          for idx in sorted(candidates):
            score = (
              2 * (new_mask & candidate_masks[idx]).bit_count()
              - candidate_weights[idx]
            )
            if score > best_score:
              best_idx, best_score = idx, score
          if best_idx is None: break
          if candidate_parities[best_idx] == MULTIXNOR:
            xtype = MULTIXNOR if xtype == MULTIXOR else MULTIXOR
          new_mask ^= candidate_masks[best_idx]
        new_variables = tuple(
          xor_variables[position]
          for position in range(len(xor_variables))
          if new_mask & (1 << position)
        )
        resubmap.append((x[0], (xtype, (x[1][1][0], new_variables))))
        output_mask = 1 << xor_positions[x[0][0]]
        for parity, mask in (
          (x[1][0], original_mask | output_mask),
          (xtype, new_mask | output_mask),
        ):
          candidate_index = len(candidate_masks)
          candidate_masks.append(mask)
          candidate_parities.append(parity)
          candidate_weights.append(mask.bit_count())
          pending = mask
          while pending:
            bit = pending & -pending
            candidate_incidence[bit.bit_length() - 1].append(
              candidate_index
            )
            pending ^= bit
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
def _xor_system_weight(submap):
  return sum(
    len(x[1][1][1]) + 1
    for x in submap
    if len(x) == 2 and x[1][0] in (MULTIXOR, MULTIXNOR)
  )
def simplify_xor_system(
  submap,
  background_bqm=None,
  iterations=100_000,
  seed=0,
  optimize=True,
  fixed_point=True,
  partition_limit=None,
):
  """Reduce XOR/XNOR constraints to a sparse GF(2) fixed point.

  A single sparse-elimination sweep is order dependent: reducing one row can
  expose a better pivot order for the next sweep.  Iterate sweeps while the
  total Hamming weight of the parity rows strictly decreases.  Every accepted
  sweep consists solely of elementary GF(2) row additions, so it preserves the
  solution space, and strict descent guarantees termination.
  """
  if len(submap) == 0:
    return submap
  best = submap
  if fixed_point:
    best_weight = _xor_system_weight(best)
    while True:
      candidate = _simplify_xor_system_pass(best)
      candidate_weight = _xor_system_weight(candidate)
      if candidate_weight >= best_weight:
        break
      best, best_weight = candidate, candidate_weight
  if not optimize or iterations <= 0:
    return best
  from .xor_basis import optimize_xor_submap
  return optimize_xor_submap(
    best,
    {} if background_bqm is None else background_bqm,
    iterations=iterations,
    seed=seed,
    partition_limit=partition_limit,
  )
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
    print("aes_qubo", {"keysize": keysize, "mode": "enc" if is_enc else "dec",
                       "cnf_clauses": len(cnf),
                       "cnf_vars": max((abs(x) for clause in cnf for x in clause), default=0)})
    solmap = {k[0]: v for k, v in zip(keysub, [y for x in key for y in integer_to_bits(x, 8)])}
    #solmap.update({k[0]: v for k, v in zip(datasub, [y for x in M for y in integer_to_bits(x, 8)])})
    solmap = wff_submap_to_sol(solmap, submap)
    assert check_sat(cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap})
    # Reversed InvMixColumns already supplies decryption's sparse local basis.
    # Repeating the legacy all-pairs pre-sweep is redundant and quadratic in
    # the roughly 6,000 full-circuit parity rows. Encryption retains the fast
    # fixed-point sweep because it still improves its starting basis.
    bqm, const, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR, AFFINEOUTPUTBASIS)], xor_iterations=100_000 if keysize == 128 else 50_000, xor_seed=keysize*10_000 + (0 if is_enc else 1_000), xor_fixed_point=is_enc)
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
def aes_qubo(
    keysize,
    is_enc,
    rescmp=None,
    reshints=None,
    sbox_output_basis=False,
    sbox_mode=None,
    xor_iterations=None,
    xor_seed=None,
):
    #AES-128 has 40+160 S-boxes and each requires 12 mulinv_gf2_2 (3 AND gates each, or alternatively 4 input substitutions, 2 output substitutions, 2 helper substitutions) 
    keysub = var_to_bits('k', keysize) #[y for x in key for y in integer_to_bits(x, 8)]
    datasub = var_to_bits('m', 128) #[y for x in data for y in integer_to_bits(x, 8)]
    global _AES_S_BOX_IMPLEMENTATION, _AES_INVERSE_S_BOX_IMPLEMENTATION
    if sbox_mode is not None and sbox_output_basis:
      raise ValueError("select either sbox_mode or sbox_output_basis, not both")
    if sbox_mode is None:
      sbox_mode = "output_basis" if sbox_output_basis else _AES_DEFAULT_SBOX_MODE
    if sbox_mode == "auto":
      sbox_mode = _default_aes_sbox_mode(keysize, is_enc)
    implementations = {
      "direct": (aes_s_box_direct, aes_inverse_s_box_direct),
      "output_basis": (aes_s_box_output_basis, aes_inverse_s_box_direct),
      "frobenius2": (
        aes_s_box_frobenius2,
        aes_inverse_s_box_frobenius2,
      ),
      "compiler": (aes_s_box_compiler, aes_inverse_s_box_compiler),
      "xag": (aes_s_box_xag, aes_inverse_s_box_xag),
      "direct_inverse_compiler": (
        aes_s_box_direct,
        aes_inverse_s_box_compiler,
      ),
      "frobenius4_inverse_compiler": (
        lambda n: aes_s_box_frobenius(n, 4),
        aes_inverse_s_box_compiler,
      ),
      "compiler_core": (
        aes_s_box_compiler_core,
        aes_inverse_s_box_compiler_core,
      ),
      "compiler_core_output_basis": (
        aes_s_box_compiler_core_output_basis,
        aes_inverse_s_box_compiler_core,
      ),
    }
    implementations.update({
      f"frobenius{power}": (
        lambda n, power=power: aes_s_box_frobenius(n, power),
        lambda n, power=power: aes_inverse_s_box_frobenius(n, power),
      )
      for power in range(8)
    })
    implementations.update({
      f"frobenius{forward_power}_inverse{inverse_power}": (
        lambda n, power=forward_power: aes_s_box_frobenius(n, power),
        lambda n, power=inverse_power: aes_inverse_s_box_frobenius(n, power),
      )
      for forward_power in range(8)
      for inverse_power in range(8)
    })
    if sbox_mode not in implementations:
      raise ValueError(
        "sbox_mode must be a direct, Frobenius, compiler, or XAG mode"
      )
    previous_sbox = _AES_S_BOX_IMPLEMENTATION
    previous_inverse_sbox = _AES_INVERSE_S_BOX_IMPLEMENTATION
    (
      _AES_S_BOX_IMPLEMENTATION,
      _AES_INVERSE_S_BOX_IMPLEMENTATION,
    ) = implementations[sbox_mode]
    try:
      k = AES_set_encrypt_key_qubo(keysub, keysize)
      #k = (k[0], [unary_apply(multi_input_reduce, x) for x in k[1]])
      r = AES_encrypt_no_tab(datasub, k) if is_enc else AES_decrypt_no_tab(datasub, k)
    finally:
      _AES_S_BOX_IMPLEMENTATION = previous_sbox
      _AES_INVERSE_S_BOX_IMPLEMENTATION = previous_inverse_sbox
    if rescmp is None:
      if reshints is None:
        cnf, varmap, submap, formmaps, res = wff_outputs_to_cnf_unconstrained(r)
      else:
        cnf, varmap, submap, formmaps, res = wff_outputs_to_cnf(
          r, reshints, constrain=False
        )
    else:
      res = tuple(bool(bit) for bit in rescmp)
      if len(res) != 128:
        raise ValueError("AES requires 128 fixed result bits")
      cnf, varmap, submap, formmaps = wff_outputs_to_cnf(r, res)
    print("aes_qubo", {"keysize": keysize, "mode": "enc" if is_enc else "dec",
                       "cnf_clauses": len(cnf),
                       "cnf_vars": max((abs(x) for clause in cnf for x in clause), default=0)})
    if xor_iterations is None:
      xor_iterations = 100_000 if keysize == 128 else 50_000
    if xor_seed is None:
      xor_seed = keysize*10_000 + (0 if is_enc else 1_000)
    # Reverse InvMixColumns already supplies its sparse full-rank basis.  The
    # legacy dependency-ordered fixed point is pathological on those wide
    # affine rows; the newer optimizer below still performs the requested
    # global row search.  Encryption retains its established preprocessing.
    bqm, const, varmapq, submapq = max_ksat_to_qubo({frozenset(x) for x in cnf}, {varmap[x]: x for x in varmap}, False, formmaps, [z for z in submap if len(z[1])==2 and z[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR, AFFINEOUTPUTBASIS)], xor_iterations=xor_iterations, xor_seed=xor_seed, xor_fixed_point=is_enc)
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
    print("modinv_gf_2_4:", qubo_encoding_formula_to_text([-3, -9, 36, 35, -7, -3, 32, -3, 35, -26, -22, 38, 8, -38, -3, -12, -14, 21, 3, -27, 2, 17, -38, -17, 16, 0, -31, -7, 9, -6, 19, -19, 3, -5, 1, 5, 38, 38, -16, -34, 38, 9, 38, 38, -10, 10], modinv_gf2_4_lbls, ['s']))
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
    #print(iqp_ideal_qubo_encoding_allsubs(lambda a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p: invgf2_8[128*a+64*b+32*c+16*d+8*e+4*f+2*g+h]==128*i+64*j+32*k+16*l+8*m+4*n+2*o+p, 16, 4)); assert False
    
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
