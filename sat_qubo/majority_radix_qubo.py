"""Sparse bounded-coefficient compilation of affine majority-radix charts."""

from __future__ import annotations

from collections import defaultdict

from .modular_qubo import (
  AffineModularMultiplicationProblem,
  ModularQuboEncoding,
  _assemble_coefficients,
  qubo_energy,
)


def _majority(first: int, second: int, third: int) -> int:
  return int(first + second + third >= 2)


def _direct_power_two_majority_dag_qubo(
    exponent: int, target: int,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile one of the verified affine majority-radix DAG charts.

  Each chart has raw copy coordinates followed by an acyclic majority
  program.  Copy chains bound raw-bit fanout, and one local auxiliary is used
  per majority gate.  The resulting QUBO is solver-free, sparse, has zero
  additive constant, and every programmable coefficient is in ``[-2,2]``.

  These are concrete finite constructions, not a claim that the majority
  programs already have a known uniform continuation at every width.
  """
  modulus = 1 << exponent
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")

  # A signal is ("y", raw-index) or ("m", earlier-gate-index).
  if exponent == 11:
    raw_weights = (
      682, 1228, 1592, 240, 992,
      1984, 1920, 1792, 1536, 1024,
    )
    state_weights = (448, 384, 256, 1536, 1024, 1280, 1024, 512, 1024)
    gates = (
      (("y", 0), ("y", 1), ("y", 2)),
      (("y", 0), ("y", 1), ("y", 3)),
      (("y", 0), ("y", 1), ("y", 4)),
      (("y", 0), ("y", 1), ("y", 5)),
      (("y", 0), ("y", 1), ("y", 6)),
      (("y", 0), ("y", 2), ("y", 3)),
      (("y", 0), ("y", 2), ("y", 5)),
      (("y", 1), ("y", 2), ("y", 4)),
      (("y", 3), ("y", 4), ("m", 0)),
    )
  elif exponent == 12:
    # The width-11 nested basis, lifted in Boolean quotient space.  The final
    # cell consumes the earlier nested state m8 instead of retaining the
    # inferior ten-state direct-majority lineage.
    raw_weights = (
      2730, 3276, 3640, 240, 992, 4032,
      3968, 3840, 3584, 3072, 2048,
    )
    state_weights = (
      2496, 384, 256, 1536, 3072, 3328, 1024,
      2560, 3072, 2048, 2048, 2048, 2048,
    )
    gates = (
      (("y", 0), ("y", 1), ("y", 2)),
      (("y", 0), ("y", 1), ("y", 3)),
      (("y", 0), ("y", 1), ("y", 4)),
      (("y", 0), ("y", 1), ("y", 5)),
      (("y", 0), ("y", 1), ("y", 6)),
      (("y", 0), ("y", 2), ("y", 3)),
      (("y", 0), ("y", 2), ("y", 5)),
      (("y", 1), ("y", 2), ("y", 4)),
      (("y", 3), ("y", 4), ("m", 0)),
      (("y", 0), ("y", 1), ("y", 7)),
      (("y", 0), ("y", 2), ("y", 6)),
      (("y", 0), ("y", 3), ("y", 5)),
      (("y", 0), ("y", 3), ("m", 8)),
    )
  else:
    raise ValueError("verified majority-DAG charts currently cover r=11,12")
  raw_count = len(raw_weights)
  left_basis = (*raw_weights, *state_weights)
  right_basis_for_one = tuple(1 << (index + 1) for index in range(raw_count))
  problem = AffineModularMultiplicationProblem(
    modulus, target,
    1, left_basis,
    target % modulus,
    tuple(target * weight % modulus for weight in right_basis_for_one),
    _coverage_proved=True,
  )
  original_count = problem.n  # 19 left coordinates followed by 10 right.
  left_width = len(left_basis)
  raw_occurrences: dict[int, list[tuple[int, int]]] = defaultdict(list)
  for gate_index, inputs in enumerate(gates):
    for input_index, signal in enumerate(inputs):
      if signal[0] == "y":
        raw_occurrences[signal[1]].append((gate_index, input_index))

  duplicate_count = sum(
    max(0, len(raw_occurrences[index]) - 2) for index in range(raw_count)
  )
  gate_auxiliary_start = duplicate_count
  auxiliary_count = duplicate_count + len(gates)
  linear = [0] * (original_count + auxiliary_count)
  pairs: dict[tuple[int, int], int] = {}

  def add_pair(first: int, second: int, value: int) -> None:
    if first == second:
      linear[first] += value
      return
    pair = (min(first, second), max(first, second))
    pairs[pair] = pairs.get(pair, 0) + value

  def add_equality(first: int, second: int) -> None:
    linear[first] += 1
    linear[second] += 1
    add_pair(first, second, -2)

  occurrence_nodes: dict[tuple[int, int], int] = {}
  duplicate_sources: list[int] = []
  next_duplicate = 0
  for raw_index in range(raw_count):
    occurrences = raw_occurrences[raw_index]
    chain = [left_width + raw_index, raw_index]
    for _ in range(max(0, len(occurrences) - 2)):
      chain.append(original_count + next_duplicate)
      duplicate_sources.append(raw_index)
      next_duplicate += 1
    for first, second in zip(chain, chain[1:]):
      add_equality(first, second)
    for occurrence, node in zip(occurrences, chain):
      occurrence_nodes[occurrence] = node
  if next_duplicate != duplicate_count:
    raise AssertionError("majority fanout accounting is inconsistent")

  for gate_index, inputs in enumerate(gates):
    input_nodes = []
    for input_index, signal in enumerate(inputs):
      if signal[0] == "y":
        input_nodes.append(occurrence_nodes[gate_index, input_index])
      else:
        if signal[1] >= gate_index:
          raise ValueError("majority program is not acyclic")
        input_nodes.append(raw_count + signal[1])
    output = raw_count + gate_index
    auxiliary = original_count + gate_auxiliary_start + gate_index
    # Exact max-Q2 majority gadget.  Its local auxiliary equals the output on
    # all zero-energy rows:
    #   ab+ac+bc-m(a+b+c)-z(a+b+c)-mz+2m+2z.
    linear[output] += 2
    linear[auxiliary] += 2
    for first in range(3):
      for second in range(first + 1, 3):
        add_pair(input_nodes[first], input_nodes[second], 1)
    for node in input_nodes:
      add_pair(node, output, -1)
      add_pair(node, auxiliary, -1)
    add_pair(output, auxiliary, -1)

  if max(map(abs, linear), default=0) > 2:
    raise AssertionError("majority compiler accumulated a linear coefficient")
  if max(map(abs, pairs.values()), default=0) > 2:
    raise AssertionError("majority compiler accumulated a quadratic coefficient")
  coefficients = _assemble_coefficients(
    original_count, auxiliary_count, linear, pairs, 0,
  )

  witnesses = []
  for word in range(1 << raw_count):
    raw = tuple((word >> index) & 1 for index in range(raw_count))
    states = []
    for inputs in gates:
      values = []
      for kind, index in inputs:
        values.append(raw[index] if kind == "y" else states[index])
      states.append(_majority(*values))
    original = (*raw, *states, *raw)
    auxiliary = (
      *(raw[index] for index in duplicate_sources),
      *states,
    )
    if qubo_energy(coefficients, original, auxiliary) != 0:
      raise AssertionError("majority compiler emitted a nonzero witness")
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("majority radix identity failed")
    witnesses.append((semantic, original, auxiliary))
  if len({semantic for semantic, _word, _aux in witnesses}) != 1 << raw_count:
    raise AssertionError("majority chart lost a unit inverse semantic")
  return problem, ModularQuboEncoding(
    n=original_count,
    nsubs=auxiliary_count,
    coefficients=coefficients,
    message=(
      f"solver-free sparse modulus-{modulus} majority-DAG leaf with bounded "
      "fanout and strict max-Q2 coefficients"
    ),
    zero_witnesses=tuple(witnesses),
  )


def direct_power_two_majority_dag_qubo_r11(
    target: int = 1,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile the verified 29-coordinate modulus-2048 majority chart."""
  return _direct_power_two_majority_dag_qubo(11, target)


def direct_power_two_majority_dag_qubo_r12(
    target: int = 1,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile the verified 35-coordinate modulus-4096 nested-majority chart."""
  return _direct_power_two_majority_dag_qubo(12, target)


def _identify_existing_source_ports(problem, encoding):
  """Restrict a proved source by identifying duplicated auxiliary columns.

  E_new(x)=E_source(x, x[mapping]) is quadratic and nonnegative whenever
  the source is. Its zeros are a subset of source zeros. Matching EVERY
  known source zero retains all required semantics. This helper is used
  only on the internally proved finite majority-DAG constructors, whose
  zero table is complete by their deterministic acyclic local relations.
  It is not a feasibility verifier for arbitrary external certificates.
  """
  if not encoding.nsubs or not encoding.zero_witnesses:
    raise ValueError('proved source with explicit auxiliary columns required')
  originals = [original for _semantic, original, _aux in encoding.zero_witnesses]
  auxiliaries = [aux for _semantic, _original, aux in encoding.zero_witnesses]
  columns = {}
  for index in range(problem.n):
    columns.setdefault(tuple(row[index] for row in originals), index)
  aliases = []
  for index in range(encoding.nsubs):
    column = tuple(row[index] for row in auxiliaries)
    if column not in columns:
      raise ValueError('auxiliary column is not an existing radix coordinate')
    aliases.append(columns[column])
  mapping = (*range(problem.n), *aliases)
  q = tuple(map(int, encoding.coefficients))
  linear = [0] * problem.n
  pairs = {}
  # Auxiliary-bearing encodings use the original/auxiliary feature order,
  # NOT all linears followed by all pairs of the combined variable set.
  n, s = problem.n, encoding.nsubs
  supports = (
      *((i,) for i in range(n)),
      *((i, j) for i in range(n) for j in range(i + 1, n)),
      *((i, n + a) for a in range(s) for i in range(n)),
      *((n + a,) for a in range(s)),
      *((n + a, n + b) for a in range(s) for b in range(a + 1, s)),
  )
  if len(supports) + 1 != len(q):
    raise AssertionError('source feature ordering has wrong length')
  for support, value in zip(supports, q[:-1]):
    if len(support) == 1:
      linear[mapping[support[0]]] += value
    else:
      a, b = (mapping[index] for index in support)
      if a == b:
        linear[a] += value
      else:
        edge = tuple(sorted((a, b)))
        pairs[edge] = pairs.get(edge, 0) + value
  coefficients = _assemble_coefficients(problem.n, 0, linear, pairs, q[-1])
  witnesses = []
  for semantic, original, auxiliary in encoding.zero_witnesses:
    if tuple(original[index] for index in aliases) != tuple(auxiliary):
      raise AssertionError('alias did not preserve a required source zero')
    if qubo_energy(coefficients, original) != 0:
      raise AssertionError('restricted source witness energy is nonzero')
    witnesses.append((semantic, original, ()))
  return ModularQuboEncoding(n=problem.n, nsubs=0, status='sat',
      coefficients=coefficients, zero_witnesses=tuple(witnesses),
      message='finite nonnegative majority-DAG restriction identifying existing radix ports'), tuple(aliases)


def direct_power_two_majority_dag_qubo_r11_auxfree(target: int = 1):
  """Compile the finite 29-coordinate modulus2048 leaf without auxiliaries.

  Every raw bit already has left/right copies. Placing each gate input on
  either copy preserves all zeros, while distributing repeated couplings.
  Each summand is still a nonnegative equality or majority penalty. This
  improves naive auxiliary identification's maxQ4 to literal maxQ3.
  No uniform continuation or annealer embedding improvement is claimed.
  """
  problem, source = _direct_power_two_majority_dag_qubo(11, target)
  # Existing left raw ports0..9 and right raw ports19..28. State0 is10.
  # The six frequently repeated input-pair couplings are distributed across
  # their four L/R combinations instead of accumulating on one pair.
  gate_inputs = ((0, 1, 2), (0, 20, 3), (19, 1, 4), (19, 20, 5),
                 (0, 1, 6), (19, 2, 3), (19, 21, 5), (20, 21, 4),
                 (22, 23, 10))
  linear = [0] * problem.n
  pairs = {}
  def add_pair(a, b, value):
    edge = tuple(sorted((a, b)))
    pairs[edge] = pairs.get(edge, 0) + value
  for raw in range(10):
    linear[raw] += 1
    linear[19 + raw] += 1
    add_pair(raw, 19 + raw, -2)
  for gate, inputs in enumerate(gate_inputs):
    output = 10 + gate
    linear[output] += 3
    for first in range(3):
      for second in range(first + 1, 3):
        add_pair(inputs[first], inputs[second], 1)
    for node in inputs:
      add_pair(node, output, -2)
  coefficients = _assemble_coefficients(problem.n, 0, linear, pairs, 0)
  if max(map(abs, coefficients)) != 3:
    raise AssertionError('finite placed majority leaf exceeded maxQ3')
  witnesses = []
  for semantic, original, _auxiliary in source.zero_witnesses:
    if qubo_energy(coefficients, original) != 0:
      raise AssertionError('equal-port resubstitution lost a source zero')
    witnesses.append((semantic, original, ()))
  return problem, ModularQuboEncoding(n=problem.n, nsubs=0, status='sat',
      coefficients=coefficients, zero_witnesses=tuple(witnesses),
      message='finite aux-free majority-DAG with coefficient-balanced existing input ports')


def direct_power_two_zero_offset_majority_qubo_r11(target: int = 1):
  """Restore full residue interfaces to the finite 29-coordinate affine leaf.

  Two genuine radix ports A,B encode the nonzero affine offsets and the
  nonnegative penalty1-A*B forces them to1 at every zero. The result has
  31 variables, no physical auxiliaries, and literal maxQ3. This is a
  concrete modulus2048 base case, not an all-width linear-size theorem.
  """
  from .modular_qubo import ExistentialModularMultiplicationProblem

  old, source = direct_power_two_majority_dag_qubo_r11_auxfree(target)
  left = (old.left_offset, *old.left_basis)
  right = (old.right_offset, *old.right_basis)
  for basis in (left, right):
    residues = {0}
    for weight in basis:
      residues |= {(value + weight) % old.modulus for value in tuple(residues)}
    if residues != set(range(old.modulus)):
      raise AssertionError('wrapped majority radix omits a residue')
  problem = ExistentialModularMultiplicationProblem(old.modulus, old.target, left, right,
                                                   _coverage_proved=True)
  split = len(old.left_basis)
  mapping = tuple(i + 1 if i < split else i + 2 for i in range(old.n))
  q = tuple(map(int, source.coefficients))
  linear = [0] * problem.n
  for index in range(old.n):
    linear[mapping[index]] = q[index]
  pairs = {(0, split + 1): -1}
  position = old.n
  for first in range(old.n):
    for second in range(first + 1, old.n):
      pairs[mapping[first], mapping[second]] = q[position]
      position += 1
  coefficients = _assemble_coefficients(problem.n, 0, linear, pairs, q[-1] + 1)
  witnesses = []
  for semantic, original, auxiliary in source.zero_witnesses:
    new_original = (1, *original[:split], 1, *original[split:])
    if (auxiliary or problem.residues(new_original) != semantic or
        qubo_energy(coefficients, new_original) != 0):
      raise AssertionError('finite majority wrapper lost a required zero')
    witnesses.append((semantic, new_original, ()))
  return problem, ModularQuboEncoding(n=problem.n, nsubs=0, status='sat',
      coefficients=coefficients, zero_witnesses=tuple(witnesses),
      message='finite31-coordinate aux-free modulus2048 majority-DAG with exact affine ports')


def direct_power_two_majority_dag_qubo_r12_auxfree(
    target: int = 1,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile the 35-coordinate modulus-4096 chart without routing state.

  Existing left/right raw copies distribute repeated input-pair couplings.
  This reduces maxQ6 to maxQ3 without changing the decoder, semantic zeros,
  variable count, or nonnegative local relations. The separately exposed
  routing-state compiler remains the strict max-Q2 form. Neither finite
  chart supplies a uniform all-width recurrence.
  """
  exponent = 12
  modulus = 1 << exponent
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  raw_weights = (
    2730, 3276, 3640, 240, 992, 4032,
    3968, 3840, 3584, 3072, 2048,
  )
  state_weights = (
    2496, 384, 256, 1536, 3072, 3328, 1024,
    2560, 3072, 2048, 2048, 2048, 2048,
  )
  gates = (
    (("y", 0), ("y", 1), ("y", 2)),
    (("y", 0), ("y", 1), ("y", 3)),
    (("y", 0), ("y", 1), ("y", 4)),
    (("y", 0), ("y", 1), ("y", 5)),
    (("y", 0), ("y", 1), ("y", 6)),
    (("y", 0), ("y", 2), ("y", 3)),
    (("y", 0), ("y", 2), ("y", 5)),
    (("y", 1), ("y", 2), ("y", 4)),
    (("y", 3), ("y", 4), ("m", 0)),
    (("y", 0), ("y", 1), ("y", 7)),
    (("y", 0), ("y", 2), ("y", 6)),
    (("y", 0), ("y", 3), ("y", 5)),
    (("y", 0), ("y", 3), ("m", 8)),
  )
  gate_input_nodes = (
    (0,25,26), (24,1,3), (0,25,4), (24,1,5), (24,1,6),
    (0,26,27), (24,2,5), (25,26,4), (27,28,11),
    (0,25,7), (24,2,6), (24,3,5), (0,27,19),
  )
  raw_count = len(raw_weights)
  left_basis = (*raw_weights, *state_weights)
  problem = AffineModularMultiplicationProblem(
    modulus, target,
    1, left_basis,
    target,
    tuple(target * (1 << (index + 1)) % modulus
          for index in range(raw_count)),
    _coverage_proved=True,
  )
  linear = [0] * problem.n
  pairs: dict[tuple[int, int], int] = {}

  def add_pair(first: int, second: int, value: int) -> None:
    if first == second:
      linear[first] += value
      return
    edge = (min(first, second), max(first, second))
    pairs[edge] = pairs.get(edge, 0) + value

  # Left raw copies equal the right binary word.
  for raw_index in range(raw_count):
    left = raw_index
    right = len(left_basis) + raw_index
    linear[left] += 1
    linear[right] += 1
    add_pair(left, right, -2)
  for gate_index, nodes in enumerate(gate_input_nodes):
    output = raw_count + gate_index
    linear[output] += 3
    for first in range(3):
      for second in range(first + 1, 3):
        add_pair(nodes[first], nodes[second], 1)
    for node in nodes:
      add_pair(node, output, -2)
  coefficients = _assemble_coefficients(problem.n, 0, linear, pairs, 0)
  if max(map(abs, coefficients)) != 3:
    raise AssertionError("finite coefficient-balanced majority chart exceeded maxQ3")
  witnesses = []
  for word in range(1 << raw_count):
    raw = tuple((word >> index) & 1 for index in range(raw_count))
    states = []
    for inputs in gates:
      values = [raw[index] if kind == "y" else states[index]
                for kind, index in inputs]
      states.append(_majority(*values))
    original = (*raw, *states, *raw)
    if qubo_energy(coefficients, original) != 0:
      raise AssertionError("aux-free majority compiler emitted a bad witness")
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("aux-free majority radix identity failed")
    witnesses.append((semantic, original, ()))
  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=coefficients,
    message="solver-free aux-free coefficient-balanced nested-majority modulus-4096 leaf",
    zero_witnesses=tuple(witnesses),
  )
