"""Solver-free rectangular multiplication from square multiplier circuits.

Let ``C(m)`` be any Boolean circuit multiplying two ``m``-bit words.  Split an
``M``-bit operand into ``ceil(M/m)`` little-endian ``m``-bit limbs and apply a
renamed copy of ``C(m)`` to every limb.  A product block has two limbs, so only
the high half of block ``j-1`` and low half of block ``j`` overlap.  Ripple
stitching therefore costs ``O(M)`` gates, not one full-width addition per
block.  Consequently

``C_rect(M,m) <= ceil(M/m)*C(m) + O(M)``.

When ``C(m)=O(m*log(m))``, this is the requested ``O(M*log(m))`` recurrence.
The generalized-gate compiler turns the resulting bounded-fanin DAG into a
sparse exact QUBO without a coefficient solver.
"""

from __future__ import annotations

from dataclasses import dataclass

from .generalized_gate_qubo import (
  CompiledGeneralizedGateQubo,
  GateInput,
  GeneralizedGate,
  GeneralizedGateCircuit,
  compile_generalized_gate_qubo,
  fix_compiled_qubo_variables,
)


__all__ = [
  "RectangularMultiplicationStats",
  "rectangular_factoring_qubo",
  "rectangular_multiplier_circuit",
]


@dataclass(frozen=True)
class RectangularMultiplicationStats:
  """Auditable counts for one rectangular circuit composition."""

  long_bits: int
  short_bits: int
  blocks: int
  square_circuit_copies: int
  square_gates_per_copy: int
  operand_copy_gates: int
  stitching_gates: int
  total_gates: int
  total_auxiliary_variables: int


def _mapped_input(
  item: GateInput,
  mapping: dict[str, GateInput],
) -> GateInput:
  source = mapping[item.wire]
  return GateInput(source.wire, source.inverted ^ item.inverted)


def rectangular_multiplier_circuit(
  square_multiplier: GeneralizedGateCircuit,
  long_bits: int,
  *,
  short_bits: int | None = None,
) -> tuple[GeneralizedGateCircuit, RectangularMultiplicationStats]:
  """Compose an ``m`` by ``M`` multiplier from copies of an ``m`` by ``m`` one.

  The supplied square circuit's first ``m`` semantic inputs are its first
  operand, its next ``m`` inputs are its second operand, and it must expose
  ``2*m`` little-endian output bits.  The returned circuit uses semantic inputs
  ``a0..a{m-1}, b0..b{M-1}`` and outputs ``y0..y{M+m-1}``.
  """

  m = (
    len(square_multiplier.semantic_inputs) // 2
    if short_bits is None
    else int(short_bits)
  )
  M = int(long_bits)
  if m < 1 or M < 1:
    raise ValueError("multiplication widths must be positive")
  if M < m:
    raise ValueError("long_bits must be at least short_bits")
  if len(square_multiplier.semantic_inputs) != 2 * m:
    raise ValueError("square multiplier must have exactly 2*m inputs")
  if len(square_multiplier.semantic_outputs) != 2 * m:
    raise ValueError("square multiplier must have exactly 2*m outputs")

  a_names = tuple(f"a{bit}" for bit in range(m))
  b_names = tuple(f"b{bit}" for bit in range(M))
  y_names = tuple(f"y{bit}" for bit in range(M + m))
  gates: list[GeneralizedGate] = []
  blocks = (M + m - 1) // m
  products: list[tuple[GateInput, ...]] = []

  # The short operand is shared by every block.  Explicit copy chains prevent
  # its QUBO biases and graph degree from growing with M/m.  AND(x,1) is an
  # exact zero-local-auxiliary copy gate in the selected library.  A chain is
  # variable-minimal (t-1 copies for t uses); a balanced tree can be selected
  # later if circuit depth becomes more important than logical-variable count.
  short_leaves: list[tuple[GateInput, ...]] = []
  copy_start = len(gates)
  for bit, source in enumerate(a_names):
    leaves = []
    current = GateInput(source)
    for copy_index in range(blocks - 1):
      leaves.append(current)
      output = f"__a{bit}_copy{copy_index}"
      gates.append(GeneralizedGate(
        output, "and", (current, GateInput("1"))
      ))
      current = GateInput(output)
    leaves.append(current)
    short_leaves.append(tuple(leaves))
  copy_gates = len(gates) - copy_start

  # Inline each square circuit.  Inputs past the long operand are fixed zero.
  for block in range(blocks):
    mapping: dict[str, GateInput] = {"0": GateInput("0"), "1": GateInput("1")}
    for bit, source in enumerate(square_multiplier.semantic_inputs[:m]):
      mapping[source] = short_leaves[bit][block]
    for bit, source in enumerate(square_multiplier.semantic_inputs[m:]):
      long_position = block * m + bit
      mapping[source] = GateInput(
        f"b{long_position}" if long_position < M else "0"
      )
    prefix = f"__block{block}_"
    for gate in square_multiplier.gates:
      output = prefix + gate.output
      auxiliary_outputs = tuple(prefix + item for item in gate.auxiliary_outputs)
      gates.append(GeneralizedGate(
        output,
        gate.operation,
        tuple(_mapped_input(item, mapping) for item in gate.inputs),
        output_inverted=gate.output_inverted,
        auxiliary_outputs=auxiliary_outputs,
      ))
      mapping[gate.output] = GateInput(output)
      for old, new in zip(gate.auxiliary_outputs, auxiliary_outputs):
        mapping[old] = GateInput(new)
    products.append(tuple(
      _mapped_input(binding, mapping)
      for binding in square_multiplier.output_bindings
    ))

  stitch_start = len(gates)
  result_limbs: list[tuple[GateInput, ...]] = [products[0][:m]]
  carry = GateInput("0")

  def gate(
    operation: str,
    inputs: tuple[GateInput, ...],
    label: str,
  ) -> GateInput:
    name = f"__stitch_{label}_{len(gates) - stitch_start}"
    gates.append(GeneralizedGate(name, operation, inputs))
    return GateInput(name)

  def add_two_words(
    left: tuple[GateInput, ...],
    right: tuple[GateInput, ...],
    carry_in: GateInput,
    limb: int,
  ) -> tuple[tuple[GateInput, ...], GateInput]:
    sums: list[GateInput] = []
    bit_carry = carry_in
    for bit, (x, y) in enumerate(zip(left, right)):
      prefix = f"l{limb}_b{bit}"
      if bit_carry.wire == "0" and not bit_carry.inverted:
        sums.append(gate("xor", (x, y), prefix + "_sum"))
        bit_carry = gate("and", (x, y), prefix + "_carry")
        continue
      propagate = gate("xor", (x, y), prefix + "_prop")
      sums.append(gate("xor", (propagate, bit_carry), prefix + "_sum"))
      generate = gate("and", (x, y), prefix + "_gen")
      carried = gate("and", (propagate, bit_carry), prefix + "_pass")
      bit_carry = gate("or", (generate, carried), prefix + "_carry")
    return tuple(sums), bit_carry

  # Middle limb j is low(P_j) + high(P_{j-1}) + one carry bit.
  for limb in range(1, blocks):
    word, carry = add_two_words(
      products[limb][:m], products[limb - 1][m:], carry, limb
    )
    result_limbs.append(word)

  # The final limb is high(P_last) plus the last carry bit.
  high = products[-1][m:]
  if carry.wire == "0" and not carry.inverted:
    result_limbs.append(high)
  else:
    final: list[GateInput] = []
    bit_carry = carry
    for bit, value in enumerate(high):
      final.append(gate("xor", (value, bit_carry), f"final_b{bit}_sum"))
      bit_carry = gate("and", (value, bit_carry), f"final_b{bit}_carry")
    # Padding makes any bit above M+m structurally zero.  Keeping the last
    # carry as an internal constrained wire avoids adding a fake output bit.
    result_limbs.append(tuple(final))

  flattened = tuple(bit for limb in result_limbs for bit in limb)
  output_bindings = flattened[:M + m]
  circuit = GeneralizedGateCircuit(
    a_names + b_names,
    y_names,
    tuple(gates),
    output_bindings,
  )
  stats = RectangularMultiplicationStats(
    M,
    m,
    blocks,
    blocks,
    len(square_multiplier.gates),
    copy_gates,
    len(gates) - stitch_start,
    len(gates),
    circuit.cost.total_auxiliaries,
  )
  return circuit, stats


def rectangular_factoring_qubo(
  square_multiplier: GeneralizedGateCircuit,
  long_bits: int,
  target: int,
  *,
  short_bits: int | None = None,
) -> tuple[CompiledGeneralizedGateQubo, RectangularMultiplicationStats]:
  """Fix the product outputs of the rectangular recurrence to ``target``."""

  circuit, stats = rectangular_multiplier_circuit(
    square_multiplier, long_bits, short_bits=short_bits
  )
  target = int(target)
  if not 0 <= target < (1 << len(circuit.semantic_outputs)):
    raise ValueError("factoring target does not fit the product width")
  compiled = compile_generalized_gate_qubo(circuit)
  fixed = {
    name: (target >> bit) & 1
    for bit, name in enumerate(circuit.semantic_outputs)
  }
  return fix_compiled_qubo_variables(compiled, fixed), stats
