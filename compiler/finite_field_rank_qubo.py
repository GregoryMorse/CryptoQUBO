"""SAT synthesis of QUBO witness faces singular over finite fields.

The first implementation uses GF(2), where every moment equation is an XOR
constraint.  SAT chooses one auxiliary color per true semantic row together
with a nonzero modular quadratic normal.  Rational rank and coefficient signs
remain exact post-checks: modular singularity is a necessary, not sufficient,
condition for a rational QUBO facet.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from time import perf_counter
from typing import Callable, Mapping, Sequence

from .atom_qubo import (
  _one_dimensional_integer_nullspace,
  qubo_coefficient_count,
  qubo_features,
)
from .gaussian_qubo import (
  _independent_row_indices,
  _predicate_table,
  _primitive,
  _verify_coefficients,
)
from .trade_qubo import octahedral_trade_hyperedges

__all__ = [
  "FiniteFieldRankQuboResult",
  "synthesize_gf2_rank_deficient_qubo",
]


@dataclass(frozen=True)
class FiniteFieldRankQuboResult:
  status: str
  input_count: int
  auxiliary_count: int
  coefficients: tuple[int, ...] | None
  auxiliary_truth_columns: tuple[tuple[int, ...], ...]
  iterations: int
  rational_rank: int
  full_rank_clauses: int
  low_rank_clauses: int
  sign_clauses: int
  sat_variables: int
  sat_clauses: int
  elapsed: float
  message: str


def _make_solver(name: str):
  if name in ("cryptominisat", "pycryptosat"):
    import pycryptosat

    class CryptoSatAdapter:
      def __init__(self):
        self.solver = pycryptosat.Solver()
        self.model = None

      def add_clause(self, clause):
        self.solver.add_clause(list(clause))

      def add_xor_clause(self, literals, rhs):
        self.solver.add_xor_clause(list(literals), bool(rhs))

      def set_phases(self, _phases):
        # CryptoMiniSat chooses phases internally; explicit assumptions are
        # used when a complete seed must be tested.
        return None

      def solve(self, assumptions=(), time_limit=None):
        status, values = self.solver.solve(
          assumptions=list(assumptions),
          time_limit=time_limit,
        )
        if status:
          self.model = [
            index if values[index] else -index
            for index in range(1, len(values))
          ]
        else:
          self.model = None
        return status

      def get_model(self):
        return self.model

      def delete(self):
        self.solver = None

    return CryptoSatAdapter(), "pycryptosat"

  from pysat.solvers import Solver

  candidates = [name]
  if name == "cadical":
    candidates = ["cadical195", "cadical153", "cadical103"]
  for candidate in candidates:
    try:
      return Solver(name=candidate), candidate
    except Exception:
      pass
  raise RuntimeError(f"no SAT backend is available from {candidates}")


def synthesize_gf2_rank_deficient_qubo(
    predicate: Callable[..., bool] | Sequence[bool],
    input_count: int,
    auxiliary_count: int,
    *,
    seed_auxiliary_colors: Sequence[int] | None = None,
    force_seed_first: bool = False,
    fixed_seed_rows: int = 0,
    maximum_seed_bit_flips: int | None = None,
    seed_mutable_coordinates: Sequence[int] | None = None,
    seed_coordinate_flip_limits: Mapping[int, int] | None = None,
    sat_solver: str = "cryptominisat",
    time_limit: float | None = None,
    maximum_iterations: int = 1000,
    basis_clause_batch: int = 4,
    exclude_auxiliary_coordinate_factor_normals: bool = False,
    minimum_mod2_quadratic_rank: int = 0,
    require_gf3_singularity: bool = False,
    minimum_mod3_quadratic_rank: int = 0,
    forbidden_gf3_normals: Sequence[Sequence[int]] = (),
    forbid_semantic_coordinate_aliases: bool = False,
    fixed_auxiliary_labels: Sequence[tuple[int, int, int]] = (),
    equal_label_rows: Sequence[tuple[int, int]] = (),
    normal_coordinate_permutations: Sequence[Sequence[int]] = (),
    lazy_trade_constraints: bool = False,
    initial_trade_hyperedges: Sequence[Sequence[int]] = (),
    trade_clause_batch: int = 1024,
    progress: Callable[[str, dict[str, int | float | str]], None] | None = None,
) -> FiniteFieldRankQuboResult:
  """Search GF(2)-singular witness transversals and check them over Q."""

  if input_count < 0 or auxiliary_count < 1:
    raise ValueError("input_count must be nonnegative and auxiliaries positive")
  if maximum_iterations < 1 or basis_clause_batch < 1:
    raise ValueError("iteration and basis-clause bounds must be positive")
  if trade_clause_batch < 1:
    raise ValueError("trade_clause_batch must be positive")
  if minimum_mod2_quadratic_rank not in (0, 2, 4):
    raise ValueError("minimum_mod2_quadratic_rank must be 0, 2, or 4")
  if minimum_mod3_quadratic_rank not in (0, 2, 4):
    raise ValueError("minimum_mod3_quadratic_rank must be 0, 2, or 4")
  if minimum_mod3_quadratic_rank and not require_gf3_singularity:
    raise ValueError("mod-3 quadratic rank requires GF(3) singularity")
  if fixed_seed_rows < 0:
    raise ValueError("fixed_seed_rows must be nonnegative")
  if maximum_seed_bit_flips is not None and maximum_seed_bit_flips < 0:
    raise ValueError("maximum_seed_bit_flips must be nonnegative")
  if seed_mutable_coordinates is not None and any(
      not 0 <= coordinate < auxiliary_count
      for coordinate in seed_mutable_coordinates
  ):
    raise ValueError("a mutable seed coordinate is outside the auxiliary cube")
  if seed_coordinate_flip_limits is not None and any(
      not 0 <= coordinate < auxiliary_count or limit < 0
      for coordinate, limit in seed_coordinate_flip_limits.items()
  ):
    raise ValueError("invalid per-coordinate seed flip limit")
  table = _predicate_table(predicate, input_count)
  true_rows = tuple(index for index, value in enumerate(table) if value)
  if not true_rows:
    raise ValueError("an empty relation needs no rank synthesis")
  if seed_auxiliary_colors is not None:
    if len(seed_auxiliary_colors) != 1 << input_count:
      raise ValueError("seed colors have the wrong length")
    if any(
        not 0 <= int(seed_auxiliary_colors[row]) < 1 << auxiliary_count
        for row in true_rows
    ):
      raise ValueError("a seed color is outside the auxiliary cube")

  variable_count = input_count + auxiliary_count
  coefficient_count = qubo_coefficient_count(variable_count)
  forbidden_gf3_normals = tuple(
    tuple(int(value) % 3 for value in normal)
    for normal in forbidden_gf3_normals
  )
  if any(len(normal) != coefficient_count for normal in forbidden_gf3_normals):
    raise ValueError("a forbidden GF(3) normal has the wrong dimension")
  if any(not any(normal) for normal in forbidden_gf3_normals):
    raise ValueError("the zero GF(3) normal cannot be forbidden")
  if len(true_rows) < coefficient_count - 1:
    return FiniteFieldRankQuboResult(
      "ansatz-unsat", input_count, auxiliary_count, None, (), 0,
      len(true_rows), 0, 0, 0, 0, 0, 0.0,
      "too few true rows for a quadratic facet",
    )
  started = perf_counter()
  solver, actual_solver = _make_solver(sat_solver)
  next_variable = 1
  clause_count = 0

  def new_variable() -> int:
    nonlocal next_variable
    result = next_variable
    next_variable += 1
    return result

  def add_clause(clause: Sequence[int]) -> None:
    nonlocal clause_count
    solver.add_clause(list(clause))
    clause_count += 1

  def add_and2(output: int, first: int, second: int) -> None:
    add_clause((-output, first))
    add_clause((-output, second))
    add_clause((output, -first, -second))

  def add_and_not2(output: int, first: int, second: int) -> None:
    """Encode ``output = first and not second``."""
    add_clause((-output, first))
    add_clause((-output, -second))
    add_clause((output, -first, second))

  def add_xor2(output: int, first: int, second: int) -> None:
    if hasattr(solver, "add_xor_clause"):
      nonlocal clause_count
      solver.add_xor_clause((output, first, second), False)
      clause_count += 1
      return
    add_clause((-first, -second, -output))
    add_clause((first, second, -output))
    add_clause((first, -second, output))
    add_clause((-first, second, output))

  def add_even_parity(literals: Sequence[int]) -> None:
    nonlocal clause_count
    values = tuple(literals)
    if not values:
      return
    if hasattr(solver, "add_xor_clause"):
      solver.add_xor_clause(values, False)
      clause_count += 1
      return
    if len(values) == 1:
      add_clause((-values[0],))
      return
    running = new_variable()
    add_xor2(running, values[0], values[1])
    for literal in values[2:]:
      following = new_variable()
      add_xor2(following, running, literal)
      running = following
    add_clause((-running,))

  label_variables = {
    (row, coordinate): new_variable()
    for row in true_rows
    for coordinate in range(auxiliary_count)
  }
  normal_variables = tuple(new_variable() for _ in range(coefficient_count))
  add_clause(normal_variables)
  ternary_normal_variables: tuple[tuple[int, int], ...] = ()
  if require_gf3_singularity:
    ternary_normal_variables = tuple(
      (new_variable(), new_variable())
      for _ in range(coefficient_count)
    )
    # Residues use the one-hot-with-zero code 0=(0,0), 1=(1,0), 2=(0,1).
    for one, two in ternary_normal_variables:
      add_clause((-one, -two))
    add_clause(tuple(
      variable
      for pair in ternary_normal_variables
      for variable in pair
    ))

  true_row_set = set(true_rows)
  if forbid_semantic_coordinate_aliases:
    # Exclude every modular null vector
    #   x_i z_j - x_k z_j = 0.
    # The identity is broken exactly when some selected witness has z_j=1
    # and distinguishes semantic coordinates i and k.  Compiling this whole
    # family costs auxiliary_count * C(input_count, 2) long clauses and no
    # coefficient variables or arithmetic circuit.
    semantic_rows = {
      row: tuple(
        (row >> (input_count - 1 - index)) & 1
        for index in range(input_count)
      )
      for row in true_rows
    }
    for coordinate in range(auxiliary_count):
      for semantic_coordinate in range(input_count):
        # Also exclude z_j = x_i z_j by requiring z_j=1 somewhere in
        # the x_i=0 half of the valid relation.
        add_clause(tuple(
          label_variables[row, coordinate]
          for row in true_rows
          if not semantic_rows[row][semantic_coordinate]
        ))
      for first, second in combinations(range(input_count), 2):
        add_clause(tuple(
          label_variables[row, coordinate]
          for row in true_rows
          if semantic_rows[row][first] != semantic_rows[row][second]
        ))
    for first in range(auxiliary_count):
      for second in range(auxiliary_count):
        if first == second:
          continue
        witnesses = []
        for row in true_rows:
          witness = new_variable()
          add_and_not2(
            witness,
            label_variables[row, first],
            label_variables[row, second],
          )
          witnesses.append(witness)
        # Exclude z_first = z_first*z_second.
        add_clause(tuple(witnesses))
  for row, coordinate, value in fixed_auxiliary_labels:
    if row not in true_row_set:
      raise ValueError("a fixed auxiliary label row must satisfy the predicate")
    if not 0 <= coordinate < auxiliary_count:
      raise ValueError("a fixed auxiliary coordinate is outside the cube")
    if value not in (0, 1):
      raise ValueError("a fixed auxiliary value must be Boolean")
    variable = label_variables[row, coordinate]
    add_clause((variable if value else -variable,))
  for first, second in equal_label_rows:
    if first not in true_row_set or second not in true_row_set:
      raise ValueError("equal-label rows must both satisfy the predicate")
    if first == second:
      continue
    for coordinate in range(auxiliary_count):
      add_even_parity((
        label_variables[first, coordinate],
        label_variables[second, coordinate],
      ))

  # Remove color translation and require every requested coordinate to occur.
  for coordinate in range(auxiliary_count):
    add_clause((-label_variables[true_rows[0], coordinate],))
    add_clause(tuple(
      label_variables[row, coordinate] for row in true_rows[1:]
    ))
  if fixed_seed_rows:
    if seed_auxiliary_colors is None:
      raise ValueError("fixed_seed_rows requires seed colors")
    count = min(fixed_seed_rows, len(true_rows))
    positions = tuple(sorted({
      round(index * (len(true_rows) - 1) / max(1, count - 1))
      for index in range(count)
    }))
    for position in positions:
      row = true_rows[position]
      color = int(seed_auxiliary_colors[row])
      for coordinate in range(auxiliary_count):
        variable = label_variables[row, coordinate]
        add_clause((
          variable if (color >> coordinate) & 1 else -variable,
        ))
  if maximum_seed_bit_flips is not None:
    if seed_auxiliary_colors is None:
      raise ValueError("maximum_seed_bit_flips requires seed colors")
    mutable_coordinates = (
      set(range(auxiliary_count))
      if seed_mutable_coordinates is None else set(seed_mutable_coordinates)
    )
    difference_literals = []
    for row in true_rows:
      color = int(seed_auxiliary_colors[row])
      for coordinate in range(auxiliary_count):
        variable = label_variables[row, coordinate]
        if coordinate not in mutable_coordinates:
          add_clause((
            variable if (color >> coordinate) & 1 else -variable,
          ))
          continue
        difference_literals.append(
          -variable if (color >> coordinate) & 1 else variable
        )
    if maximum_seed_bit_flips < len(difference_literals):
      from pysat.card import CardEnc, EncType

      cardinality = CardEnc.atmost(
        lits=difference_literals,
        bound=maximum_seed_bit_flips,
        top_id=next_variable - 1,
        encoding=EncType.seqcounter,
      )
      next_variable = max(next_variable, cardinality.nv + 1)
      for clause in cardinality.clauses:
        add_clause(clause)
  if seed_coordinate_flip_limits:
    if seed_auxiliary_colors is None:
      raise ValueError("seed flip limits require seed colors")
    from pysat.card import CardEnc, EncType

    for coordinate, limit in sorted(seed_coordinate_flip_limits.items()):
      literals = []
      for row in true_rows:
        color = int(seed_auxiliary_colors[row])
        variable = label_variables[row, coordinate]
        literals.append(
          -variable if (color >> coordinate) & 1 else variable
        )
      if limit >= len(literals):
        continue
      cardinality = CardEnc.atmost(
        lits=literals,
        bound=limit,
        top_id=next_variable - 1,
        encoding=EncType.seqcounter,
      )
      next_variable = max(next_variable, cardinality.nv + 1)
      for clause in cardinality.clauses:
        add_clause(clause)

  hyperedges = octahedral_trade_hyperedges(table, input_count)
  hyperedge_set = set(hyperedges)
  compiled_trade_hyperedges: set[tuple[int, int, int, int]] = set()

  def add_trade_hyperedge(edge: Sequence[int]) -> None:
    canonical = tuple(sorted(map(int, edge)))
    if len(canonical) != 4 or len(set(canonical)) != 4:
      raise ValueError("a trade hyperedge must contain four distinct rows")
    if canonical not in hyperedge_set:
      raise ValueError("an initial trade edge is not an exact octahedral trade")
    if canonical in compiled_trade_hyperedges:
      return
    syndrome_coordinates = []
    for coordinate in range(auxiliary_count):
      output = new_variable()
      labels = tuple(
        label_variables[row, coordinate] for row in canonical
      )
      if hasattr(solver, "add_xor_clause"):
        # One native parity equation is substantially smaller than a chain
        # of three Tseitin XORs.  This is the decisive representation for
        # dense 12-variable relations such as GF(2^4) multiplication.
        nonlocal clause_count
        solver.add_xor_clause((output, *labels), False)
        clause_count += 1
      else:
        first = new_variable()
        second = new_variable()
        add_xor2(first, labels[0], labels[1])
        add_xor2(second, first, labels[2])
        add_xor2(output, second, labels[3])
      syndrome_coordinates.append(output)
    add_clause(syndrome_coordinates)
    compiled_trade_hyperedges.add(canonical)

  if lazy_trade_constraints:
    for edge in initial_trade_hyperedges:
      add_trade_hyperedge(edge)
  else:
    for edge in hyperedges:
      add_trade_hyperedge(edge)

  # Coefficient order is constant, all linear terms, then lexicographic pairs.
  monomials: list[tuple[int, ...]] = [()]
  monomials.extend((index,) for index in range(variable_count))
  monomials.extend(
    (first, second)
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  assert len(monomials) == coefficient_count
  monomial_index = {
    monomial: index for index, monomial in enumerate(monomials)
  }

  normal_equalities: set[tuple[int, int]] = set()
  for permutation in normal_coordinate_permutations:
    if tuple(sorted(permutation)) != tuple(range(variable_count)):
      raise ValueError("a normal-coordinate map must be a permutation")
    for index, monomial in enumerate(monomials):
      image = tuple(sorted(permutation[coordinate] for coordinate in monomial))
      image_index = monomial_index[image]
      if index != image_index:
        normal_equalities.add(tuple(sorted((index, image_index))))
  for first, second in sorted(normal_equalities):
    add_even_parity((
      normal_variables[first],
      normal_variables[second],
    ))
    if require_gf3_singularity:
      for residue_coordinate in range(2):
        add_even_parity((
          ternary_normal_variables[first][residue_coordinate],
          ternary_normal_variables[second][residue_coordinate],
        ))

  pair_normal = {
    monomial: normal_variables[index]
    for index, monomial in enumerate(monomials)
    if len(monomial) == 2
  }
  if minimum_mod2_quadratic_rank >= 2:
    add_clause(tuple(pair_normal.values()))
  if minimum_mod2_quadratic_rank >= 4:
    # An alternating matrix over GF(2) has rank at least four exactly when
    # one of its 4x4 principal Pfaffians is nonzero.  The quadratic matrix of
    # a product of two affine forms has rank at most two, so this compactly
    # rejects the entire reducible-normal family that otherwise dominates
    # rank-253 candidates.
    nonzero_pfaffians = []
    for first, second, third, fourth in combinations(
        range(variable_count), 4
    ):
      products = []
      for left, right in (
          ((first, second), (third, fourth)),
          ((first, third), (second, fourth)),
          ((first, fourth), (second, third)),
      ):
        product_variable = new_variable()
        add_and2(
          product_variable,
          pair_normal[left],
          pair_normal[right],
        )
        products.append(product_variable)
      partial = new_variable()
      pfaffian = new_variable()
      add_xor2(partial, products[0], products[1])
      add_xor2(pfaffian, partial, products[2])
      nonzero_pfaffians.append(pfaffian)
    add_clause(tuple(nonzero_pfaffians))

  if exclude_auxiliary_coordinate_factor_normals:
    # A modular normal of the form z_j L or (1 + z_j)L creates a coordinate
    # hyperplane instead of a useful candidate facet.  In particular, the
    # latter vanishes on every lifted row with z_j = 1.  This is only a search
    # heuristic: reduction modulo two can factor even when the primitive
    # rational normal does not, so the option is deliberately not enabled by
    # default.
    for auxiliary_coordinate in range(auxiliary_count):
      coordinate = input_count + auxiliary_coordinate

      # Exclude q = z_j L: at least one coefficient of a monomial not
      # containing z_j must be nonzero.
      add_clause(tuple(
        normal_variables[index]
        for index, monomial in enumerate(monomials)
        if coordinate not in monomial
      ))

      # Exclude q = (1 + z_j)L.  Since q is quadratic, L is affine in all
      # variables other than z_j.  Such a factor is characterized by
      #   q_empty = q_j,
      #   q_i = q_{i,j}, and
      #   q_{i,k} = 0 for i,k != j.
      violations = [
        normal_variables[index]
        for index, monomial in enumerate(monomials)
        if len(monomial) == 2 and coordinate not in monomial
      ]
      constant_difference = new_variable()
      add_xor2(
        constant_difference,
        normal_variables[monomial_index[()]],
        normal_variables[monomial_index[(coordinate,)]],
      )
      violations.append(constant_difference)
      for other in range(variable_count):
        if other == coordinate:
          continue
        linear_difference = new_variable()
        pair = tuple(sorted((other, coordinate)))
        add_xor2(
          linear_difference,
          normal_variables[monomial_index[(other,)]],
          normal_variables[monomial_index[pair]],
        )
        violations.append(linear_difference)
      add_clause(tuple(violations))

  def add_mod3_operation(
      first: tuple[int, int],
      second: tuple[int, int],
      operation: Callable[[int, int], int],
  ) -> tuple[int, int]:
    def condition(pair: tuple[int, int], value: int) -> tuple[int, int]:
      one, two = pair
      if value == 0:
        return -one, -two
      if value == 1:
        return one, -two
      return -one, two

    following = (new_variable(), new_variable())
    add_clause((-following[0], -following[1]))
    for first_value in range(3):
      for second_value in range(3):
        antecedent = (
          condition(first, first_value)
          + condition(second, second_value)
        )
        result = operation(first_value, second_value) % 3
        for residue_coordinate in range(2):
          expected = result == residue_coordinate + 1
          conclusion = (
            following[residue_coordinate]
            if expected else -following[residue_coordinate]
          )
          add_clause(tuple(-literal for literal in antecedent)
                     + (conclusion,))
    return following

  def add_mod3_sum_zero(terms: Sequence[tuple[int, int]]) -> None:
    if not terms:
      return
    accumulator = terms[0]
    for term in terms[1:]:
      accumulator = add_mod3_operation(
        accumulator,
        term,
        lambda first, second: first + second,
      )
    add_clause((-accumulator[0],))
    add_clause((-accumulator[1],))

  if require_gf3_singularity:
    ternary_pair_normal = {
      monomial: ternary_normal_variables[index]
      for index, monomial in enumerate(monomials)
      if len(monomial) == 2
    }
    if minimum_mod3_quadratic_rank >= 2:
      add_clause(tuple(
        variable
        for pair in ternary_pair_normal.values()
        for variable in pair
      ))
    if minimum_mod3_quadratic_rank >= 4:
      nonzero_pfaffian_residues = []
      for first, second, third, fourth in combinations(
          range(variable_count), 4
      ):
        products = []
        for left, right in (
            ((first, second), (third, fourth)),
            ((first, third), (second, fourth)),
            ((first, fourth), (second, third)),
        ):
          products.append(add_mod3_operation(
            ternary_pair_normal[left],
            ternary_pair_normal[right],
            lambda left_value, right_value: left_value * right_value,
          ))
        # Pf(A[i,j,k,l]) = Aij*Akl - Aik*Ajl + Ail*Ajk.
        partial = add_mod3_operation(
          products[0],
          (products[1][1], products[1][0]),
          lambda left_value, right_value: left_value + right_value,
        )
        pfaffian = add_mod3_operation(
          partial,
          products[2],
          lambda left_value, right_value: left_value + right_value,
        )
        nonzero_pfaffian_residues.extend(pfaffian)
      add_clause(tuple(nonzero_pfaffian_residues))

  forbidden_nonzero_literals = [
    [] for _ in forbidden_gf3_normals
  ]
  fixed_false = fixed_true = 0
  if forbidden_gf3_normals:
    fixed_false = new_variable()
    fixed_true = new_variable()
    add_clause((-fixed_false,))
    add_clause((fixed_true,))

  for row in true_rows:
    semantic = tuple(
      (row >> (input_count - 1 - index)) & 1
      for index in range(input_count)
    )
    auxiliary_products: dict[tuple[int, int], int] = {}
    parity_terms = []
    ternary_terms: list[tuple[int, int]] = []
    monomial_activities: dict[int, int | None] = {}
    for coefficient_index, monomial in enumerate(monomials):
      normal = normal_variables[coefficient_index]
      fixed_zero = False
      dynamic = []
      for coordinate in monomial:
        if coordinate < input_count:
          if not semantic[coordinate]:
            fixed_zero = True
            break
        else:
          dynamic.append(label_variables[
            row, coordinate - input_count
          ])
      if fixed_zero:
        continue
      if not dynamic:
        monomial_activities[coefficient_index] = None
        parity_terms.append(normal)
        if require_gf3_singularity:
          ternary_terms.append(
            ternary_normal_variables[coefficient_index]
          )
        continue
      activity: int
      if len(dynamic) == 1:
        activity = dynamic[0]
      else:
        pair = tuple(sorted(dynamic))
        product_variable = auxiliary_products.get(pair)
        if product_variable is None:
          product_variable = new_variable()
          add_and2(product_variable, pair[0], pair[1])
          auxiliary_products[pair] = product_variable
        activity = product_variable
      monomial_activities[coefficient_index] = activity
      term = new_variable()
      add_and2(term, normal, activity)
      parity_terms.append(term)
      if require_gf3_singularity:
        ternary_term = (new_variable(), new_variable())
        add_and2(
          ternary_term[0],
          ternary_normal_variables[coefficient_index][0],
          activity,
        )
        add_and2(
          ternary_term[1],
          ternary_normal_variables[coefficient_index][1],
          activity,
        )
        ternary_terms.append(ternary_term)
    add_even_parity(parity_terms)
    if require_gf3_singularity:
      add_mod3_sum_zero(ternary_terms)
    for normal_index, forbidden_normal in enumerate(forbidden_gf3_normals):
      fixed_terms = []
      for coefficient_index, residue in enumerate(forbidden_normal):
        if not residue or coefficient_index not in monomial_activities:
          continue
        activity = monomial_activities[coefficient_index]
        if activity is None:
          fixed_terms.append(
            (fixed_true, fixed_false)
            if residue == 1 else (fixed_false, fixed_true)
          )
        else:
          fixed_terms.append(
            (activity, fixed_false)
            if residue == 1 else (fixed_false, activity)
          )
      if not fixed_terms:
        continue
      value = fixed_terms[0]
      for term in fixed_terms[1:]:
        value = add_mod3_operation(
          value,
          term,
          lambda first, second: first + second,
        )
      forbidden_nonzero_literals[normal_index].extend(value)

  for literals in forbidden_nonzero_literals:
    add_clause(tuple(literals))

  phases = []
  seed_assumptions = []
  if seed_auxiliary_colors is not None:
    for row in true_rows:
      color = int(seed_auxiliary_colors[row])
      for coordinate in range(auxiliary_count):
        variable = label_variables[row, coordinate]
        literal = variable if (color >> coordinate) & 1 else -variable
        phases.append(literal)
        seed_assumptions.append(literal)
  phases.extend(-variable for variable in normal_variables)
  phases.extend(
    -variable
    for pair in ternary_normal_variables
    for variable in pair
  )
  solver.set_phases(phases)

  full_rank_clauses = 0
  low_rank_clauses = 0
  sign_clauses = 0
  last_rank = 0
  best_rank = 0
  best_columns: tuple[tuple[int, ...], ...] = ()
  timed_out = False
  iterations_attempted = 0

  def color_columns(colors: dict[int, int]):
    columns = [[0] * (1 << input_count) for _ in range(auxiliary_count)]
    for row, color in colors.items():
      for coordinate in range(auxiliary_count):
        columns[coordinate][row] = (color >> coordinate) & 1
    return tuple(tuple(column) for column in columns)

  def label_change_clause(
      rows: Sequence[int], colors: dict[int, int]
  ) -> list[int]:
    return [
      (
        -label_variables[row, coordinate]
        if (colors[row] >> coordinate) & 1
        else label_variables[row, coordinate]
      )
      for row in rows
      for coordinate in range(auxiliary_count)
    ]

  try:
    for iteration in range(1, maximum_iterations + 1):
      iterations_attempted = iteration
      remaining = (
        None if time_limit is None
        else max(0.0, time_limit - (perf_counter() - started))
      )
      if remaining is not None and remaining <= 0:
        timed_out = True
        break
      assumptions = (
        seed_assumptions
        if force_seed_first and iteration == 1 and seed_assumptions else ()
      )
      if actual_solver == "pycryptosat":
        solved = solver.solve(
          assumptions=assumptions,
          time_limit=remaining,
        )
      else:
        solved = solver.solve(assumptions=assumptions)
      if solved is None:
        timed_out = True
        break
      if solved is False and assumptions:
        # The requested seed can have full GF(2) rank even though the global
        # modular-singularity problem is satisfiable.  Release only the seed.
        remaining = (
          None if time_limit is None
          else max(0.0, time_limit - (perf_counter() - started))
        )
        if remaining is not None and remaining <= 0:
          timed_out = True
          break
        if actual_solver == "pycryptosat":
          solved = solver.solve(time_limit=remaining)
        else:
          solved = solver.solve()
        if solved is None:
          timed_out = True
          break
      if solved is False:
        return FiniteFieldRankQuboResult(
          "gf2-ansatz-unsat", input_count, auxiliary_count, None, best_columns,
          iteration, best_rank, full_rank_clauses, low_rank_clauses,
          sign_clauses, next_variable - 1, clause_count,
          perf_counter() - started,
          f"{actual_solver} excluded every GF(2)-singular coloring",
        )
      model = {literal for literal in solver.get_model() if literal > 0}
      colors = {
        row: sum(
          1 << coordinate
          for coordinate in range(auxiliary_count)
          if label_variables[row, coordinate] in model
        )
        for row in true_rows
      }
      if lazy_trade_constraints:
        violated_trades = []
        for edge in hyperedges:
          syndrome = 0
          for row in edge:
            syndrome ^= colors[row]
          if not syndrome and edge not in compiled_trade_hyperedges:
            violated_trades.append(edge)
            if len(violated_trades) >= trade_clause_batch:
              break
        if violated_trades:
          for edge in violated_trades:
            add_trade_hyperedge(edge)
          if progress is not None:
            progress("lazy-trade-separation", {
              "elapsed": perf_counter() - started,
              "iteration": iteration,
              "violated_trades": len(violated_trades),
              "compiled_trades": len(compiled_trade_hyperedges),
              "sat_variables": next_variable - 1,
              "sat_clauses": clause_count,
            })
          continue
      features = []
      for row in true_rows:
        semantic = tuple(
          (row >> (input_count - 1 - index)) & 1
          for index in range(input_count)
        )
        auxiliary = tuple(
          (colors[row] >> coordinate) & 1
          for coordinate in range(auxiliary_count)
        )
        features.append(qubo_features(semantic + auxiliary))
      basis = _independent_row_indices(
        features, stop_at=coefficient_count
      )
      last_rank = len(basis)
      if last_rank < coefficient_count and last_rank > best_rank:
        best_rank = last_rank
        best_columns = color_columns(colors)
      if progress is not None:
        progress("gf2-rank-iteration", {
          "elapsed": perf_counter() - started,
          "iteration": iteration,
          "rational_rank": last_rank,
          "full_rank_clauses": full_rank_clauses,
          "low_rank_clauses": low_rank_clauses,
          "sign_clauses": sign_clauses,
          "sat_variables": next_variable - 1,
          "sat_clauses": clause_count,
        })
      if last_rank >= coefficient_count:
        # Several rational bases produce independent sound label cuts.
        import random

        bases = {tuple(sorted(basis))}
        generator = random.Random(iteration)
        attempts = 0
        while (
            len(bases) < basis_clause_batch
            and attempts < 4 * basis_clause_batch
        ):
          attempts += 1
          order = list(range(len(features)))
          generator.shuffle(order)
          candidate = _independent_row_indices(
            [features[index] for index in order],
            stop_at=coefficient_count,
          )
          if len(candidate) == coefficient_count:
            bases.add(tuple(sorted(order[index] for index in candidate)))
        for selected in bases:
          add_clause(label_change_clause(
            [true_rows[index] for index in selected], colors
          ))
        full_rank_clauses += len(bases)
        continue
      if last_rank < coefficient_count - 1:
        add_clause(label_change_clause(true_rows, colors))
        low_rank_clauses += 1
        continue
      normal = _one_dimensional_integer_nullspace([
        features[index] for index in basis
      ])
      assert normal is not None
      for candidate in (normal, tuple(-value for value in normal)):
        valid, columns = _verify_coefficients(
          table, input_count, auxiliary_count, candidate
        )
        if valid:
          return FiniteFieldRankQuboResult(
            "sat", input_count, auxiliary_count, _primitive(candidate),
            columns, iteration, last_rank, full_rank_clauses,
            low_rank_clauses, sign_clauses, next_variable - 1,
            clause_count, perf_counter() - started,
            "GF(2) rank synthesis and exact exhaustive verification passed",
          )
      add_clause(label_change_clause(
        [true_rows[index] for index in basis], colors
      ))
      sign_clauses += 1
    return FiniteFieldRankQuboResult(
      "unknown", input_count, auxiliary_count, None, best_columns,
      iterations_attempted, best_rank, full_rank_clauses, low_rank_clauses,
      sign_clauses, next_variable - 1, clause_count,
      perf_counter() - started,
      (
        "GF(2) rank-deficiency SAT call reached its time bound"
        if timed_out else
        "GF(2) rank-deficiency search reached its iteration bound"
      ),
    )
  finally:
    solver.delete()
