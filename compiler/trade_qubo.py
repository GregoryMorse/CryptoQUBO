"""Coefficient-free auxiliary candidates from quadratic moment trades.

For a Boolean predicate, an ideal existential QUBO chooses one lifted row
``(x, z(x))`` above every true semantic row.  Four Boolean rows with the same
degree-two moments form an *octahedral trade*.  If one side of such a trade is
chosen as zero witnesses while the other side contains a false semantic row,
nonnegativity is impossible.

At auxiliary width ``m`` the trade survives exactly when the XOR of its four
auxiliary colors is zero.  Consequently every encoding induces an
``m``-bit coloring in which every obstructing four-row hyperedge has nonzero
XOR.  This module constructs that coefficient-free relaxation:

* width zero is exact trade avoidance;
* width one is a GF(2) linear system and is solved by Gaussian elimination;
* larger widths are small SAT instances containing XOR gates and one
  nonzero-syndrome clause per trade.

SAT returns candidate auxiliary Boolean functions, not automatically a QUBO:
higher signed circuits can still exclude a coloring.  UNSAT is nevertheless a
sound lower bound, because every compiled trade is an exact moment identity.
The implementation applies to arbitrary Boolean truth tables, not only range
predicates.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
from typing import Callable, Mapping, Sequence


BitRow = tuple[int, ...]
FourRowSide = tuple[int, int, int, int]
FourRowTrade = tuple[FourRowSide, FourRowSide]

__all__ = [
  "OneBitTradeInconsistency",
  "TradeSyndromeColoring",
  "boolean_quadratic_four_row_trades",
  "find_trade_syndrome_coloring",
  "minimum_trade_syndrome_width",
  "octahedral_invalid_trade_side",
  "octahedral_trade_hyperedges",
  "one_bit_trade_inconsistency_core",
  "verify_trade_syndrome_coloring",
]


def _predicate_table(
  predicate: Callable[..., bool] | Sequence[bool], input_count: int
) -> tuple[bool, ...]:
  if callable(predicate):
    return tuple(
      bool(predicate(*row))
      for row in product((0, 1), repeat=input_count)
    )
  table = tuple(bool(value) for value in predicate)
  if len(table) != 1 << input_count:
    raise ValueError("predicate table must contain exactly 2**input_count rows")
  return table


@lru_cache(maxsize=1)
def _even_four_mask_isometries() -> tuple[tuple[int, ...], ...]:
  """Return the 48 intersection isometries of even four-point subsets."""

  complementary_pairs = (
    (0b0011, 0b1100),
    (0b0101, 0b1010),
    (0b0110, 0b1001),
  )
  mappings = []
  even_masks = tuple(mask for mask in range(16) if mask.bit_count() % 2 == 0)
  for pair_permutation in permutations(range(3)):
    for flips in product((0, 1), repeat=3):
      mapping = [-1] * 16
      mapping[0] = 0
      mapping[15] = 15
      for source_index, source_pair in enumerate(complementary_pairs):
        target_pair = complementary_pairs[pair_permutation[source_index]]
        flip = flips[source_index]
        mapping[source_pair[0]] = target_pair[flip]
        mapping[source_pair[1]] = target_pair[1 - flip]
      candidate = tuple(mapping)
      if any(
        (first & second).bit_count()
        != (candidate[first] & candidate[second]).bit_count()
        for first in even_masks
        for second in even_masks
      ):
        raise AssertionError("invalid even-subset intersection isometry")
      mappings.append(candidate)
  return tuple(mappings)


@lru_cache(maxsize=None)
def boolean_quadratic_four_row_trades(
  input_count: int,
) -> tuple[FourRowTrade, ...]:
  """Enumerate every nontrivial four-versus-four quadratic moment trade.

  Four distinct Boolean rows have even support in every coordinate precisely
  when they form an affine two-plane over GF(2).  Applying each of the 48
  octahedral intersection isometries to the coordinate support masks produces
  every alternative four-row side with identical constant, linear, and
  quadratic moments.  Duplicate orientations are removed canonically.

  The catalogue sizes for three through six inputs are 1, 20, 260, and 2,800.
  Enumeration is intended for small exact synthesis instances; the number of
  affine planes itself grows exponentially with ``input_count``.
  """

  if input_count < 0:
    raise ValueError("input_count must be nonnegative")
  if input_count < 3:
    return ()
  limit = 1 << input_count
  planes: set[FourRowSide] = set()
  for first in range(1, limit):
    for second in range(first + 1, limit):
      linear = tuple(sorted((0, first, second, first ^ second)))
      if (first, second) != (linear[1], linear[2]):
        continue
      for base in range(limit):
        plane = tuple(sorted(base ^ direction for direction in linear))
        if base == plane[0]:
          planes.add(plane)

  trades: set[FourRowTrade] = set()
  for zero_side in planes:
    masks = tuple(
      sum(
        ((zero_side[row] >> coordinate) & 1) << row
        for row in range(4)
      )
      for coordinate in range(input_count)
    )
    for mapping in _even_four_mask_isometries():
      image = [0, 0, 0, 0]
      for coordinate, mask in enumerate(masks):
        mapped = mapping[mask]
        if mapped < 0:
          raise AssertionError("an affine plane produced an odd support mask")
        for row in range(4):
          image[row] |= ((mapped >> row) & 1) << coordinate
      invalid_side = tuple(sorted(image))
      if len(set(invalid_side)) != 4 or invalid_side == zero_side:
        continue
      trades.add(tuple(sorted((zero_side, invalid_side))))
  return tuple(sorted(trades))


@lru_cache(maxsize=None)
def _hyperedges_for_table(
  table: tuple[bool, ...], input_count: int,
  care: tuple[bool, ...] | None = None,
) -> tuple[FourRowSide, ...]:
  if care is None:
    care = (True,) * len(table)
  if len(care) != len(table):
    raise ValueError("care table must align with the predicate table")
  if any(value and not cared for value, cared in zip(table, care)):
    raise ValueError("every true predicate row must be cared")
  true_rows = frozenset(index for index, value in enumerate(table) if value)
  if len(true_rows) < 4 or len(true_rows) == len(table):
    return ()

  # Generate only affine planes wholly contained in the relation.  The older
  # implementation first generated every quadratic trade on the ambient
  # cube, which becomes prohibitive at eight variables even when the relation
  # itself has very few true rows.  Every four-row side of a Boolean
  # quadratic moment trade is an affine GF(2) plane, so completing triples by
  # XOR is exact and relation-sensitive.
  true_planes: set[FourRowSide] = set()
  for first, second, third in combinations(sorted(true_rows), 3):
    fourth = first ^ second ^ third
    if (
        fourth in true_rows
        and fourth not in (first, second, third)
    ):
      true_planes.add(tuple(sorted((first, second, third, fourth))))

  hyperedges: set[FourRowSide] = set()
  for zero_side in true_planes:
    masks = tuple(
      sum(
        ((zero_side[row] >> coordinate) & 1) << row
        for row in range(4)
      )
      for coordinate in range(input_count)
    )
    for mapping in _even_four_mask_isometries():
      image = [0, 0, 0, 0]
      for coordinate, mask in enumerate(masks):
        mapped = mapping[mask]
        if mapped < 0:
          raise AssertionError("an affine plane produced an odd support mask")
        for row in range(4):
          image[row] |= ((mapped >> row) & 1) << coordinate
      invalid_side = tuple(sorted(image))
      if (
          len(set(invalid_side)) == 4
          and invalid_side != zero_side
          and all(care[row] for row in invalid_side)
          and not frozenset(invalid_side) <= true_rows
      ):
        hyperedges.add(zero_side)
        break
  return tuple(sorted(hyperedges))


def octahedral_trade_hyperedges(
  predicate: Callable[..., bool] | Sequence[bool], input_count: int, *,
  care_mask: Callable[..., bool] | Sequence[bool] | None = None,
) -> tuple[FourRowSide, ...]:
  """Return true-row quadruples whose zero XOR leaves an invalid trade."""

  if input_count < 0:
    raise ValueError("input_count must be nonnegative")
  table = _predicate_table(predicate, input_count)
  care = (
    None if care_mask is None else _predicate_table(care_mask, input_count)
  )
  return _hyperedges_for_table(table, input_count, care)


def octahedral_invalid_trade_side(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  zero_side: Sequence[int],
) -> FourRowSide | None:
  """Return an invalid side with the same quadratic moments, if one exists."""

  table = _predicate_table(predicate, input_count)
  side = tuple(sorted(int(row) for row in zero_side))
  if (
      len(side) != 4
      or len(set(side)) != 4
      or side[0] < 0
      or side[-1] >= len(table)
      or not all(table[row] for row in side)
  ):
    raise ValueError("zero_side must contain four distinct true rows")
  masks = tuple(
    sum(
      ((side[row] >> coordinate) & 1) << row
      for row in range(4)
    )
    for coordinate in range(input_count)
  )
  for mapping in _even_four_mask_isometries():
    image = [0, 0, 0, 0]
    for coordinate, mask in enumerate(masks):
      mapped = mapping[mask]
      if mapped < 0:
        return None
      for row in range(4):
        image[row] |= ((mapped >> row) & 1) << coordinate
    alternative = tuple(sorted(image))
    if (
        len(set(alternative)) == 4
        and alternative != side
        and not all(table[row] for row in alternative)
    ):
      return alternative
  return None


@dataclass(frozen=True)
class TradeSyndromeColoring:
  """A SAT result for the coefficient-free octahedral trade layer.

  ``colors`` is aligned with the complete semantic truth table.  False rows
  carry ``-1``; true rows carry an integer in ``0..2**width-1``.
  """

  status: str
  input_count: int
  width: int
  colors: tuple[int, ...]
  hyperedges: tuple[FourRowSide, ...]
  sat_variables: int = 0
  sat_clauses: int = 0
  message: str = ""


@dataclass(frozen=True)
class OneBitTradeInconsistency:
  """A human-checkable odd XOR dependency among four-row trades."""

  hyperedge_indices: tuple[int, ...]
  semantic_rows: tuple[int, ...]


def one_bit_trade_inconsistency_core(
  hyperedges: Sequence[Sequence[int]],
) -> OneBitTradeInconsistency | None:
  """Return an odd edge dependency proving one color bit impossible.

  Every one-bit trade constraint has the form ``XOR(edge labels) = 1``.
  An odd collection whose incidence vectors XOR to zero proves ``0 = 1``.
  Gaussian elimination tracks the originating edge set, making the returned
  core independently checkable without SAT or floating-point arithmetic.
  """

  rows = tuple(sorted({int(row) for edge in hyperedges for row in edge}))
  position = {row: index for index, row in enumerate(rows)}
  pivots: dict[int, tuple[int, int, int]] = {}
  for edge_index, raw_edge in enumerate(hyperedges):
    mask = 0
    for row in raw_edge:
      mask ^= 1 << position[int(row)]
    rhs = 1
    provenance = 1 << edge_index
    while mask:
      pivot = mask.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = (mask, rhs, provenance)
        break
      other_mask, other_rhs, other_provenance = pivots[pivot]
      mask ^= other_mask
      rhs ^= other_rhs
      provenance ^= other_provenance
    else:
      if rhs:
        indices = tuple(
          index for index in range(len(hyperedges))
          if (provenance >> index) & 1
        )
        semantic_rows = tuple(sorted({
          int(row) for index in indices for row in hyperedges[index]
        }))
        if not (len(indices) & 1):
          raise AssertionError("inconsistent trade core must contain odd edges")
        incidence = set()
        for index in indices:
          for row in hyperedges[index]:
            row = int(row)
            if row in incidence:
              incidence.remove(row)
            else:
              incidence.add(row)
        if incidence:
          raise AssertionError("trade core incidence did not cancel")
        return OneBitTradeInconsistency(indices, semantic_rows)
  return None


def _one_bit_gaussian_coloring(
  table: tuple[bool, ...],
  input_count: int,
  hyperedges: tuple[FourRowSide, ...],
) -> TradeSyndromeColoring:
  inconsistency = one_bit_trade_inconsistency_core(hyperedges)
  if inconsistency is not None:
    return TradeSyndromeColoring(
      "unsat", input_count, 1, (), hyperedges,
      len({row for edge in hyperedges for row in edge}), len(hyperedges),
      "GF(2) Gaussian elimination proved the trade system inconsistent; "
      f"odd dependency uses {len(inconsistency.hyperedge_indices)} trades "
      f"and {len(inconsistency.semantic_rows)} semantic rows",
    )

  true_rows = tuple(index for index, value in enumerate(table) if value)
  semantic_index = {row: index for index, row in enumerate(true_rows)}
  count = len(true_rows)
  augmented = 1 << count
  equations = [
    sum(1 << semantic_index[row] for row in edge) | augmented
    for edge in hyperedges
  ]
  # Translating every color by one preserves four-way XOR.  Fixing the first
  # true row to zero removes that harmless global complement symmetry.
  if true_rows:
    equations.append(1)

  pivots: dict[int, int] = {}
  variable_mask = augmented - 1
  for equation in equations:
    row = equation
    while row & variable_mask:
      pivot = (row & variable_mask).bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = row
        break
      row ^= pivots[pivot]
    else:
      if row & augmented:
        return TradeSyndromeColoring(
          "unsat", input_count, 1, (), hyperedges,
          count, len(equations),
          "GF(2) Gaussian elimination proved the trade system inconsistent",
        )

  # Reduce above and below every pivot, then set all free variables to zero.
  for pivot in sorted(pivots):
    for other in tuple(pivots):
      if other != pivot and ((pivots[other] >> pivot) & 1):
        pivots[other] ^= pivots[pivot]
  assignment = 0
  for pivot, row in pivots.items():
    if row & augmented:
      assignment |= 1 << pivot
  colors = [-1] * (1 << input_count)
  for row, index in semantic_index.items():
    colors[row] = (assignment >> index) & 1
  result = TradeSyndromeColoring(
    "sat", input_count, 1, tuple(colors), hyperedges,
    count, len(equations), "solved by GF(2) Gaussian elimination",
  )
  if not verify_trade_syndrome_coloring(table, result)[0]:
    raise AssertionError("Gaussian trade coloring failed verification")
  return result


def find_trade_syndrome_coloring(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  width: int,
  *,
  sat_solver: str = "cadical195",
  rref_symmetry_breaking: bool = False,
  fixed_colors: Mapping[int, int] | None = None,
  rref_syndrome_pairs: Sequence[tuple[int, int]] | None = None,
  conflict_budget: int | None = None,
) -> TradeSyndromeColoring:
  """Find auxiliary colors breaking every octahedral trade.

  Width one uses only Gaussian elimination.  Widths two and above use SAT,
  with three binary XOR gates per color coordinate and one final clause saying
  that each hyperedge syndrome is nonzero.

  If ``rref_symmetry_breaking`` is true, the auxiliary truth columns are
  required to be the reduced-row-echelon basis of their span.  This removes
  the full ``GL(width, 2)`` output-coordinate symmetry, not merely coordinate
  permutations.  It is sound when searching for a full-rank width-``width``
  coloring; in particular, it is sound at the first width after a proved
  smaller-width UNSAT result.
  """

  if input_count < 0:
    raise ValueError("input_count must be nonnegative")
  if width < 0:
    raise ValueError("width must be nonnegative")
  if conflict_budget is not None and conflict_budget < 1:
    raise ValueError("conflict_budget must be positive")
  if width < 2 and (
      rref_symmetry_breaking
      or fixed_colors is not None
      or rref_syndrome_pairs is not None
  ):
    raise ValueError(
      "SAT symmetry/seed options require a coloring width of at least two"
    )
  table = _predicate_table(predicate, input_count)
  if fixed_colors is not None:
    for semantic_row, color in fixed_colors.items():
      if (
          not 0 <= int(semantic_row) < len(table)
          or not table[int(semantic_row)]
      ):
        raise ValueError("fixed colors must name true semantic rows")
      if not 0 <= int(color) < 1 << width:
        raise ValueError("a fixed color is outside the requested width")
  if rref_syndrome_pairs is not None:
    for pair in rref_syndrome_pairs:
      if (
          len(pair) != 2
          or pair[0] == pair[1]
          or any(
            not 0 <= int(row) < len(table) or not table[int(row)]
            for row in pair
          )
      ):
        raise ValueError(
          "RREF syndrome pairs must contain two distinct true rows"
        )
  hyperedges = _hyperedges_for_table(table, input_count)
  if width == 0:
    status = "sat" if not hyperedges else "unsat"
    colors = tuple(0 if value else -1 for value in table) if status == "sat" else ()
    return TradeSyndromeColoring(
      status, input_count, 0, colors, hyperedges, 0, 0,
      "no obstructing trade" if status == "sat" else "an uncolored trade remains",
    )
  if width == 1:
    return _one_bit_gaussian_coloring(table, input_count, hyperedges)

  try:
    from pysat.solvers import Solver
  except ImportError as error:  # pragma: no cover - environment dependent
    raise RuntimeError(
      "python-sat is required for trade colorings wider than one bit"
    ) from error
  true_rows = tuple(index for index, value in enumerate(table) if value)
  variables = {
    (row, coordinate): 1 + index * width + coordinate
    for index, row in enumerate(true_rows)
    for coordinate in range(width)
  }
  next_variable = 1 + len(variables)
  clause_count = 0
  solver = Solver(name=sat_solver)

  def add_clause(clause: Sequence[int]) -> None:
    nonlocal clause_count
    solver.add_clause(list(clause))
    clause_count += 1

  def xor2(output: int, first: int, second: int) -> None:
    add_clause((-first, -second, -output))
    add_clause((first, second, -output))
    add_clause((first, -second, output))
    add_clause((-first, second, output))

  try:
    if true_rows:
      for coordinate in range(width):
        add_clause((-variables[true_rows[0], coordinate],))
    if fixed_colors is not None:
      for semantic_row, color in fixed_colors.items():
        for coordinate in range(width):
          variable = variables[int(semantic_row), coordinate]
          value = (int(color) >> coordinate) & 1
          add_clause((variable if value else -variable,))
    if rref_symmetry_breaking and true_rows and width:
      if len(true_rows) - 1 < width:
        return TradeSyndromeColoring(
          "unsat", input_count, width, (), hyperedges,
          next_variable - 1, clause_count,
          "too few nonfixed true rows for a full-rank coloring",
        )
      # The first true row is already the all-zero color.  Regard every
      # auxiliary coordinate as a row vector over the remaining true rows and
      # force those vectors into reduced row echelon form.  Each coordinate
      # receives exactly one pivot; pivots increase with the coordinate.
      pivot_positions = tuple(true_rows[1:])
      pivots: list[list[int]] = []
      for coordinate in range(width):
        coordinate_pivots = list(range(
          next_variable,
          next_variable + len(pivot_positions),
        ))
        next_variable += len(pivot_positions)
        pivots.append(coordinate_pivots)
        add_clause(coordinate_pivots)
        for first_index in range(len(coordinate_pivots)):
          for second_index in range(first_index + 1, len(coordinate_pivots)):
            add_clause((
              -coordinate_pivots[first_index],
              -coordinate_pivots[second_index],
            ))
        for position, pivot in enumerate(coordinate_pivots):
          pivot_row = pivot_positions[position]
          add_clause((-pivot, variables[pivot_row, coordinate]))
          for other_coordinate in range(width):
            if other_coordinate != coordinate:
              add_clause((
                -pivot,
                -variables[pivot_row, other_coordinate],
              ))
          for earlier_row in pivot_positions[:position]:
            add_clause((
              -pivot,
              -variables[earlier_row, coordinate],
            ))
      for coordinate in range(width - 1):
        for first_position, first_pivot in enumerate(pivots[coordinate]):
          for second_pivot in pivots[coordinate + 1][:first_position + 1]:
            add_clause((-first_pivot, -second_pivot))
    if rref_syndrome_pairs is not None and width:
      if len(rref_syndrome_pairs) < width:
        return TradeSyndromeColoring(
          "unsat", input_count, width, (), hyperedges,
          next_variable - 1, clause_count,
          "too few pair syndromes for a full-rank coloring",
        )
      syndromes: list[list[int]] = []
      for first_row, second_row in rref_syndrome_pairs:
        coordinate_syndromes = []
        for coordinate in range(width):
          syndrome = next_variable
          next_variable += 1
          xor2(
            syndrome,
            variables[int(first_row), coordinate],
            variables[int(second_row), coordinate],
          )
          coordinate_syndromes.append(syndrome)
        syndromes.append(coordinate_syndromes)
      syndrome_pivots: list[list[int]] = []
      for coordinate in range(width):
        coordinate_pivots = list(range(
          next_variable,
          next_variable + len(syndromes),
        ))
        next_variable += len(syndromes)
        syndrome_pivots.append(coordinate_pivots)
        add_clause(coordinate_pivots)
        for first_index in range(len(coordinate_pivots)):
          for second_index in range(first_index + 1, len(coordinate_pivots)):
            add_clause((
              -coordinate_pivots[first_index],
              -coordinate_pivots[second_index],
            ))
        for position, pivot in enumerate(coordinate_pivots):
          add_clause((-pivot, syndromes[position][coordinate]))
          for other_coordinate in range(width):
            if other_coordinate != coordinate:
              add_clause((
                -pivot,
                -syndromes[position][other_coordinate],
              ))
          for earlier_position in range(position):
            add_clause((
              -pivot,
              -syndromes[earlier_position][coordinate],
            ))
      for coordinate in range(width - 1):
        for first_position, first_pivot in enumerate(
            syndrome_pivots[coordinate]
        ):
          for second_pivot in syndrome_pivots[coordinate + 1][
              :first_position + 1
          ]:
            add_clause((-first_pivot, -second_pivot))
    for edge in hyperedges:
      parity = []
      for coordinate in range(width):
        first_xor = next_variable
        second_xor = next_variable + 1
        output = next_variable + 2
        next_variable += 3
        xor2(
          first_xor,
          variables[edge[0], coordinate],
          variables[edge[1], coordinate],
        )
        xor2(
          second_xor,
          first_xor,
          variables[edge[2], coordinate],
        )
        xor2(output, second_xor, variables[edge[3], coordinate])
        parity.append(output)
      add_clause(parity)
    if conflict_budget is None:
      solved = solver.solve()
    else:
      solver.conf_budget(conflict_budget)
      solved = solver.solve_limited(expect_interrupt=True)
    if solved is None:
      return TradeSyndromeColoring(
        "unknown", input_count, width, (), hyperedges,
        next_variable - 1, clause_count,
        f"{sat_solver} exhausted its conflict budget",
      )
    if not solved:
      return TradeSyndromeColoring(
        "unsat", input_count, width, (), hyperedges,
        next_variable - 1, clause_count,
        f"{sat_solver} proved the trade-coloring CNF UNSAT",
      )
    model = {literal for literal in solver.get_model() if literal > 0}
    colors = [-1] * (1 << input_count)
    for row in true_rows:
      colors[row] = sum(
        (1 << coordinate)
        for coordinate in range(width)
        if variables[row, coordinate] in model
      )
    result = TradeSyndromeColoring(
      "sat", input_count, width, tuple(colors), hyperedges,
      next_variable - 1, clause_count,
      f"constructed with {sat_solver}",
    )
    verified, message = verify_trade_syndrome_coloring(table, result)
    if not verified:
      raise AssertionError(message)
    return result
  finally:
    solver.delete()


def verify_trade_syndrome_coloring(
  predicate: Callable[..., bool] | Sequence[bool],
  coloring: TradeSyndromeColoring,
) -> tuple[bool, str]:
  """Verify semantic alignment and every nonzero XOR hyperedge exactly."""

  if coloring.status != "sat":
    return False, "coloring is not SAT"
  table = _predicate_table(predicate, coloring.input_count)
  if len(coloring.colors) != len(table):
    return False, "color vector has the wrong length"
  limit = 1 << coloring.width
  for row, value in enumerate(table):
    color = coloring.colors[row]
    if value and not 0 <= color < limit:
      return False, f"true row {row} has an invalid color"
    if not value and color != -1:
      return False, f"false row {row} unexpectedly has a color"
  expected = octahedral_trade_hyperedges(table, coloring.input_count)
  if coloring.hyperedges != expected:
    return False, "hyperedge catalogue does not match the predicate"
  for edge in coloring.hyperedges:
    syndrome = 0
    for row in edge:
      syndrome ^= coloring.colors[row]
    if syndrome == 0:
      return False, f"trade {edge} has zero syndrome"
  return True, "verified"


def minimum_trade_syndrome_width(
  predicate: Callable[..., bool] | Sequence[bool],
  input_count: int,
  maximum_width: int,
  *,
  sat_solver: str = "cadical195",
) -> TradeSyndromeColoring:
  """Return the first SAT trade coloring up to ``maximum_width``."""

  if maximum_width < 0:
    raise ValueError("maximum_width must be nonnegative")
  last = None
  for width in range(maximum_width + 1):
    result = find_trade_syndrome_coloring(
      predicate, input_count, width, sat_solver=sat_solver
    )
    last = result
    if result.status == "sat":
      return result
  if last is None:  # pragma: no cover - guarded by validation above
    raise AssertionError("missing trade-coloring result")
  return last
