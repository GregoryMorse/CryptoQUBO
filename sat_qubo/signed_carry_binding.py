"""Exact signed carry binding for a single affine integer equality."""

from collections import defaultdict
from itertools import combinations

from .block_multiplication_qubo import (
    _bounded_unsigned_weights, _ported_weighted_equality,
)


def signed_binary_digits(value):
    """Return sparse (column, sign) pairs in nonadjacent binary form."""
    sign = -1 if value < 0 else 1
    value = abs(value)
    bit = 0
    while value:
        if value & 1:
            digit = 2 - (value & 3)
            yield bit, digit * sign
            value -= digit
        value >>= 1
        bit += 1


def _affine_range(constant, terms):
    terms = tuple(terms)
    return (constant + sum(min(0, v) for v in terms),
            constant + sum(max(0, v) for v in terms))


def _split_slice(columns, start, stop):
    dense = defaultdict(int)
    for i in range(start, stop):
        for key, val in columns[i].items():
            dense[key] += val << (i - start)
    constant = dense.pop(None, 0)
    return constant, tuple((key, val) for key, val in dense.items() if val)


def _encode_interval(value, weights):
    if not 0 <= value <= sum(weights):
        raise ValueError("carry is outside its certified interval")
    if not weights:
        return ()
    top = int(value >= 1 << (len(weights) - 1))
    low = value - top * weights[-1]
    return (*((low >> bit) & 1 for bit in range(len(weights)-1)), top)


def _bound_bases(lo, hi, balanced):
    weights = _bounded_unsigned_weights(hi - lo)
    basis = [(lo, weights)]
    if balanced and weights:
        # Complementing selected bits shifts the origin but does not
        # change the represented integer interval.
        for pivot in (hi, min(hi, max(lo, 0)), (lo + hi) // 2):
            bits = _encode_interval(pivot - lo, weights)
            item = pivot, tuple(-w if b else w for w, b in zip(weights, bits))
            if item not in basis:
                basis.append(item)
    return basis


def carry_plan(terms, constant, coefficient_cap, *, max_block_bits=3, direct_degree=12,
               balanced=False):
    """Choose a partition into cap-safe signed squares and carry-save fallbacks.

    At cut t the exact carry is low_sum/2**t, equivalently -high_sum
    on any solution. Intersect their interval hulls. The intervals are
    conservative and sufficient; existence of integer carries in a block
    chain is itself equivalent to the whole affine equality.
    """
    if not 1 <= max_block_bits <= 6 or not 0 <= direct_degree <= 32:
        raise ValueError("bounded signed-carry partition required")
    combined = defaultdict(int)
    for key, value in terms:
        if key is None:
            raise ValueError("None is reserved for the affine constant")
        combined[key] += value
    combined[None] = constant
    columns = []
    for key, value in combined.items():
        for i, sign in signed_binary_digits(value):
            if len(columns) <= i:
                columns.extend({} for _ in range(i + 1 - len(columns)))
            columns[i][key] = sign
    width = len(columns)
    if not width:
        return ()
    intervals = [(0, 0)]
    prefix = defaultdict(int)
    lower = upper = 0
    hmin, hmax = _affine_range(constant, (v for key, v in combined.items() if key is not None))
    for bit in range(1, width):
        for key, val in columns[bit-1].items():
            delta = val << (bit-1)
            if key is None:
                lower += delta
                upper += delta
                hmin -= delta
                hmax -= delta
            else:
                p0, p1 = prefix[key], prefix[key] + delta
                s0, s1 = combined[key] - p0, combined[key] - p1
                lower += min(0, p1) - min(0, p0)
                upper += max(0, p1) - max(0, p0)
                hmin += min(0, s1) - min(0, s0)
                hmax += max(0, s1) - max(0, s0)
            prefix[key] += delta
        scale = 1 << bit
        minimum = max(-((-lower) // scale), -(hmax // scale))
        maximum = min(upper // scale, -(hmin // scale))
        if minimum > maximum:
            return None
        intervals.append((minimum, maximum))
    intervals.append((0, 0))
    bases = [_bound_bases(lo, hi, balanced) for lo, hi in intervals]

    frontier = {0: [((0, 0, 0), ())]}
    for stop in range(1, width + 1):
        destination = [None] * len(bases[stop])
        for start in range(max(0, stop - max_block_bits), stop):
            base = 1 << (stop - start)
            c, row = _split_slice(columns, start, stop)
            for (old_rank, old_blocks), (origin, incoming) in zip(frontier[start], bases[start]):
                for j, (end, outgoing) in enumerate(bases[stop]):
                    shift = c + origin - base * end
                    coeffs = [v for _, v in row] + list(incoming) + [-base*w for w in outgoing]
                    # Two incident equality links can add at most two to
                    # a dedicated operand port's binary diagonal.
                    direct = (len(coeffs) + 1 <= direct_degree
                              and all(max(abs(v*v + 2*shift*v), abs(v*v + 2*shift*v + 2))
                                      <= coefficient_cap for v in coeffs)
                              and all(2*abs(x*y) <= coefficient_cap
                                      for x, y in combinations(coeffs, 2)))
                    signed_mass = sum(sum(1 for _ in signed_binary_digits(v)) for v in coeffs)
                    work = len(outgoing) + len(coeffs) + (0 if direct else 2 * signed_mass)
                    pairs = len(coeffs) * (len(coeffs)-1)//2 if direct else 4 * signed_mass
                    rank = tuple(a+b for a, b in zip(old_rank, (work, pairs, 1)))
                    block = dict(start=start, stop=stop, base=base, constant=c, terms=row,
                                 carry_in_origin=origin, carry_out_origin=end,
                                 carry_in_weights=incoming, carry_out_weights=outgoing,
                                 direct=direct)
                    proposal = rank, (*old_blocks, block)
                    if destination[j] is None or rank < destination[j][0]:
                        destination[j] = proposal
        frontier[stop] = destination
    return frontier[width][0][1]


def encode_signed_carry(value, origin, weights):
    lower = origin + sum(min(0, w) for w in weights)
    bits = _encode_interval(value - lower, [abs(w) for w in weights])
    return tuple(b ^ int(w < 0) for w, b in zip(weights, bits))


def add_signed_carry(circuit, blocks):
    """Append nonnegative atoms and deterministic carry-witness operations."""
    if blocks is None:
        circuit.builder.offset += 1
        return dict(direct_blocks=0, fallback_blocks=0, carry_bits=0, inconsistent=True)
    carry = ()
    direct_count = total_carry = 0
    for b in blocks:
        output = tuple(circuit.builder.auxiliary("sbc") for _ in b["carry_out_weights"])
        total_carry += len(output)
        base = b["base"]
        c = b["constant"] + b["carry_in_origin"] - base * b["carry_out_origin"]
        row = (*b["terms"], *zip(carry, b["carry_in_weights"]),
               *((wire, -base*w) for wire, w in zip(output, b["carry_out_weights"])))
        circuit.builder.operations.append((
            "signed_block_carry", b["terms"], b["constant"], base,
            carry, b["carry_in_weights"], b["carry_in_origin"],
            output, b["carry_out_weights"], b["carry_out_origin"],
        ))
        if b["direct"]:
            direct_count += 1
            circuit.builder.square(((circuit.use(wire), weight) for wire, weight in row), c)
        else:
            _ported_weighted_equality(
                circuit, [(wire, v) for wire, v in row if v > 0],
                [(wire, -v) for wire, v in row if v < 0],
                left_constant=max(c, 0), right_constant=max(-c, 0),
            )
        carry = output
    return dict(direct_blocks=direct_count, fallback_blocks=len(blocks)-direct_count,
                carry_bits=total_carry, inconsistent=False)
