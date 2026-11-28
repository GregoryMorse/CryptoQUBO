"""Bit-sliced binary count packets and exact fast GF2 membership.

Early rejection at a missing leading pivot is valid for MEMBERSHIP only.
It must NOT replace canonical coset reduction,which needs lower pivots too.
"""


def gray_sum_two_counts_plus_bit(a0, a1, b0, b1, wire):
    carry = (a0 & b0) ^ (a0 & wire) ^ (b0 & wire)
    low_output = a1 ^ b1 ^ carry
    high_output = (a1 & b1) ^ (a1 & carry) ^ (b1 & carry)
    return low_output ^ high_output


def coordinates_if_in_span(basis, value):
    provenance = 0
    while value:
        entry = basis.get(value.bit_length()-1)
        if entry is None:
            return None
        value ^= entry[0]
        provenance ^= entry[1]
    return provenance
