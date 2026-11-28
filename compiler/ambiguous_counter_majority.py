"""Alias-preserving P(S-2u-3v), followed by P(u+v+w-2z).

For S in 0..6 the first root always has a binary zero. At S=3 it
has TWO zeros, (u,v)=(1,0),(0,1). Majority is symmetric in those
ports, so BOTH aliases give the same total output parity u^v^z.
This is a local relation identity, not a complete modular leaf proof.
"""
from compiler.non_dyadic_count_packets import sum_planes, zero_codes


def scalar_parities(total, wire):
    """Replay every zero code; never select a convenient alias silently."""
    if type(total) is not int or not 0 <= total <= 6 or type(wire) is not int or wire not in (0, 1):
        raise ValueError('count0..6 and Boolean wire required')
    out = []
    for code in zero_codes(total, (2, 3)):
        u, v = code & 1, code >> 1
        z = int(u+v+wire >= 2)
        out.append((u, v, z, u ^ v ^ z))
    return tuple(out)


def signature(a0, a1, b0, b1, full_mask, *, include_counter_parity=True):
    """Return G,D with u^v^MAJ(u,v,w)=G XOR (D AND w).

    A,B are source-verified counts0..3. G=1[S>=2], D=1[2<=S<=4].
    At the ambiguous level S=3, both zero aliases have this signature.
    With include_counter_parity=False, return z alone. The two first
    outputs are then GENUINE helpers, still costing two physical variables.
    """
    if (type(full_mask) is not int or full_mask <= 0 or full_mask & (full_mask+1)
            or full_mask.bit_length() > 8192
            or type(include_counter_parity) is not bool
            or any(type(v) is not int or v < 0 or v & ~full_mask for v in (a0, a1, b0, b1))):
        raise ValueError('bounded packed count planes and complete row mask required')
    low, middle, high = sum_planes(a0, a1, b0, b1, 0)
    u = middle | (high & low)
    v = high
    G, D = (u | v) & full_mask, (u ^ v) & full_mask
    return G ^ (0 if include_counter_parity else D), D


def blocks(parent_ports, total_form, wire_form, remaining):
    """Literal topological blocks for a future ALL-alias leaf verifier.

    Do NOT pass these to the UNIQUE-binary sequential verifier. A positive
    search witness needs a separate proof replaying every first-root alias.
    """
    if (type(parent_ports) is not int or not 1 <= parent_ports <= 40
            or len(total_form) != parent_ports+1 or len(wire_form) != parent_ports+1
            or any(type(v) is not int for v in (*total_form, *wire_form))):
        raise ValueError('literal parent-only affine input forms required')
    result = [dict(form=list(total_form), weights=[2, 3]),
              dict(form=[*wire_form, 1, 1], weights=[2])]
    available = parent_ports+3
    for form in remaining:
        if len(form) != parent_ports+1 or any(type(v) is not int for v in form):
            raise ValueError('parent-only remaining count forms required')
        result.append(dict(form=[*form, *([0]*(available-parent_ports))], weights=[2]))
        available += 1
    return result
