"""Bit-sliced counter outputs and honest three-port cascaded gate parities."""
from compiler.non_dyadic_count_packets import sum_planes


def counter_bits(a0, a1, b0, b1, wire):
    _low, u, v = sum_planes(a0, a1, b0, b1, wire)
    return u, v


def gate_specs():
    return tuple((kind, phase) for kind, width in (('and_uv', 2), ('and_uw', 2),
                 ('and_vw', 2), ('majority', 3)) for phase in range(1 << width))


def gate_output(u, v, wire, kind, phase, mask):
    inputs = {'and_uv': (u, v), 'and_uw': (u, wire), 'and_vw': (v, wire), 'majority': (u, v, wire)}
    if (kind not in inputs or type(phase) is not int or not 0 <= phase < 1 << len(inputs[kind])
            or type(mask) is not int or mask <= 0 or mask & (mask+1) or mask.bit_length() > 8192):
        raise ValueError('reviewed bounded cascaded gate truth required')
    parts = [truth ^ (mask if phase >> j & 1 else 0) for j, truth in enumerate(inputs[kind])]
    return ((parts[0] & parts[1]) if len(parts) == 2 else
            ((parts[0] & parts[1]) | (parts[0] & parts[2]) | (parts[1] & parts[2]))) & mask


def representatives(u, v, wire, mask, *, include_uv=True):
    """Twelve polarity representatives modulo free PARENT affine phases.

    AND(!u,w)=w XOR AND(u,w); w is a free parent-affine phase. Keep both
    polarities of w because they also introduce the NEWu/v truth. Majority
    complement-all changes only the output constant. No other symmetries
    are assumed; coefficients ties are not an objective of this frontend.
    """
    uv, uw, vw = u & v, u & wire, v & wire
    result = []
    if include_uv:
        result.extend(('and_uv', i, truth) for i, truth in enumerate(
            (uv, v ^ uv, u ^ uv, mask ^ u ^ v ^ uv)))
    result.extend((('and_uw', 0, uw), ('and_uw', 2, u ^ uw),
                   ('and_vw', 0, vw), ('and_vw', 2, v ^ vw)))
    majority = uv ^ uw ^ vw
    result.extend((('majority', 0, majority), ('majority', 1, majority ^ v ^ wire),
                   ('majority', 2, majority ^ u ^ wire), ('majority', 4, majority ^ u ^ v)))
    return result


def gated_profiles(u, v, mask):
    """Four classes with ANY affine Boolean second wire,not a finite bank.

    Complementing the unknown wire preserves its allowed class. A parent
    affine phase may also include that wire. These two facts reduce the
    twenty AND/MAJ polarities to the four profiles below,plus AND(u,v).
    """
    gray = u ^ v; uv = u & v
    return (('and_uw', 0, gray, u), ('and_vw', 0, gray, v),
            ('majority', 0, gray ^ uv, gray),
            ('majority', 1, gray ^ uv ^ v, gray ^ mask))
