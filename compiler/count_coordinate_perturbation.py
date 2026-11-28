"""Free count-coordinate substitution A -> A+u-v on complete care.

A is a verified integer-affine count0..3, u,v are verified affine
Boolean readouts of the SAME existing ports. Range validation is exact
and bit-sliced. No physical output or search-derived helper is added.
"""


def perturb(low, high, u, v, full_mask):
    if (type(full_mask) is not int or full_mask <= 0 or full_mask & (full_mask+1)
            or full_mask.bit_length() > 8192
            or any(type(w) is not int or w < 0 or w & ~full_mask for w in (low, high, u, v))):
        raise ValueError('bounded complete care and literal packed0/1planes required')
    up, down = u & ~v, v & ~u
    if ((~low & ~high & down) | (low & high & up)) & full_mask:
        return None
    return ((low ^ u ^ v) & full_mask,
            (high ^ ((~low & down) | (low & up))) & full_mask)
