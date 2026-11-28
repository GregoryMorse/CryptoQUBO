"""Exact integer-affine shear between two valid labels of one count mask.

If S'=S+2R, their Boolean count outputs obey z'=z+R on the complete
source care. The integer root is unchanged before idempotence:
S'-2z'=S-2z. This is not a bijection of the entire Boolean cube.
"""
import numpy as np


def coefficients(old, new):
    if (len(old) != len(new) or not 2 <= len(old) <= 49
            or any(type(v) is not int for v in (*old, *new))
            or max(sum(map(abs, old)), sum(map(abs, new))) >= 2**20):
        raise ValueError('aligned bounded exact integer count forms required')
    if any((a-b) % 2 for a, b in zip(old, new)):
        raise ValueError('same coefficient parities INCLUDING the constant required')
    return [(b-a)//2 for a, b in zip(old, new)]


def transition(B, old, new):
    B = np.asarray(B)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or B.shape[1]+1 != len(old)
            or np.any((B != 0) & (B != 1))):
        raise ValueError('bounded aligned complete Boolean source care required')
    R = coefficients(old, new)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B.astype(np.int64)))
    S, T, delta = [A@np.asarray(f, dtype=np.int64) for f in (old, new, R)]
    if np.any((S < 0) | (S > 3) | (T < 0) | (T > 3)):
        raise ValueError('both count labels must be in0..3 on the complete supplied care')
    if not np.array_equal(S+2*delta, T) or not np.array_equal(S//2+delta, T//2):
        raise ValueError('integer-affine count label shear failed full-care replay')
    return dict(R_coefficients=R, complete_rows=len(B),
        R_care_range=[int(np.min(delta)), int(np.max(delta))],
        output_alphabet=[0, 1], inverse='z=z_prime-R(parent)',
        integer_root_identity='S_prime-2*z_prime=S-2*z with S_prime=S+2R,z_prime=z+R',
        unimodular_triangular_integer_shear=True,
        whole_Boolean_cube_bijection_NOT_claimed=True)
