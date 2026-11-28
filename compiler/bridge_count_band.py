"""Exact scalar reduction of non-dyadic(2,3)packets to the centered band.

On a complement-closed chart an affine count obeysS(x)+S(~x)=H.
If its decoded parity has a constant complement difference delta,its
possible counts lie in the scalar support below. Every nonconstant case
exceptH=6,delta=0 has the same parity as a shifted/reflected canonical
mod2 ormod3 carry. Thus verified modulo2/3GEOMETRY exclusions remove
those cases regardless of integer-height bounds or output multiplicity.
This conditional fixed-chart reduction is NOT an all-width compiler.
"""


def bridge_parity(value):
    if type(value) is not int or not 0 <= value <= 6:
        raise ValueError('integer bridge count0..6 required')
    return int(2 <= value <= 4)


def reduction_table():
    result = []
    for total in range(13):
        for delta in (0, 1):
            support = [s for s in range(7) if 0 <= total-s <= 6
                       and bridge_parity(s) ^ bridge_parity(total-s) == delta]
            labels = {bridge_parity(s) for s in support}
            row = dict(complement_sum=total, complement_difference=delta, scalar_support=support)
            if len(labels) <= 1:
                row.update(kind='constant_or_empty', label=next(iter(labels), None))
            elif total == 6 and delta == 0:
                row['kind'] = 'centered_bridge_only_unexcluded_case'
            else:
                found = None
                for divisor in (2, 3):
                    for sign in (1, -1):
                        for shift in range(-12, 13):
                            for flip in (0, 1):
                                if all((sign*s+shift) % divisor in (0, 1)
                                       and (((sign*s+shift)//divisor) & 1) ^ flip == bridge_parity(s)
                                       for s in support):
                                    found = dict(divisor=divisor, sign=sign, shift=shift, output_flip=flip)
                                    break
                            if found:break
                        if found:break
                    if found:break
                if found is None:
                    raise ValueError('noncentered bridge case escaped exact canonical-carry classification')
                row.update(kind='canonical_carry_geometry', transform=found)
            result.append(row)
    return result


def verify_centered_form(B, target, form):
    import numpy as np
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    if len(form) != A.shape[1] or any(type(v) is not int for v in form) or sum(map(abs, form)) >= 2**40:
        raise ValueError('aligned exact bounded bridge form required')
    values = A@np.asarray(form, dtype=np.int64)
    return bool(2*form[0]+sum(form[1:]) == 6 and np.all((0 <= values) & (values <= 6))
                and np.array_equal((2 <= values) & (values <= 4), np.asarray(target)))
