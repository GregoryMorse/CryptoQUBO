"""Exact arithmetic quotient of repeated order-two JOINT decoder columns.

This preserves the two affine residue decoders uniformly. It does NOT say a
quadratic energy survives elimination of the original coordinates.
"""


def quotient(decoder, core_bits, axes):
    axes = tuple(sorted(axes)); m = decoder['modulus']
    L = list(decoder['left_weights']); R = list(decoder['right_weights'])
    if (len(L) != len(R) or not 1 <= core_bits <= len(L)
            or len(axes) < 2 or len(set(axes)) != len(axes)
            or any(type(i) is not int or not 0 <= i < core_bits for i in axes)):
        raise ValueError('distinct core axes and aligned affine decoders required')
    column = (L[axes[0]] % m, R[axes[0]] % m)
    if (column == (0, 0) or any(2*v % m for v in column)
            or any((L[i] % m, R[i] % m) != column for i in axes)):
        raise ValueError('equal nonzero joint columns of order two required')
    retained = tuple(i for i in range(core_bits) if i not in axes)
    reduced = dict(decoder)
    reduced['left_weights'] = [L[i] for i in retained] + [column[0]] + L[core_bits:]
    reduced['right_weights'] = [R[i] for i in retained] + [column[1]] + R[core_bits:]
    return reduced, dict(kind='order_two_parity',source_core_bits=core_bits, core_bits=len(retained)+1,
        retained_core_axes=retained, parity_axes=axes, joint_order_two_column=column,
        free_high_bits=len(L)-core_bits,
        affine_offsets_preserved=True,
        argument='v has order two, so sum(z_i*v)=(XOR_i z_i)*v modulo m; both joint columns and both offsets are retained.',
        QUBO_feasibility_or_degree_preservation_NOT_claimed=True)


def linear_quotient(decoder,core_bits,axes,direction):
    """Quotient by one even-weight kernel direction, not just a pair merge."""
    # Reuse all exact joint-column/order-two checks; keep only one kernel
    # direction instead of collapsing the whole block to its parity.
    _,checked=quotient(decoder,core_bits,axes);axes=checked['parity_axes']
    if(type(direction)is not int or not 0<direction<1<<len(axes)
       or direction.bit_count()%2):
        raise ValueError('nonzero even-weight kernel direction required')
    pivot=axes[direction.bit_length()-1]
    mixed=tuple(a for i,a in enumerate(axes)if direction>>i&1 and a!=pivot)
    retained=tuple(i for i in range(core_bits)if i!=pivot)
    reduced=dict(decoder)
    for side in('left','right'):
        W=decoder[side+'_weights'];reduced[side+'_weights']=[W[i]for i in retained]+list(W[core_bits:])
    return reduced,dict(kind='even_kernel_linear',source_core_bits=core_bits,
        core_bits=core_bits-1,retained_core_axes=retained,source_block_axes=axes,
        kernel_direction=direction,eliminated_axis=pivot,xor_pivot_into_axes=mixed,
        free_high_bits=checked['free_high_bits'],affine_offsets_preserved=True,
        argument='XOR the pivot into the other supported columns, then remove it. An even kernel direction preserves total parity and hence both order-two affine decoder sums.',
        QUBO_feasibility_or_degree_preservation_NOT_claimed=True)


def project_word(word, mapping):
    n = mapping['source_core_bits']
    if type(word) is not int or not 0 <= word < 1 << n:
        raise ValueError('literal source core word required')
    kept = mapping['retained_core_axes']
    if mapping.get('kind')=='even_kernel_linear':
        pivot=(word>>mapping['eliminated_axis'])&1;mixed=set(mapping['xor_pivot_into_axes'])
        return sum((((word>>old)&1)^(pivot if old in mixed else 0))<<new
                   for new,old in enumerate(kept))
    parity = sum((word >> i) & 1 for i in mapping['parity_axes']) & 1
    return sum(((word >> old) & 1) << new for new, old in enumerate(kept)) | (parity << len(kept))


def decode(word, decoder):
    return tuple((decoder[s+'_offset'] + sum(int(v)*((word >> i) & 1)
                 for i, v in enumerate(decoder[s+'_weights']))) % decoder['modulus']
                 for s in ('left', 'right'))
