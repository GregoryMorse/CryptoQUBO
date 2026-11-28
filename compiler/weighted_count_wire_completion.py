"""Exact one-readout completion for reviewed weighted root cells.

For fixed integer U and Boolean w, EVERY root output parity is G(U)^D(U)*w
on its allowed domain. This is not specific to adjacent output weights.
Eliminating the free physical affine phase therefore leaves linear GF2
equations in the wire's minor values and the retired-state selectors.
Boolean INTEGER heights remain a separate obligation. No coefficient cap
on the unknown affine readout is guessed, and no global compiler is proved.
"""
import numpy as np
from itertools import combinations_with_replacement
from compiler.non_dyadic_count_packets import zero_codes
from compiler.three_count_wire_completion import context, linear_space


def output_codes(total, weights):
    if tuple(weights) == (2, 4, 8):
        if type(total) is not int:
            raise ValueError('literal binary-counter count required')
        return (total//2,) if 0 <= total <= 15 else ()
    return zero_codes(total, weights)


def completion_context(problem, old):
    ctx = context(problem, old)
    size = len(ctx['rows'])
    # Test a spread of the complete chart before correlated adjacent rows.
    # This changes equation order only, never the completed feasible set.
    ctx['weighted_row_order'] = tuple(dict.fromkeys((
        *ctx['minor'], *range(0, size, max(1, size//128)), *range(size))))
    return ctx


def two_readout_root_weights():
    """Nonconstant centered output profiles for two counts + two readouts.

    Center of U=A+B+knownwire is7. Shift=(a+b-7)/2 requires a+b odd.
    If a+b>=11, S=U+freewire+shift stays in[2,a+b-1]. Every admissible
    two-output code then has odd parity. Independent old-state classes
    cannot have a nonzero retirement represented by that constant output.
    This is a finite reviewed alphabet, not an arbitrary-weight bound.
    """
    return tuple(w for w in combinations_with_replacement(range(2, 9), 2)
                 if sum(w) % 2 and sum(w) <= 9)


def word_with_wire_minor(space, minor_word, dimension):
    """Find ONE completion with these fixed wire minor bits, if any.

    This seeds Boolean heights using known readouts without enumerating the
    full affine space. A nontrivial old-selector kernel, if present, is not
    optimized here; callers must not treat a rejected seed as excluding all
    Boolean readouts. Returned words belong to the supplied full GF2 space.
    """
    if (space.get('status') != 'exact_GF2_affine_space'
            or type(dimension) is not int or not 1 <= dimension <= 49
            or type(minor_word) is not int or not 0 <= minor_word < 1 << dimension
            or len(space['nullspace']) > 64):
        raise ValueError('bounded full affine space and literal wire minor required')
    mask = (1 << dimension)-1; basis = {}
    for vector in space['nullspace']:
        low = vector & mask; full = vector
        while low:
            pivot = low.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (low, full); break
            row, change = basis[pivot]
            low ^= row; full ^= change
    low = (space['particular'] & mask) ^ minor_word
    word = space['particular']
    while low:
        entry = basis.get(low.bit_length()-1)
        if entry is None:
            return None
        low ^= entry[0]; word ^= entry[1]
    if word & mask != minor_word:
        raise ValueError('fixed-wire completion lost its requested minor')
    return word


def _profile(ctx, U, weights, shift):
    U = np.asarray(U)
    if ((len(weights) != 2 and tuple(weights) != (2, 4, 8))
            or any(type(v) is not int or not 2 <= v <= 8 for v in weights)
            or type(shift) is not int or not -20 <= shift <= 20
            or U.shape != (len(ctx['rows']),) or U.dtype.kind not in 'iu'
            or np.any((U < 0) | (U > 21))):
        raise ValueError('bounded exact total, integer shift and reviewed root weights required')
    profiles = {}
    # Small integer alphabet: avoid thousands of Python integer conversions
    # on every complete8192-row profile. Exact, not a sampling shortcut.
    present = np.flatnonzero(np.bincount(U.astype(np.int64, copy=False), minlength=22))
    for value in present:
        u = int(value)
        values = {}
        for w in (0, 1):
            codes = output_codes(u+w+shift, weights)
            if not codes:
                continue
            parity = {code.bit_count() & 1 for code in codes}
            if len(parity) != 1:
                raise ValueError('weighted root has conflicting zero parities')
            values[w] = next(iter(parity))
        if not values:
            return U, None, dict(status='exact_no_domain_completion_at_source_row',
                row=int(np.flatnonzero(U == u)[0]), U=u, weights=list(weights), shift=shift)
        if len(values) == 2:
            profiles[u] = (values[0], values[0] ^ values[1], None)
        else:
            forced = next(iter(values))
            profiles[u] = (values[forced], 0, forced)
    return U, profiles, None


def root_geometry(ctx, U, weights, *, shift=0, productive_only=False):
    """All affine-wire parity completions, with replayed XOR exclusions.

    A contradiction on an early prefix is already exact. A surviving affine
    solution space is returned ONLY after every complete-care row is checked.
    The wire's full integer heights have not yet been checked in that space.
    """
    if type(productive_only) is not bool:
        raise ValueError('literal productive-only flag required')
    U, profiles, failure = _profile(ctx, U, weights, shift)
    if failure is not None:
        return failure
    lookup = np.zeros((22, 2), dtype=np.int64)
    for u, (g, delta, _forced) in profiles.items():
        lookup[u] = (g, delta)
    G, D = lookup[U].T
    Gminor = sum(int(v) << j for j, v in enumerate(G[ctx['minor']]))
    Dminor = sum(int(v) << j for j, v in enumerate(D[ctx['minor']]))
    equations = [(ctx['center_row'], 1)]
    sources = [dict(kind='wire_center_parity')]
    order = ctx.get('weighted_row_order', tuple(range(len(U))))
    for checked, i in enumerate(order, 1):
        row, delta = ctx['rows'][i], ctx['delta'][i]
        wire = (row if D[i] else 0) ^ (row & Dminor)
        rhs = int(G[i]) ^ ((row & Gminor).bit_count() & 1)
        equations.append((wire | (delta << ctx['d']), rhs))
        sources.append(dict(kind='output_phase_eliminated', row=i))
        forced = profiles[int(U[i])][2]
        if forced is not None:
            equations.append((row, forced))
            sources.append(dict(kind='forced_wire', row=i))
        if checked % 64 and checked != len(order):
            continue
        result = linear_space(equations, ctx['d']+ctx['k'])
        if result['status'] == 'exact_GF2_contradiction':
            result['proof_sources'] = [sources[j] for j in result['proof_equation_indices']]
            break
        if productive_only:
            subsets = {result['particular'] >> ctx['d']}
            for vector in result['nullspace']:
                value = vector >> ctx['d']
                subsets |= {s ^ value for s in tuple(subsets)}
            if not any(s.bit_count() > len(weights) for s in subsets):
                result['status'] = f'exact_no{len(weights)+1}plus_old_subset_in_prefix'
                result['possible_old_subsets_in_prefix'] = sorted(subsets)
                break
    result.update(weights=list(weights), shift=shift, source_rows_checked=checked,
        equations=len(equations), coefficient_cap_imposed=False,
        scope='THIS fixed count total/reviewed weighted root; ANY centered integer-affine Boolean readout, free phase and old subset.')
    if result['status'] == 'exact_GF2_affine_space':
        if checked != len(U):
            raise ValueError('surviving space did not check every source row')
        subsets = {result['particular'] >> ctx['d']}
        for vector in result['nullspace']:
            value = vector >> ctx['d']
            subsets |= {s ^ value for s in tuple(subsets)}
        result['possible_old_subsets'] = sorted(subsets)
        result['productive_old_subsets'] = [s for s in sorted(subsets) if s.bit_count() > len(weights)]
    return result


def root_witness(ctx, U, weights, word, *, shift=0):
    U, _profiles, failure = _profile(ctx, U, weights, shift)
    if failure is not None:
        return None
    d, problem, old = ctx['d'], ctx['problem'], ctx['old']
    if type(word) is not int or not 0 <= word < 1 << (d+ctx['k']):
        raise ValueError('aligned literal completion word required')
    selected = [j for j in range(ctx['k']) if word >> (d+j) & 1]
    if len(selected) <= len(weights):
        return None
    minor = np.asarray([word >> j & 1 for j in range(d)], dtype=np.int64)
    values = problem['C'] @ minor
    if np.any((values != 0) & (values != 1)):
        return None
    wire = problem['numerator'] @ minor
    if 2*wire[0]+sum(wire[1:]) != 1:
        return None
    S = U+values+shift
    parities = {}
    for s in set(map(int, S)):
        codes = output_codes(s, weights)
        if not codes:
            return None
        parity = {code.bit_count() & 1 for code in codes}
        if len(parity) != 1:
            raise ValueError('weighted root lost unique output parity')
        parities[s] = next(iter(parity))
    output = np.asarray([parities[int(s)] for s in S], dtype=np.int64)
    target = old[:, selected].sum(axis=1) % 2
    phase = problem['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
    if np.any(output ^ target ^ (problem['A'] @ phase % 2)):
        return None
    return dict(wire_form=list(map(int, wire)), selected=selected,
                affine_delta=list(map(int, phase)))
