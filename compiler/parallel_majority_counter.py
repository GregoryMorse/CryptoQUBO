"""Four-port alias-safe counter with two parallel majority outputs.

P(S-2u-3v)+P(u+v+w1-2z1)+P(u+v+w2-2z2) has output parity
D*(1^w1^w2), D=1[2<=S<=4]. All aliases at S3 agree.
An XOR of two affine Boolean readouts need NOT itself be integer-affine
Boolean. Screen its GF2 geometry,then replay the TWO individual heights.
"""
from itertools import combinations_with_replacement
import time
import numpy as np
from compiler.ambiguous_counter_majority import signature
from compiler.non_dyadic_count_packets import zero_codes
from compiler.gated_affine_readout import geometry


def scalar_zeros(total, w1, w2):
    if (type(total) is not int or not 0 <= total <= 6
            or any(type(w) is not int or w not in (0, 1) for w in (w1, w2))):
        raise ValueError('count0..6 and two Boolean readouts required')
    return tuple((u, v, int(u+v+w1 >= 2), int(u+v+w2 >= 2))
        for code in zero_codes(total, (2, 3)) for u, v in [(code & 1, code >> 1)])


def parity_mask(a0, a1, b0, b1, full):
    return signature(a0, a1, b0, b1, full)[1]


def minor_word(ctx, truth):
    return sum((truth >> r & 1) << j for j, r in enumerate(ctx['minor']))


def validate_anchor(ctx, anchor):
    rows = len(ctx['rows']); p = ctx['problem']
    if type(anchor) is not int or anchor < 0 or anchor.bit_length() > rows:
        raise ValueError('literal physical-affine anchor required')
    word = minor_word(ctx, anchor)
    if ((word & ctx['center_row']).bit_count() & 1) != 1:
        raise ValueError('anchor must have odd complement-center parity')
    if any(((row & word).bit_count() & 1) != (anchor >> i & 1) for i, row in enumerate(ctx['rows'])):
        raise ValueError('anchor is not physical-GF2-affine on complete care')
    return word


def screen(ctx, D, anchor, *, minimum_retired=5):
    validate_anchor(ctx, anchor)
    # T=w1^w2 has even center; W=T^anchor has odd center. W is a
    # virtual PARITY expression,not an integer-affine Boolean wire.
    result = geometry(ctx, D ^ (D & anchor), D, minimum_retired=minimum_retired)
    result['scope'] = ('THIS D mask; ANY physical-GF2-affine even-center T. '
        'VirtualW=T^anchor need NOT have0/1integer heights. '
        'Four physical cell outputs charged; individual readout-pair fit deferred.')
    return result


def prepare_pairs(ctx, wires, anchor):
    validate_anchor(ctx, anchor); n = ctx['problem']['A'].shape[1]-1
    if not 1 <= len(wires) <= 320:
        raise ValueError('bounded source-verified pair readout bank required')
    checked = []
    for wire in wires:
        form = tuple(wire['form'])
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**40 or 2*form[0]+sum(form[1:]) != 1):
            raise ValueError('literal centered affineBoolean readout required')
        values = ctx['problem']['A'] @ np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('pair readout failed complete-care INTEGER Boolean heights')
        truth = sum(int(v) << i for i, v in enumerate(values))
        if truth != wire['truth']:
            raise ValueError('pair readout packed truth differs from literal form')
        checked.append(dict(form=list(form), truth=truth, minor=minor_word(ctx, truth)))
    seeds = {}; am = minor_word(ctx, anchor); mask = (1 << ctx['d'])-1
    for i, j in combinations_with_replacement(range(len(checked)), 2):
        for flip in (0, 1):
            word = checked[i]['minor'] ^ checked[j]['minor'] ^ am ^ (mask if flip else 0)
            seeds.setdefault(word, (i, j, flip))
    return dict(wires=checked, seeds=seeds, anchor=anchor,
        scope='all pairs WITH repetition and complements in THIS verified finite bank')


def minor_projection(space, dimension):
    if (space['status'] != 'exact_GF2_affine_space' or not 1 <= dimension <= 49
            or len(space['nullspace']) > 64):
        raise ValueError('bounded full parity space required')
    mask = (1 << dimension)-1; basis = {}; kernel = []
    for original in space['nullspace']:
        low, vector = original & mask, original
        while low:
            pivot = low.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (low, vector); break
            row, change = basis[pivot]; low ^= row; vector ^= change
        if not low and vector:
            kernel.append(vector)
    if len(kernel) > 8 or len(basis)+len(kernel) != len(space['nullspace']):
        raise ValueError('bounded independent old-selector kernel required')
    return dict(basis=basis, kernel=kernel, mask=mask, particular=space['particular'])


def completions(projected, minor):
    if type(minor) is not int or not 0 <= minor <= projected['mask']:
        raise ValueError('literal aligned minor word required')
    low = (projected['particular'] & projected['mask']) ^ minor
    word = projected['particular']
    while low:
        entry = projected['basis'].get(low.bit_length()-1)
        if entry is None:
            return ()
        low ^= entry[0]; word ^= entry[1]
    result = [word]
    for vector in projected['kernel']:
        result += [w ^ vector for w in tuple(result)]
    if any(w & projected['mask'] != minor for w in result):
        raise ValueError('projected completion changed its minor word')
    return tuple(result)


def pair_witness(ctx, D, bank, minor, word, *, minimum_retired=5):
    if minor not in bank['seeds'] or word & ((1 << ctx['d'])-1) != minor:
        raise ValueError('source-verified pair seed and aligned completion required')
    selected = [j for j in range(ctx['k']) if word >> (ctx['d']+j) & 1]
    if len(selected) < minimum_retired:
        return None
    i, j, flip = bank['seeds'][minor]; first, second = bank['wires'][i], bank['wires'][j]
    full = (1 << len(ctx['rows']))-1
    T = first['truth'] ^ second['truth'] ^ (full if flip else 0)
    W = T ^ bank['anchor']
    if minor_word(ctx, W) != minor or any(
            ((row & minor).bit_count() & 1) != (W >> r & 1) for r, row in enumerate(ctx['rows'])):
        raise ValueError('XOR-pair virtual parity failed full-care replay')
    output = D ^ (D & T)
    values = np.asarray([output >> r & 1 for r in range(len(ctx['rows']))], dtype=np.int64)
    target = ctx['old'][:, selected].sum(axis=1) % 2
    p = ctx['problem']; phase = p['numerator'] @ (target[ctx['minor']] ^ values[ctx['minor']]) % 2
    if np.any(target ^ values ^ (p['A'] @ phase % 2)):
        raise ValueError('known pair completion failed exact output phase identity')
    second_form = second['form']
    if flip:
        second_form = [1-second_form[0], *[-v for v in second_form[1:]]]
    return dict(wire_forms=[first['form'], second_form], selected=selected,
        affine_delta=list(map(int, phase)), all_individual_integer_Boolean_heights_verified=True,
        virtual_parity_NOT_assumed_integer_affine_Boolean=True,
        full_care_output_phase_verified=True, completion_word=word)


def fit_pairs(ctx, D, bank, space, *, seconds=3, minimum_retired=5):
    if not .1 <= seconds <= 10:
        raise ValueError('finite pair-intersection budget required')
    started = time.monotonic(); mapping = minor_projection(space, ctx['d'])
    result = dict(status='bounded_known_pair_intersection_NOT_infeasibility', witness=None,
        seeds_checked=0, seeds_declared=len(bank['seeds']), complete_finite_seed_bank=False)
    for minor in bank['seeds']:
        if time.monotonic()-started >= seconds:
            break
        result['seeds_checked'] += 1
        for word in completions(mapping, minor):
            old_count = (word >> ctx['d']).bit_count()
            if old_count < minimum_retired or (result['witness'] is not None
                    and old_count <= len(result['witness']['selected'])):
                continue
            found = pair_witness(ctx, D, bank, minor, word, minimum_retired=minimum_retired)
            if found is not None:
                result['witness'] = found
                if old_count == ctx['k']:
                    return dict(result, status='exact_known_readout_pair_found',
                                maximum_possible_retirement_in_THIS_cell_reached=True,
                                seconds=time.monotonic()-started)
    else:
        result.update(status='exact_no_pair_in_THIS_finite_readout_bank', complete_finite_seed_bank=True)
    if result['witness'] is not None:
        result['status'] = 'exact_known_readout_pair_found'
    return dict(result, seconds=time.monotonic()-started)


def blocks(parent_ports, total_form, wire_forms, remaining):
    if (type(parent_ports) is not int or not 1 <= parent_ports <= 40
            or len(wire_forms) != 2 or any(len(f) != parent_ports+1 for f in (total_form, *wire_forms, *remaining))
            or any(type(v) is not int for f in (total_form, *wire_forms, *remaining) for v in f)):
        raise ValueError('literal parent-only affine forms required')
    result = [dict(form=list(total_form), weights=[2, 3]),
              dict(form=[*wire_forms[0], 1, 1], weights=[2]),
              dict(form=[*wire_forms[1], 1, 1, 0], weights=[2])]
    available = parent_ports+4
    for form in remaining:
        result.append(dict(form=[*form, *([0]*(available-parent_ports))], weights=[2])); available += 1
    return result
