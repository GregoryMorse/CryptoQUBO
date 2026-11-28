"""Exact conditional TWO-new-count geometry,then integer range recovery.

Fix d=a XORb. Q(a) XORQ(b)=Q(d) XORcross(a,d),linear in a.
Project cross outside the supplied old-count span. Enumerate the COMPLETE
remaining a-nullspace (including zero-selector directions),not one arbitrary
representative per selector. Exact syndrome BFS prices retained counts.
Only d is restricted to a declared finite grammar;no all-d claim is made.
"""
from itertools import combinations
import time
import numpy as np
from compiler.one_new_count_geometry import geometry
from compiler.count_cell_mixed_cover import count_distances
from compiler.two_count_clique_linearization import pair_rows, clique, cross_columns, linear_family
from compiler.integer_count_range import fit
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def difference_bank(forms, n):
    masks = sorted({sum((int(a)&1) << i for i, a in enumerate(f[1:])) for f in forms})
    seen = set()
    for a in masks:
        if a and a not in seen:
            seen.add(a)
            yield a, 'known_count_mask'
    for a, b in combinations(masks, 2):
        d = a ^ b
        if d and d not in seen:
            seen.add(d)
            yield d, 'two_known_count_mask_difference'
    # Small coordinate shells are declared separately;not all2**n masks.
    original = tuple(sorted(seen))
    for d in original:
        for i in range(n):
            value = d ^ (1 << i)
            if value and value not in seen:
                seen.add(value)
                yield value, 'known_difference_radius1'


def prepare(B, target, forms):
    g = geometry(B, target, forms, retained=1)
    if g['status'] != 'one_new_count_quadratic_signature_prepared':
        raise ValueError('target inside quadratic care span required for conditional count pair')
    old_space = BinarySpan(tuple(g['old']))
    basis = tuple(old_space.basis[p][0] for p in sorted(old_space.basis))
    rank = len(basis)
    if not 2 <= rank <= 18:
        raise ValueError('bounded retained count-syndrome BFS required')
    coordinate = BinarySpan(basis)
    codes = [coordinate.reduce(c)[1] for c in g['old']]
    representatives = {}
    for i, code in enumerate(codes):
        if not code:
            continue
        score = lambda j: (max(map(abs, g['forms'][j])), sum(map(abs, g['forms'][j])), g['forms'][j])
        if code not in representatives or score(i) < score(representatives[code]):
            representatives[code] = i
    generators = sorted(representatives)
    if len(generators) > 64:
        raise ValueError('finite retained count-generator budget required')
    distances, words = count_distances(generators, rank)
    return dict(g=g, old_space=old_space, coordinate=coordinate, codes=codes,
        generators=generators, representatives=representatives, distances=distances, words=words,
        rows=pair_rows(g['q'], g['n']), rank=rank)


def family(bank, difference, *, maximum_kernel_rank=16):
    g, rows = bank['g'], bank['rows']
    if (type(difference) is not int or not 0 < difference < 1 << g['n']
            or type(maximum_kernel_rank) is not int or not 0 <= maximum_kernel_rank <= 16):
        raise ValueError('literal nonzero conditional parity difference required')
    C = cross_columns(rows, difference)
    T = g['wanted'] ^ clique(rows, difference)
    outside = [bank['old_space'].reduce(v)[0] for v in C]
    solution = linear_family(outside, bank['old_space'].reduce(T)[0])
    if solution is None:
        return dict(status='exact_THIS_difference_geometry_empty', candidates=[], complete=True)
    particular, kernel = solution
    if len(kernel) > maximum_kernel_rank:
        return dict(status='conditional_nullspace_guard_NOT_exclusion', candidates=[], complete=False,
                    full_nullspace_rank=len(kernel))
    def syndrome(a):
        value = T
        for i, c in enumerate(C):
            if a >> i & 1:
                value ^= c
        rem, code = bank['coordinate'].reduce(value)
        if rem:
            raise ValueError('conditional complete-nullspace solution left retained syndrome span')
        return code
    initial = syndrome(particular)
    shifts = [syndrome(particular ^ v) ^ initial for v in kernel]
    count = 1 << len(kernel)
    masks = np.zeros(count, dtype=np.uint64)
    syndromes = np.zeros(count, dtype=np.uint32)
    masks[0], syndromes[0] = particular, initial
    used = 1
    for v, code in zip(kernel, shifts):
        masks[used:2*used] = masks[:used] ^ np.uint64(v)
        syndromes[used:2*used] = syndromes[:used] ^ np.uint32(code)
        used *= 2
    scores = bank['distances'][syndromes]
    good = np.flatnonzero((scores <= 4) & (masks < (masks ^ np.uint64(difference))))
    candidates = []
    for j in good:
        a, code = int(masks[j]), int(syndromes[j])
        b = a ^ difference
        word = int(bank['words'][code])
        selected = [bank['representatives'][bank['generators'][i]] for i in range(len(bank['generators'])) if word >> i & 1]
        if len(selected) != int(scores[j]):
            raise ValueError('conditional count price lost exact BFS witness')
        actual = clique(rows, a) ^ clique(rows, b)
        for i in selected:
            actual ^= g['old'][i]
        if actual != g['wanted']:
            raise ValueError('conditional parity candidate failed exact whole quotient identity')
        candidates.append(dict(a=a, b=b, selected_old_indices=selected, retained_count_states=len(selected),
                               physical_count_outputs=2+len(selected)))
    return dict(status='exact_complete_THIS_difference_geometry', candidates=candidates, complete=True,
                full_nullspace_rank=len(kernel), all_nullspace_words_enumerated=count,
                minimum_retained_count_states=int(scores.min()))


def price_image(bank, difference):
    """Price ALL full-nullspace words via their exact retained-syndrome image.

    Zero-syndrome null directions remain explicit affine parameters for
    subsequent TWO-form integer fitting. They are NOT thrown away when a
    convenient representative happens to be nonlabelable.
    """
    g, rows = bank['g'], bank['rows']
    if type(difference) is not int or not 0 < difference < 1 << g['n']:
        raise ValueError('literal bounded nonzero parity difference required')
    C = cross_columns(rows, difference)
    T = g['wanted'] ^ clique(rows, difference)
    solution = linear_family([bank['old_space'].reduce(v)[0] for v in C],
                             bank['old_space'].reduce(T)[0])
    if solution is None:
        return dict(status='exact_conditional_image_empty', families=[], complete=True)
    particular, kernel = solution
    def syndrome(a):
        value = T
        for i, c in enumerate(C):
            if a >> i & 1:
                value ^= c
        rem, code = bank['coordinate'].reduce(value)
        if rem:
            raise ValueError('conditional image left its count span')
        return code
    initial = syndrome(particular)
    image, zero = {}, []
    for a in kernel:
        code = syndrome(particular ^ a) ^ initial
        while code:
            pivot = code.bit_length()-1
            if pivot not in image:
                image[pivot] = code, a
                break
            c, b = image[pivot]
            code ^= c
            a ^= b
        if not code:
            zero.append(a)
    if (len(BinarySpan(tuple(zero)).basis) != len(zero)
            or len(image)+len(zero) != len(kernel)
            or any(syndrome(particular ^ z) != initial for z in zero)):
        raise ValueError('exact count-image/kernel decomposition failed')
    count = 1 << len(image)
    if count > 1 << 18:
        raise ValueError('count-image allocation guard exceeded')
    masks = np.zeros(count, dtype=np.uint64)
    codes = np.zeros(count, dtype=np.uint32)
    masks[0], codes[0] = particular, initial
    used = 1
    for code, a in image.values():
        masks[used:2*used] = masks[:used] ^ np.uint64(a)
        codes[used:2*used] = codes[:used] ^ np.uint32(code)
        used *= 2
    costs = bank['distances'][codes]
    families = []
    for i in np.flatnonzero(costs <= 4):
        a, code = int(masks[i]), int(codes[i])
        word = int(bank['words'][code])
        selected = [bank['representatives'][bank['generators'][j]] for j in range(len(bank['generators'])) if word >> j & 1]
        for z in (0, *zero):
            actual = clique(rows, a ^ z) ^ clique(rows, a ^ z ^ difference)
            for j in selected:
                actual ^= g['old'][j]
            if actual != g['wanted']:
                raise ValueError('affine parity family failed exact quotient generator replay')
        families.append(dict(difference=difference, particular=a, zero_syndrome_basis=zero,
            selected_old_indices=selected, retained_count_states=len(selected), physical_count_outputs=len(selected)+2))
    return dict(status='exact_complete_conditional_count_image', complete=True,
        full_nullspace_rank=len(kernel), image_rank=len(image), zero_syndrome_rank=len(zero),
        image_words_enumerated=count, implicit_full_nullspace_words_covered=1 << len(kernel),
        minimum_retained_count_states=int(costs.min()), families=families)


def solve(problem, B, target, forms, environment=None, *, seconds=80, range_seconds=1.2, differences=None):
    if not .5 <= seconds <= 150 or not .2 <= range_seconds <= 4:
        raise ValueError('bounded conditional two-new-count discovery required')
    started = time.monotonic()
    bank = prepare(B, target, forms)
    g = bank['g']
    report = dict(status='conditional_two_NEWcount_budget_NOT_exclusion', point=None, families=[],
        actual_count_forms=[list(f) for f in g['forms']], count_syndrome_rank=bank['rank'],
        all_zero_selector_nullspace_directions_retained=True, range_attempts=[],
        grammar_iterator_complete=False, novel_parity_pairs_found=0,
        scope='Declared finite parity-difference grammar,COMPLETEa-nullspaceswhenrank<=16,ANYretainedcountsubsetbyexactBFS. '
              'Range timeouts areNOTinfeasibility;not all paritydifferences orQUBOs.')
    iterator = difference_bank(g['forms'], g['n']) if differences is None else ((d, 'explicit_test_difference') for d in differences)
    candidates, seen = [], set()
    deadline = started+seconds
    # Geometry first:do not spend solver time on conditional empty families.
    geometry_deadline = started+min(35, seconds/2)
    for difference, origin in iterator:
        if time.monotonic() >= geometry_deadline:
            break
        result = family(bank, difference)
        row = {k: v for k, v in result.items() if k != 'candidates'}
        row.update(difference=difference, origin=origin, candidate_pairs=len(result['candidates']))
        report['families'].append(row)
        for p in result['candidates']:
            key = p['a'], p['b']
            if key not in seen:
                seen.add(key)
                candidates.append(p)
        if len(candidates) > 20000:
            report['geometry_candidate_guard_NOT_exclusion'] = True
            break
    else:
        report['grammar_iterator_complete'] = True
    report['novel_parity_pairs_found'] = len(candidates)
    candidates.sort(key=lambda p: (p['physical_count_outputs'], p['a'].bit_count()+p['b'].bit_count(), p['a'], p['b']))
    cache = {}
    for p in candidates:
        if time.monotonic() >= deadline-.1:
            break
        fitted = []
        record = dict(**p, fits=[])
        for a in (p['a'], p['b']):
            if a not in cache:
                remaining = deadline-time.monotonic()
                if remaining < .1:
                    break
                mask = tuple(a >> i & 1 for i in range(g['n']))
                cache[a] = fit(problem, mask, environment, seconds=min(range_seconds, remaining))
            result = cache[a]
            record['fits'].append(result)
            if result['form'] is None:
                break
            fitted.append(result['form'])
        report['range_attempts'].append(record)
        if len(fitted) != 2:
            continue
        selected = p['selected_old_indices']
        count_forms = [*[list(g['forms'][i]) for i in selected], *fitted]
        output = 0
        for f in count_forms:
            S = g['A'] @ np.asarray(f, dtype=np.int64)
            if np.any((S < 0) | (S > 3)):
                raise ValueError('conditional pair range fitting failed complete care')
            output ^= pack(S//2)
        rem, phase = g['affine'].reduce(target ^ output)
        if rem:
            raise ValueError('two-new-count integer forms lost exact original carry')
        report.update(status='FULL_CARE_TWO_NEW_count_XOR_lift', point=dict(count_forms=count_forms,
            phase=[phase >> i & 1 for i in range(g['n']+1)], physical_count_outputs=len(count_forms),
            parity_pair=[p['a'], p['b']], full_integer_range_and_carry_verified=True))
        break
    report.update(range_masks_tested=len(cache), seconds=time.monotonic()-started)
    return report
