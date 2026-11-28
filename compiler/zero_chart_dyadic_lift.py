"""Exact finite dyadic lift recognition without enumerating a native cube.

Use the complete verified parent zero chart, its physical coordinates, and
the GF(2) quotient of the next arithmetic carry by affine high-weight lifts.
Recognize up to three AND2/MAJ3 cells by default. Triple joins stream through
a hash table. Optional four-cell joins use separately budgeted compressed
syndromes; their pair table is guarded before allocation.

A positive has a compositional proof (nonnegative parent plus independently
checked nonnegative cells, all parent witnesses lifted). It is not an
all-width recurrence, a global optimum, or an input/range-adapter theorem.
"""
import itertools
import time
from functools import lru_cache

from compiler.majority_cell_orientation import cell_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (inverse_leaf_fingerprint, metrics, residues,
    _audit_signature, verify_shared_leaf_certificate)
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan, _column


def cell_value(cell, word):
    values = [((word >> i) & 1) ^ ((cell['phase'] >> j) & 1)
              for j, i in enumerate(cell['inputs'])]
    return int(sum(values) >= (2 if cell['kind'] == 'majority' else len(values)))


def cell_q(n, output, cell):
    if cell['kind'] == 'majority':
        return cell_coefficients(n, output, cell['inputs'], cell['phase'])
    if cell['kind'] != 'and' or len(cell['inputs']) != 2 or not 0 <= cell['phase'] < 4:
        raise ValueError('reviewed AND2 or MAJ3 lift cell required')
    # ab + z*(3-2a-2b), with literal substitution.
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    local = _zero_auxiliary_vector(0, [0, 0, 3], {(0, 1): 1, (0, 2): -2, (1, 2): -2})
    aliases = [(i, (cell['phase'] >> j) & 1, 1 - 2 * ((cell['phase'] >> j) & 1))
               for j, i in enumerate(cell['inputs'])] + [(output, 0, 1)]
    return list(restrict_coefficients(local, aliases, n))


@lru_cache(maxsize=32)
def _energy_terms(q,n):
    c,linear,pairs=_zero_auxiliary_terms(q,n)
    return c,tuple((i,v)for i,v in enumerate(linear)if v),tuple((i,j,v)for(i,j),v in pairs.items()if v)


def energy(q, n, word):
    # Proof replay evaluates one fixed sparse polynomial thousands of times.
    # Bind the cache to immutable coefficient CONTENT, not a mutable list id.
    # Keep the cache strictly bounded and use the original path for large n.
    if 0<=n<=64 and len(q)==1+n*(n+1)//2:
        c,linear,pairs=_energy_terms(tuple(q),n)
        return c+sum(v*(word>>i&1)for i,v in linear)+sum(v*(word>>i&1)*(word>>j&1)for i,j,v in pairs)
    c, linear, pairs = _zero_auxiliary_terms(q, n)
    return c + sum(v * ((word >> i) & 1) for i, v in enumerate(linear)) + sum(
        v * ((word >> i) & 1) * ((word >> j) & 1) for (i, j), v in pairs.items())


def chart(parent):
    old, m = parent['variables'], parent['modulus']
    if not 1 <= old <= 40 or m < 4 or m & (m - 1) or m > 16384 or parent['target'] != 1:
        raise ValueError('bounded dyadic finite zero chart required')
    if old <= 24:
        actual = _audit_signature(m, old, tuple(parent['coefficients']), parent['left_offset'],
            tuple(parent['left_weights']), parent['right_offset'], tuple(parent['right_weights']))
    else:
        # Larger charts need a self-contained typed proof, not a raised
        # native-cube allocation guard or trusted archived witness metadata.
        actual = verify_shared_leaf_certificate(parent)
    if sorted(parent['verification']['all_zero_words']) != actual['all_zero_words']:
        raise ValueError('claimed complete parent zero chart differs from full native audit')
    zeros = parent['verification']['all_zero_words']
    if not zeros or len(zeros) > 8192 or len(set(zeros)) != len(zeros):
        raise ValueError('complete bounded parent zero chart required')
    pairs = []
    for word in zeros:
        if not 0 <= word < 1 << old or energy(parent['coefficients'], old, word) != 0:
            raise ValueError('parent zero chart changed')
        x, y = (parent[s + '_offset'] + sum(w * ((word >> i) & 1)
            for i, w in enumerate(parent[s + '_weights'])) for s in ('left', 'right'))
        if x * y % m != 1 or not x % 2 or not y % 2:
            raise ValueError('incorrect odd parent decoder chart')
        pairs.append((x % m, y % m))
    if set(pairs) != {(x, pow(x, -1, m)) for x in range(1, m, 2)}:
        raise ValueError('parent zero chart does not cover every unit')
    columns = [_column((word >> i) & 1 for word in zeros) for i in range(old)]
    raw = [(parent[s + '_offset'], parent[s + '_weights']) for s in ('left', 'right')]
    carry = []
    for word in zeros:
        x, y = (offset + sum(w * ((word >> i) & 1) for i, w in enumerate(weights)) for offset, weights in raw)
        carry.append(((x * y - 1) // m) % 2)
    return zeros, columns, _column(carry)


def construct(parent, cells, phase):
    """Exact cell-sum construction; verify_composition is compulsory."""
    old, m = parent['variables'], parent['modulus']; n = old + len(cells) + 1
    if len(phase) != old + 1 or any(v not in (0, 1) for v in phase):
        raise ValueError('complete Boolean affine lift phase required')
    c, linear, pairs = _zero_auxiliary_terms(parent['coefficients'], old)
    q = list(_zero_auxiliary_vector(c, [*linear, *([0] * (n - old))], pairs))
    for j, cell in enumerate(cells):
        if len(set(cell['inputs'])) != len(cell['inputs']) or any(not 0 <= i < old for i in cell['inputs']):
            raise ValueError('this finite scout only uses direct parent-coordinate cells')
        q = [a + b for a, b in zip(q, cell_q(n, old + j, cell))]
    return dict(modulus=2 * m, target=1, variables=n, auxiliary_bits=0,
        coefficients=q, left_offset=(parent['left_offset'] + m * phase[0]) % (2 * m),
        left_weights=[*(int(w) + m * d for w, d in zip(parent['left_weights'], phase[1:])),
                      *([m] * len(cells)), m],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0] * len(cells)), m],
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        construction='finite_zero_chart_cell_sum_dyadic_lift', parent_fingerprint=inverse_leaf_fingerprint(parent),
        lift_cells=cells, affine_high_lift_phase=phase, uniform_linear_recurrence_proved=False,
        global_minimality_proved=False, complete_native_cube_audit_performed=False)


def verify_composition(parent, child):
    """Replay all identities; parent soundness/completeness is a precondition.

    Does not merely trust parent/child-reported witness words or cell coefficients.
    Rebuild the entire polynomial, replay every small cell truth table, then
    cover all child unit pairs. No exponential native-cube allocation.
    """
    if child['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('lift source polynomial or affine decoder changed')
    expected = construct(parent, child['lift_cells'], child['affine_high_lift_phase'])
    for key in ('modulus', 'target', 'variables', 'auxiliary_bits', 'coefficients',
                'left_offset', 'left_weights', 'right_offset', 'right_weights'):
        if child[key] != expected[key]:
            raise ValueError('compositional child identity changed: ' + key)
    for cell in child['lift_cells']:
        size = len(cell['inputs']); local = dict(cell, inputs=list(range(size)))
        q = cell_q(size + 1, size, local)
        for word in range(1 << (size + 1)):
            e = energy(q, size + 1, word)
            if e < 0 or (e == 0) != (((word >> size) & 1) == cell_value(local, word)):
                raise ValueError('small nonnegative lift-cell proof failed')
    zeros, _, _ = chart(parent); old = parent['variables']; covered = {}; words = []
    for word in zeros:
        result = word | sum(cell_value(cell, word) << (old + j) for j, cell in enumerate(child['lift_cells']))
        for orbit in (0, 1):
            full = result | (orbit << (child['variables'] - 1))
            bits = [(full >> i) & 1 for i in range(child['variables'])]
            x, y = residues(child, bits)
            if energy(child['coefficients'], child['variables'], full) != 0 or x * y % child['modulus'] != 1:
                raise ValueError('constructed lift witness violates arithmetic or energy')
            covered[x, y] = full; words.append(full)
    if set(covered) != {(x, pow(x, -1, child['modulus'])) for x in range(1, child['modulus'], 2)}:
        raise ValueError('cell lift loses a child inverse unit pair')
    return dict(status='exact_compositional_cell_sum_verified',
        parent_soundness_and_complete_zero_chart_required=True,
        parent_full_native_cube_audit_replayed=parent['variables'] <= 24,
        parent_typed_global_certificate_replayed=parent['variables'] > 24,
        parent_fingerprint=inverse_leaf_fingerprint(parent), small_cell_truth_tables_replayed=len(child['lift_cells']),
        polynomial_and_decoder_identities_rebuilt=True, all_zero_words=sorted(words),
        unit_pairs=len(covered), full_child_zero_chart_complete_by_unique_cell_outputs=True,
        no_complete_native_cube_audit_claim=True)


def recognize(parent, *, seconds=40, maximum_cells=3, four_cell_bytes=384 * 2**20):
    if not 1 <= seconds <= 120 or maximum_cells not in (0, 1, 2, 3, 4) or not 1 <= four_cell_bytes <= 1536 * 2**20:
        raise ValueError('finite streaming direct-cell lift budget required')
    started = time.monotonic(); deadline = started + seconds
    zeros, columns, carry = chart(parent); count = len(zeros)
    span = BinarySpan(((1 << count) - 1, *columns)); target = span.reduce(carry)[0]
    report = dict(status='no_direct_cell_lift_found_within_budget', parent_fingerprint=inverse_leaf_fingerprint(parent),
        parent_modulus=parent['modulus'], parent_variables=parent['variables'], inherited_zero_rows=count,
        solver_invoked=False, pair_table_allocated=False, triples_tested=0, direct_cell_cosets=0,
        global_infeasibility_proved=False, uniform_linear_recurrence_proved=False, candidate=None)
    bank = {}; picked = [] if target == 0 else None
    mask = (1 << count) - 1
    if target:
        for size, kind in ((2, 'and'), (3, 'majority')):
            for inputs in itertools.combinations(range(len(columns)), size):
                for phase in range(1 << size):
                    if kind == 'majority' and phase & 1:
                        continue  # Complement-all is affine equivalent.
                    values = [columns[i] ^ (mask if phase >> j & 1 else 0) for j, i in enumerate(inputs)]
                    truth = values[0] & values[1] if size == 2 else ((values[0] & values[1])
                        | (values[0] & values[2]) | (values[1] & values[2]))
                    signature = span.reduce(truth)[0]
                    if signature:
                        bank.setdefault(signature, (dict(kind=kind, inputs=list(inputs), phase=phase), truth))
        report['direct_cell_cosets'] = len(bank)
        if maximum_cells >= 1 and target in bank:
            picked = [bank[target]]
        elif maximum_cells >= 2:
            for value, entry in bank.items():
                other = target ^ value
                if other in bank and other != value:
                    picked = [entry, bank[other]]; break
        if picked is None and maximum_cells >= 3:
            items = list(bank.items()); indices = {value: i for i, (value, _) in enumerate(items)}
            for i, (first, entry) in enumerate(items):
                if picked is not None or time.monotonic() >= deadline:
                    break
                for j in range(i + 1, len(items)):
                    if j % 256 == 0 and time.monotonic() >= deadline:
                        break
                    second, other = items[j]; third = target ^ first ^ second
                    report['triples_tested'] += 1
                    if indices.get(third, -1) > j:
                        picked = [entry, other, bank[third]]; break
        if picked is None and maximum_cells >= 4 and time.monotonic() < deadline:
            from compiler.bounded_four_cell_join import four_cell_join
            items = list(bank.items())
            try:
                joined = four_cell_join([key for key, _ in items], target,
                    seconds=min(90, deadline - time.monotonic()), maximum_bytes=four_cell_bytes)
            except ValueError as error:
                if 'preallocation estimate exceeds budget' not in str(error):
                    raise
                # A deliberate RAM refusal is neither a solver failure nor
                # a negative feasibility certificate. Keep the diagnostic.
                joined = dict(status='four_cell_RAM_guard_NOT_infeasibility',
                    indices=None, message=str(error), direct_cell_cosets=len(items))
            report['four_cell_join'] = joined
            report['pair_table_allocated'] = joined['status'] != 'four_cell_RAM_guard_NOT_infeasibility'
            if joined['indices'] is not None:
                picked = [items[i][1] for i in joined['indices']]
    if picked is not None:
        value = carry
        for _, truth in picked:
            value ^= truth
        remainder, phase = span.reduce(value)
        if remainder:
            raise AssertionError('quotient recognizer emitted an incorrect carry identity')
        cells = [cell for cell, _ in picked]
        child = construct(parent, cells, [(phase >> i) & 1 for i in range(parent['variables'] + 1)])
        proof = verify_composition(parent, child)
        child.update(verification=proof, metrics=metrics(child))
        report.update(status='finite_cell_lift_composition_verified', candidate=child)
    report['seconds'] = time.monotonic() - started
    return report
