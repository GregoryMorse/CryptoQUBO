"""Solver-free equal-weight terminal-sum rewrite with a fixed quadratic cell.

Boundary bits a,b,c,d,t,u are arbitrary Boolean values. Keep
  e=MAJ(!a,t,b), f=MAJ(!u,!c,e), p=MAJ(a,b,d), q=MAJ(a,!b,c).
Instead of storing U=MAJ(c,d,e) and V=MAJ(a,b,f), store ONE bit Z
using the nonnegative nine-port relation below. Exactly U+V=Z+b.

Thus w*U+w*V can be replaced by w*Z+w*b for ANY integer weight w
and any modulus, not just half-weight parity. The four retained intermediate
states may have other consumers, but U and V must be terminal or otherwise
used only through their sum. Ports are physical Boolean bits or signed
literals; arbitrary non-Boolean off-domain affine substitutions are NOT
silently allowed. This is a local compiler rule, not a linear inverse family.
"""
import itertools
from compiler.affine_count_circuit import CountBuilder, expression, literal, verify, root_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients, inverse_leaf_fingerprint, binary_unit_decoder_ports, metrics
from scripts.audit_partial_alias_candidate import scalar_energy


# Order a,b,c,d,e,f,p,q,Z; linear, lexicographic quadratic, constant last.
CELL_COEFFICIENTS = (
    1, 1, 0, 0, 0, 0, 2, 0, 7,
    0, 0, 1, 1, -1, -2, -1, 0,
    -1, 1, 0, -1, -2, 1, 0,
    0, 0, 2, 1, 0, -2,
    1, 0, -2, 1, -2,
    0, -1, 1, -2,
    2, 2, -4,
    0, 0,
    -4,
    0)


def maj(a, b, c):
    return int(a + b + c >= 2)


def boundary_states(raw):
    a, b, c, d, t, u = [(raw >> j) & 1 for j in range(6)]
    e = maj(1 - a, t, b); f = maj(1 - u, 1 - c, e)
    p = maj(a, b, d); q = maj(a, 1 - b, c)
    U = maj(c, d, e); V = maj(a, b, f)
    Z = U + V - b
    return (a, b, c, d, t, u, e, f, p, q, Z), (U, V)


def compile_tile():
    builder = CountBuilder(6); a, b, c, d, t, u = [expression(0, [(j, 1)]) for j in range(6)]
    e = builder.majority([literal(a, 1), t, b])
    f = builder.majority([literal(u, 1), literal(c, 1), e])
    builder.majority([a, b, d]); builder.majority([a, literal(b, 1), c])
    constant, linear, pairs = _zero_auxiliary_terms(builder.coefficients(), 10)
    q = list(_zero_auxiliary_vector(constant, [*linear, 0], pairs))
    axes = [0, 1, 2, 3, 6, 7, 8, 9, 10]
    cell = restrict_coefficients(CELL_COEFFICIENTS, [(i, 0, 1) for i in axes], 11)
    return dict(format='cryptoqubo.equal-weight-majority-butterfly.v1', variables=11,
        boundary_inputs=6, old_intermediate_states=6, new_intermediate_states=5,
        coefficients=[a + b for a, b in zip(q, cell)], cell_coefficients=CELL_COEFFICIENTS,
        cell_axes=axes, retained_count_prefix=builder.proof_program(),
        exact_integer_readout_identity='U+V=Z+b', all_integer_weights_and_moduli=True,
        global_linear_inverse_or_multiplication_family_claimed=False)


def verify_primitive():
    if len(CELL_COEFFICIENTS) != 46:
        raise ValueError('complete fixed nine-variable quadratic cell required')
    local = [scalar_energy(CELL_COEFFICIENTS, 9, w) for w in range(512)]
    if min(local) < 0:
        raise ValueError('relation cell is negative on an unseen Boolean context')
    care = {}; expected = set(); exact_differences = set()
    for raw in range(64):
        state, (U, V) = boundary_states(raw)
        a, b, c, d, t, u, e, f, p, q, Z = state
        if Z not in (0, 1):
            raise ValueError('terminal sum minus existing port is not Boolean')
        word = sum(v << j for j, v in enumerate(state))
        expected.add(word); exact_differences.add(U + V - Z - b)
        input_word = sum(v << j for j, v in enumerate((a, b, c, d, e, f, p, q)))
        if local[input_word | (Z << 8)] != 0 or local[input_word | ((1 - Z) << 8)] < 1:
            raise ValueError('universal boundary assignment fails the replacement relation')
        care[input_word] = Z
    # Eliminate the arbitrary third inputs t/u: exactly two interval promises
    # on e/f remain. This proves the36-context contract independently of a
    # particular inverse chart or modulus.
    projected = {}
    for a, b, c, d, e, f in itertools.product((0, 1), repeat=6):
        first = ((1 - a) - e) * (b - e)
        second = ((1 - c) - f) * (e - f)
        if first or second:
            continue
        p = maj(a, b, d); q = maj(a, 1 - b, c)
        U = maj(c, d, e); V = maj(a, b, f); Z = U + V - b
        projected[sum(v << j for j, v in enumerate((a, b, c, d, e, f, p, q)))] = Z
    if care != projected or len(care) != 36 or exact_differences != {0}:
        raise ValueError('projected interval contract or exact readout conservation changed')
    tile = compile_tile(); energies = [scalar_energy(tile['coefficients'], 11, w) for w in range(2048)]
    actual = {w for w, E in enumerate(energies) if E == 0}
    if min(energies) < 0 or actual != expected or len(actual) != 64:
        raise ValueError('whole eleven-variable tile is negative or has a missing/false zero')
    return dict(status='exact_modulus_independent_majority_butterfly_rewrite_verified',
        local_assignments_checked=512, whole_tile_assignments_checked=2048,
        boundary_assignments_checked=64, projected_contexts=36,
        old_state_count=6, new_state_count=5,
        exact_integer_sum_difference=0, arbitrary_integer_weight_and_modulus_transport=True,
        whole_tile_unique_zero_extension_per_boundary_input=True,
        uniform_linear_inverse_family_proved=False,
        contract=dict(first_interval='e lies between NOT(a) and b',
            second_interval='f lies between NOT(c) and e',
            existing_contexts=['p=MAJ(a,b,d)', 'q=MAJ(a,NOT(b),c)'],
            replaced_outputs=['U=MAJ(c,d,e)', 'V=MAJ(a,b,f)'],
            replacement='Z=U+V-b; replace w*(U+V) by w*(Z+b)'))


def compile_rewrite(source, roles):
    """Apply the universal rule from structural gate signatures, without LP.

    Positive physical port names are supplied explicitly; all six old gate
    equations and exchange-symmetric/equal-weight preconditions are checked. Source
    offsets and BOTH affine decoders are transported. The returned formula
    still needs the normal independent audit before catalog publication.
    """
    verify(source); primitive = verify_primitive()
    names = ('a', 'b', 'c', 'd', 't', 'u', 'e', 'f', 'p', 'q', 'U', 'V')
    if set(roles) != set(names) or any(type(i) is not int or not 0 <= i < source['variables'] for i in roles.values()) or len(set(roles.values())) != len(names):
        raise ValueError('twelve distinct physical ports for the fixed butterfly template required')
    def port(name, negative=0):
        return literal(expression(0, [(roles[name], 1)]), negative)
    expected = {
        'e': [port('a', 1), port('t'), port('b')],
        'f': [port('u', 1), port('c', 1), port('e')],
        'p': [port('a'), port('b'), port('d')],
        'q': [port('a'), port('b', 1), port('c')],
        'U': [port('c'), port('d'), port('e')],
        'V': [port('a'), port('b'), port('f')]}
    def signature(parts):
        return sorted((p['constant'], tuple(map(tuple, p['terms']))) for p in parts)
    gates = {g['carry_axes'][0]: g for g in source['affine_count_dag']['gates'] if len(g['carry_axes']) == 1}
    for name, incoming in expected.items():
        if roles[name] not in gates or signature(gates[roles[name]]['inputs']) != signature(incoming):
            raise ValueError('source does not instantiate the declared majority butterfly: ' + name)
    U, V = roles['U'], roles['V']; removed = {U, V}; source_n = source['variables']
    # Delete only the two separately nonnegative defining roots. The rest
    # is nonnegative on the whole Boolean cube. Exact weighted graph twins
    # make that remainder invariant under swapping U and V; downstream
    # balanced consumers are allowed, not merely disconnected terminals.
    rest = list(source['coefficients'])
    for axis in (U, V):
        piece = root_coefficients(gates[axis]['residual'], source_n)
        rest = [a - b for a, b in zip(rest, piece)]
    _, rest_linear, rest_pairs = _zero_auxiliary_terms(rest, source_n)
    if rest_linear[U] != rest_linear[V] or any(
            rest_pairs.get(tuple(sorted((U, i))), 0) != rest_pairs.get(tuple(sorted((V, i))), 0)
            for i in range(source_n) if i not in removed):
        raise ValueError('remaining energy does not have exact weighted quadratic-twin symmetry')
    for side in ('left', 'right'):
        if source[side + '_weights'][roles['U']] != source[side + '_weights'][roles['V']]:
            raise ValueError('both affine decoders need equal weights on the replaced outputs')
    kept = [i for i in range(source_n) if i not in removed]
    mapping = {i: j for j, i in enumerate(kept)}
    old = len(kept); n = old + 1; m = source['modulus']
    # U+V=Z+b for Boolean values implies {U,V}={Z,b}, including equal
    # values. Therefore the symmetric remainder can be restricted exactly
    # by U:=Z,V:=b. A Boolean restriction preserves global nonnegativity.
    source_aliases = [(old, 0, 1) if i == U else (mapping[roles['b']], 0, 1) if i == V
        else (mapping[i], 0, 1) for i in range(source_n)]
    q = list(restrict_coefficients(rest, source_aliases, n)); aliases = []
    for name in ('a', 'b', 'c', 'd', 'e', 'f', 'p', 'q'):
        aliases.append((mapping[roles[name]], 0, 1))
    aliases.append((old, 0, 1))
    piece = restrict_coefficients(CELL_COEFFICIENTS, aliases, n)
    point = dict(modulus=m, target=1, variables=n, coefficients=[a + b for a, b in zip(q, piece)],
        source_variables=source['variables'], interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False, construction='solver_free_equal_weight_majority_butterfly_rewrite',
        source_parent_fingerprint=inverse_leaf_fingerprint(source), butterfly_roles=dict(roles),
        primitive_certificate=primitive, quadratic_twin_symmetry_checked=True,
        nonterminal_balanced_consumers_supported=True,
        source_to_rewritten_Boolean_aliases=source_aliases,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    for side in ('left', 'right'):
        weights = [0] * n
        for i, weight in enumerate(source[side + '_weights']):
            weights[source_aliases[i][0]] = (weights[source_aliases[i][0]] + weight) % m
        point[side + '_offset'] = source[side + '_offset']; point[side + '_weights'] = weights
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], point['right_weights']))
    if m >= 64 and not m & (m - 1):
        try:
            high = [mapping[axis] for j, axis, _ in binary_unit_decoder_ports(source, 'right') if j >= m.bit_length() - 4]
            _, lin, pair = _zero_auxiliary_terms(point['coefficients'], n)
            if len(high) == 3 and not any(lin[i] or any(v for (a, b), v in pair.items() if i in (a, b)) for i in high):
                point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=high)
        except ValueError:
            pass
    point['metrics'] = metrics(point)
    return point
