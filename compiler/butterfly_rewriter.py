"""Signed automatic detection and repeated certified butterfly contraction.

Each step proves relative zero/readout equivalence to its parent. The sparse
atom sum proves global nonnegativity. A caller must independently establish
the initial parent's arithmetic correctness, and audit before publication.
No LP, solver, native cube enumeration, or target-specific minterms are used
by the transformation itself. A fixed-size local truth certificate is reused.
"""
import copy
import itertools
import time
from functools import lru_cache
from compiler.affine_count_circuit import expression, literal
from compiler.certified_cell_program import (FORMAT, from_count_leaf, verify_leaf_program,
    coefficients, sparse_polynomial, physical_literal, atom_polynomial,
    restrict_atom, restrict_polynomial)
from compiler.majority_butterfly_cell import CELL_COEFFICIENTS, verify_primitive
from sat_qubo.shared_inverse_leaf import (inverse_leaf_fingerprint, shared_leaf_rank,
    binary_unit_decoder_ports, metrics)

NAMES = ('a','b','c','d','t','u','e','f','p','q','U','V')


@lru_cache(maxsize=1)
def primitive_checked():
    return verify_primitive()


def program_for(source):
    n = source['variables']; m = source['modulus']
    if type(n) is not int or type(m) is not int or m < 2 or type(source['target']) is not int:
        raise ValueError('exact modular readout interface required')
    for side in ('left','right'):
        if (type(source[side + '_offset']) is not int or not 0 <= source[side + '_offset'] < m
                or len(source[side + '_weights']) != n
                or any(type(v) is not int or not 0 <= v < m for v in source[side + '_weights'])):
            raise ValueError('complete normalized exact affine decoders required')
    if source['auxiliary_bits'] != sum(not a and not b for a,b in zip(source['left_weights'],source['right_weights'])):
        raise ValueError('source hidden auxiliary accounting changed')
    if 'certified_cell_program' in source:
        verify_leaf_program(source)
        return source['certified_cell_program']
    return from_count_leaf(source)


def _code(part, n):
    axis, base, sign = physical_literal(part, n)
    return None if axis is None else (axis, base)


def _flip(port):
    return port[0], 1 - port[1]


def _part(port):
    return literal(expression(0, [(port[0], 1)]), port[1])


def majority_index(program):
    n = program['variables']; result = {}
    for atom in program['atoms']:
        if 'majority' not in atom:
            continue
        output = atom['majority']['output']
        incoming = tuple(_code(p, n) for p in atom['majority']['inputs'])
        if any(p is None for p in incoming):
            continue
        if output in result:
            raise ValueError('ambiguous multiple majority definitions for one physical output')
        result[output] = atom, incoming
    return result


def _incoming(index, port):
    return tuple(_flip(p) if port[1] else p for p in index[port[0]][1])


def _subtract(values, remove):
    result = list(values)
    for item in remove:
        if item not in result:
            return None
        result.remove(item)
    return result


def detect(source, *, seconds=3, maximum_matches=128):
    if not 0 < seconds <= 30 or not 1 <= maximum_matches <= 512:
        raise ValueError('bounded structural matcher budget required')
    program = program_for(source); index = majority_index(program); m = source['modulus']
    lookup = {}; groups = {}
    for axis in index:
        for negative in (0, 1):
            port = axis, negative; signature = tuple(sorted(_incoming(index, port)))
            lookup.setdefault(signature, []).append(port)
            weights = tuple((1 - 2 * negative) * source[s + '_weights'][axis] % m for s in ('left','right'))
            if any(weights):
                groups.setdefault(weights, []).append(port)
    end = time.monotonic() + seconds; matches = []; seen = set(); tested = 0
    for group in groups.values():
        for U, V in itertools.permutations(group, 2):
            if U[0] == V[0]:
                continue
            if time.monotonic() >= end:
                return dict(matches=matches, status='structural_matcher_deadline', candidates_tested=tested)
            left = _incoming(index, U); right = _incoming(index, V)
            for e in left:
                if e[0] not in index:
                    continue
                for c, d in itertools.permutations(_subtract(left, [e])):
                    for f in right:
                        if f[0] not in index:
                            continue
                        for a, b in itertools.permutations(_subtract(right, [f])):
                            tested += 1
                            rem_e = _subtract(_incoming(index, e), [_flip(a), b])
                            rem_f = _subtract(_incoming(index, f), [_flip(c), e])
                            if not rem_e or not rem_f:
                                continue
                            t = rem_e[0]; u = _flip(rem_f[0])
                            ps = lookup.get(tuple(sorted((a,b,d))), ())
                            qs = lookup.get(tuple(sorted((a,_flip(b),c))), ())
                            for p, q in itertools.product(ps, qs):
                                roles = dict(zip(NAMES, (a,b,c,d,t,u,e,f,p,q,U,V)))
                                key = tuple(roles[name] for name in NAMES)
                                # The proved tile permits identified retained
                                # ports (Boolean restriction). Only U/V must
                                # be fresh relative to all retained ports.
                                retained = {v[0] for v in key[:-2]}
                                if U[0] in retained or V[0] in retained or key in seen:
                                    continue
                                seen.add(key); matches.append(roles)
                                if len(matches) >= maximum_matches:
                                    return dict(matches=matches, status='structural_matcher_match_limit', candidates_tested=tested)
    return dict(matches=matches, status='structural_matcher_exhausted', candidates_tested=tested)


def apply(source, roles):
    """Prove one signed rewrite relative to the exact positive parent energy."""
    program = program_for(source); n = program['variables']; index = majority_index(program)
    primitive_checked()
    if set(roles) != set(NAMES):
        raise ValueError('complete butterfly port binding required')
    roles = {name: (v, 0) if type(v) is int else tuple(v) for name, v in roles.items()}
    if any(len(v) != 2 or type(v[0]) is not int or not 0 <= v[0] < n or type(v[1]) is not int or v[1] not in (0,1) for v in roles.values()):
        raise ValueError('signed physical ports required')
    retained = {roles[name][0] for name in NAMES[:-2]}
    if roles['U'][0] == roles['V'][0] or roles['U'][0] in retained or roles['V'][0] in retained:
        raise ValueError('two distinct removed outputs must not alias retained ports')
    a,b,c,d,t,u,e,f,p,q,U,V = (roles[name] for name in NAMES)
    expected = {'e':(_flip(a),t,b), 'f':(_flip(u),_flip(c),e),
        'p':(a,b,d), 'q':(a,_flip(b),c), 'U':(c,d,e), 'V':(a,b,f)}
    for name, incoming in expected.items():
        port = roles[name]
        if port[0] not in index or sorted(_incoming(index, port)) != sorted(incoming):
            raise ValueError('source gate does not instantiate signed butterfly: ' + name)
    m = source['modulus']
    for side in ('left','right'):
        if (1 - 2 * U[1]) * source[side + '_weights'][U[0]] % m != (1 - 2 * V[1]) * source[side + '_weights'][V[0]] % m:
            raise ValueError('unequal oriented decoder weights')
    removed_ids = {index[U[0]][0]['id'], index[V[0]][0]['id']}
    remainder = [x for x in program['atoms'] if x['id'] not in removed_ids]
    rest = dict(program, atoms=remainder); poly = sparse_polynomial(rest)
    swap = [expression(0, [(i,1)]) for i in range(n)]
    swap[U[0]] = literal(expression(0, [(V[0],1)]), U[1] ^ V[1])
    swap[V[0]] = literal(expression(0, [(U[0],1)]), U[1] ^ V[1])
    if restrict_polynomial(poly, swap, n) != poly:
        raise ValueError('remaining energy lacks signed quadratic-twin symmetry')
    keep = [i for i in range(n) if i not in (U[0],V[0])]; mapping = {i:j for j,i in enumerate(keep)}
    z = len(keep); new_n = n - 1; aliases = [expression(0, [(mapping[i],1)]) if i in mapping else None for i in range(n)]
    aliases[U[0]] = literal(expression(0, [(z,1)]), U[1])
    aliases[V[0]] = literal(expression(0, [(mapping[b[0]],1)]), V[1] ^ b[1])
    atoms = [restrict_atom(atom, aliases) for atom in remainder]
    ports = [literal(expression(0, [(mapping[roles[name][0]],1)]), roles[name][1]) for name in ('a','b','c','d','e','f','p','q')]
    ports.append(expression(0, [(z,1)]))
    parent_id = inverse_leaf_fingerprint(source)
    atoms.append(dict(id='butterfly:' + parent_id[:24], kind='Boolean_cell',
        coefficients=list(CELL_COEFFICIENTS), ports=ports, family='majority_butterfly_v1'))
    ir = dict(format=FORMAT, variables=new_n, atoms=atoms)
    point = dict(modulus=m, target=source['target'], variables=new_n,
        coefficients=coefficients(ir), certified_cell_program=ir,
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        source_variables=source.get('source_variables', n), immediate_source_variables=n,
        construction='repeated_signed_certified_butterfly_rewrite',
        global_minimality_proved=False, uniform_linear_recurrence_proved=False)
    for side in ('left','right'):
        offset = source[side + '_offset']; weights = [0] * new_n
        for w, part in zip(source[side + '_weights'], aliases):
            offset += w * part['constant']
            for i, v in part['terms']:
                weights[i] += w * v
        point[side + '_offset'] = offset % m; point[side + '_weights'] = [v % m for v in weights]
    point['auxiliary_bits'] = sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    point['rewrite_certificate'] = dict(source_fingerprint=parent_id,
        roles={k:list(v) for k,v in roles.items()}, signed_swap_symmetry_checked=True,
        whole_polynomial_reconstructed_from_positive_atoms=True,
        source_zero_relation_preserved_bijectively=True,
        arithmetic_correctness_relative_to_parent_only=True,
        source_to_child_aliases=aliases)
    verify_leaf_program(point); point['metrics'] = metrics(point)
    if m >= 64 and not m & (m - 1):
        try:
            high = [axis for j,axis,_ in binary_unit_decoder_ports(point,'right') if j >= m.bit_length()-4]
            cp = sparse_polynomial(ir)
            if len(high) == 3 and not any(any(i in key for i in high) for key in cp):
                point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1',free_axes=high)
        except ValueError:
            pass
    return point


def replay(parent, child):
    certificate = child['rewrite_certificate']
    if certificate['source_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('rewrite parent material changed')
    expected = apply(parent, certificate['roles'])
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(child) or expected['certified_cell_program'] != child['certified_cell_program']:
        raise ValueError('compiled child polynomial, decoders or atom certificate changed')
    return True


def contract(source, *, seconds=15, maximum_steps=32):
    deadline = time.monotonic() + seconds; current = source; records = []; audits = []
    while time.monotonic() < deadline and len(records) < maximum_steps:
        scan = detect(current, seconds=min(3, max(.01, deadline-time.monotonic())))
        candidates = []; rejected = {}
        for roles in scan['matches']:
            if time.monotonic() >= deadline:
                break
            try:
                point = apply(current, roles)
            except ValueError as error:
                message = str(error); rejected[message] = rejected.get(message,0)+1; continue
            if point['auxiliary_bits'] == 0:
                candidates.append(point)
            else:
                rejected['hidden_auxiliaries_after_transport'] = rejected.get('hidden_auxiliaries_after_transport',0)+1
        audits.append(dict(status=scan['status'], matches=len(scan['matches']),
            structural_candidates_tested=scan['candidates_tested'], rejections=rejected))
        if not candidates:
            break
        child = min(candidates, key=shared_leaf_rank); replay(current, child)
        records.append(dict(parent=current, candidate=child)); current = child
    return dict(status='finite_signed_butterfly_contraction_complete', records=records,
        scans=audits, final_candidate=current, initial_variables=source['variables'],
        final_variables=current['variables'], uniform_linear_recurrence_proved=False,
        arithmetic_audit_still_required_before_publication=True)
