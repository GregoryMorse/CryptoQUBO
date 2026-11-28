"""Sparse positive-atom IR for repeated, proof-preserving QUBO rewrites.

Integer adjacent roots are nonnegative symbolically. Local Boolean cells
reuse the exact atom validator, but MUST retain the original sign: its
normalizer can otherwise turn an everywhere-negative polynomial positive.
Ports on Boolean cells are only physical literals/constants, not arbitrary
off-domain affine wires. This IR proves energy nonnegativity and exact
polynomial reconstruction, NOT arithmetic correctness by itself.
"""
import copy
import math
from functools import lru_cache
from compiler.affine_count_circuit import expression, add, scale, literal
from compiler.atom_qubo import validate_nonnegative_atom
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector

FORMAT = 'cryptoqubo.certified-positive-cell-program.v1'


def _width(program):
    n = program['variables']
    if program.get('format') != FORMAT or type(n) is not int or not 1 <= n <= 100000:
        raise ValueError('bounded sparse positive-cell program required')
    return n


def physical_literal(part, n):
    if expression(part['constant'], part['terms']) != part:
        raise ValueError('canonical physical Boolean literal required')
    if not part['terms'] and part['constant'] in (0, 1):
        return None, part['constant'], 0
    if (len(part['terms']) != 1 or part['constant'] not in (0, 1)
            or part['terms'][0][1] != 1 - 2 * part['constant']
            or not 0 <= part['terms'][0][0] < n):
        raise ValueError('Boolean cells require physical literals, not promised affine wires')
    return part['terms'][0][0], part['constant'], part['terms'][0][1]


@lru_cache(maxsize=128)
def verify_boolean_cell(q, arity):
    if not 1 <= arity <= 10 or len(q) != 1 + arity * (arity + 1) // 2 or any(type(v) is not int for v in q):
        raise ValueError('small exact local Boolean quadratic required')
    divisor = math.gcd(*q)
    if not divisor:
        raise ValueError('nonzero Boolean cell required')
    constant_first = (q[-1], *q[:-1])
    atom = validate_nonnegative_atom(constant_first)
    if atom.coefficients != tuple(v // divisor for v in constant_first):
        raise ValueError('fixed Boolean energy is negative; sign normalization is not a proof')
    return dict(local_cube_checked=1 << arity, original_energy_sign_preserved=True)


def _accumulate(poly, key, value):
    total = poly.get(key, 0) + value
    if total:
        poly[key] = total
    else:
        poly.pop(key, None)


def atom_polynomial(atom, n):
    weight = atom.get('weight', 1)
    if type(weight) is not int or weight <= 0:
        raise ValueError('positive exact atom multiplier required')
    result = {}
    if atom['kind'] == 'integer_root':
        form = atom['form']; terms = form['terms']; c = form['constant']
        if len(terms) > 64:
            raise ValueError('bounded sparse root support required')
        if expression(c, terms) != form or any(i >= n for i, _ in terms):
            raise ValueError('canonical available integer root coordinates required')
        _accumulate(result, (), weight * c * (c - 1) // 2)
        for i, a in terms:
            _accumulate(result, (i,), weight * a * (a + 2 * c - 1) // 2)
        for k, (i, a) in enumerate(terms):
            for j, b in terms[k + 1:]:
                _accumulate(result, (i, j), weight * a * b)
        if 'majority' in atom:
            gate = atom['majority']; output = gate['output']; incoming = gate['inputs']
            if type(output) is not int or not 0 <= output < n or len(incoming) != 3:
                raise ValueError('complete majority tag required')
            for part in incoming:
                physical_literal(part, n)
            if add(*incoming, expression(0, [(output, -2)])) != form:
                raise ValueError('majority tag is not the exact declared root')
    elif atom['kind'] == 'Boolean_cell':
        ports = atom['ports']; q = tuple(atom['coefficients']); verify_boolean_cell(q, len(ports))
        aliases = [physical_literal(part, n) for part in ports]
        constant, linear, pairs = _zero_auxiliary_terms(q, len(ports))
        _accumulate(result, (), weight * constant)
        for a, (i, base, sign) in zip(linear, aliases):
            _accumulate(result, (), weight * a * base)
            if i is not None:
                _accumulate(result, (i,), weight * a * sign)
        for (j, k), a in pairs.items():
            i, b, s = aliases[j]; l, c, t = aliases[k]
            _accumulate(result, (), weight * a * b * c)
            if i is not None:
                _accumulate(result, (i,), weight * a * s * c)
            if l is not None:
                _accumulate(result, (l,), weight * a * t * b)
            if i is not None and l is not None:
                _accumulate(result, (i,) if i == l else tuple(sorted((i, l))), weight * a * s * t)
    else:
        raise ValueError('unknown positive cell kind')
    return result


def sparse_polynomial(program):
    n = _width(program); result = {}; ids = set()
    if len(program['atoms']) > 100000:
        raise ValueError('finite positive-atom count required')
    estimate = sum((len(a['form']['terms']) if a['kind'] == 'integer_root' else len(a['ports'])) ** 2 + 1
        for a in program['atoms'])
    if estimate > 4000000:
        raise ValueError('sparse polynomial contribution budget exceeded before allocation')
    for atom in program['atoms']:
        if not isinstance(atom.get('id'), str) or atom['id'] in ids:
            raise ValueError('distinct stable atom identifiers required')
        ids.add(atom['id'])
        for key, value in atom_polynomial(atom, n).items():
            _accumulate(result, key, value)
    return result


def coefficients(program, maximum_variables=128):
    n = _width(program)
    if n > maximum_variables:
        raise ValueError('dense export guard exceeded; use sparse_polynomial')
    poly = sparse_polynomial(program); linear = [poly.get((i,), 0) for i in range(n)]
    pairs = {key: v for key, v in poly.items() if len(key) == 2}
    return list(_zero_auxiliary_vector(poly.get((), 0), linear, pairs))


def verify_leaf_program(leaf):
    program = leaf['certified_cell_program']
    if program['variables'] != leaf['variables'] or coefficients(program) != list(leaf['coefficients']):
        raise ValueError('positive-cell program does not exactly reconstruct the whole polynomial')
    return dict(global_nonnegativity_by_certified_atom_sum=True, atoms=len(program['atoms']),
        arithmetic_correctness_NOT_established_by_energy_certificate_alone=True)


def from_count_leaf(leaf):
    program = leaf['affine_count_dag']
    if program['variables'] != leaf['variables']:
        raise ValueError('count source width changed')
    atoms = []
    for j, gate in enumerate(program['gates']):
        expected = add(*gate['inputs'], expression(0,
            ((i, -(2 << k)) for k, i in enumerate(gate['carry_axes']))))
        if expected != gate['residual']:
            raise ValueError('count residual definition changed')
        atom = dict(id='count:' + str(j), kind='integer_root', form=copy.deepcopy(expected))
        if len(gate['carry_axes']) == 1 and len(gate['inputs']) == 3:
            try:
                for part in gate['inputs']:
                    physical_literal(part, leaf['variables'])
                atom['majority'] = dict(output=gate['carry_axes'][0], inputs=copy.deepcopy(gate['inputs']))
            except ValueError:
                pass
        atoms.append(atom)
    result = dict(format=FORMAT, variables=leaf['variables'], atoms=atoms)
    verify_leaf_program(dict(leaf, certified_cell_program=result))
    return result


def substitute_form(part, aliases):
    return add(expression(part['constant']), *(scale(aliases[i], v) for i, v in part['terms']))


def restrict_atom(atom, aliases):
    result = copy.deepcopy(atom)
    if result['kind'] == 'integer_root':
        result['form'] = substitute_form(result['form'], aliases)
        if 'majority' in result:
            gate = result['majority']; out = aliases[gate['output']]
            if out['constant'] == 0 and len(out['terms']) == 1 and out['terms'][0][1] == 1:
                gate['output'] = out['terms'][0][0]
                gate['inputs'] = [substitute_form(p, aliases) for p in gate['inputs']]
            elif out['constant'] == 1 and len(out['terms']) == 1 and out['terms'][0][1] == -1:
                # MAJ is self-dual and P(T)=P(1-T). Preserve an exact
                # physical-output majority tag after coordinate gauges.
                gate['output'] = out['terms'][0][0]
                gate['inputs'] = [literal(substitute_form(p, aliases), 1) for p in gate['inputs']]
                result['form'] = add(expression(1), scale(result['form'], -1))
            else:
                result.pop('majority')  # Energy is still certified; no false gate tag.
    else:
        result['ports'] = [substitute_form(p, aliases) for p in result['ports']]
    return result


def restrict_polynomial(poly, aliases, variables):
    """Exact sparse Boolean-literal restriction, including identified axes."""
    ports = [physical_literal(p, variables) for p in aliases]; result = {}
    for key, coefficient in poly.items():
        if not key:
            _accumulate(result, (), coefficient); continue
        i, base, sign = ports[key[0]]
        if len(key) == 1:
            _accumulate(result, (), coefficient * base)
            if i is not None:
                _accumulate(result, (i,), coefficient * sign)
            continue
        j, other, second = ports[key[1]]
        _accumulate(result, (), coefficient * base * other)
        if i is not None:
            _accumulate(result, (i,), coefficient * sign * other)
        if j is not None:
            _accumulate(result, (j,), coefficient * second * base)
        if i is not None and j is not None:
            _accumulate(result, (i,) if i == j else tuple(sorted((i, j))), coefficient * sign * second)
    return result
