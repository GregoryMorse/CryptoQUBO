"""Integer-affine Boolean wires and globally nonnegative count-root cells.

No cubic substitution: every wire is an INTEGER AFFINE expression in physical
bits. For S=sum(Boolean inputs), binary K=floor(S/2) is enforced by
    (S-2K)*(S-2K-1)/2.
The expression is quadratic and nonnegative on EVERY physical assignment,
even where upstream virtual wires have non-Boolean integer values. On the
upstream zero domain it enforces the intended count uniquely. This is what
permits b-MAJ(a,d,b)+MAJ(a,d,c) to replace an equality-mux coordinate at
arbitrary radix weights, including inputs to later cells.

The verifier rebuilds the complete polynomial and enumerates every free
INPUT assignment, not every native assignment. Nonnegative integer roots
and topological unique binary count digits prove completeness of that zero
chart. A finite proof, not an all-width inverse recurrence.
"""
import math
import copy
from sat_qubo.modular_cache import _zero_auxiliary_vector, _zero_auxiliary_terms


def expression(constant=0, terms=()):
    if type(constant) is not int:
        raise ValueError('integer affine constant required')
    merged = {}
    for axis, weight in terms:
        if type(axis) is not int or axis < 0 or type(weight) is not int:
            raise ValueError('exact integer affine Boolean-wire coordinates required')
        merged[axis] = merged.get(axis, 0) + weight
    return dict(constant=constant, terms=[[i, v] for i, v in sorted(merged.items()) if v])


def add(*parts):
    return expression(sum(p['constant'] for p in parts), (v for p in parts for v in p['terms']))


def scale(part, weight):
    return expression(part['constant'] * weight, ((i, v * weight) for i, v in part['terms']))


def literal(part, negative=0):
    return add(expression(1), scale(part, -1)) if negative else part


def value(part, word):
    return part['constant'] + sum(v * ((word >> i) & 1) for i, v in part['terms'])


def root_coefficients(part, width):
    """Exact Boolean-square expansion of T*(T-1)/2, constant last."""
    normalized = expression(part['constant'], part['terms'])
    if normalized != part or type(part['constant']) is not int:
        raise ValueError('canonical integer affine root expression required')
    c = part['constant']; linear = [0] * width; pairs = {}
    for i, a in part['terms']:
        if i >= width:
            raise ValueError('affine root uses an unavailable physical axis')
        linear[i] = a * (a + 2 * c - 1) // 2
    for k, (i, a) in enumerate(part['terms']):
        for j, b in part['terms'][k + 1:]:
            pairs[i, j] = a * b
    return list(_zero_auxiliary_vector(c * (c - 1) // 2, linear, pairs))


class CountBuilder:
    def __init__(self, inputs):
        if not 1 <= inputs <= 13:
            raise ValueError('finite affine-count input budget required')
        self.inputs = inputs; self.width = inputs; self.gates = []

    def count(self, incoming):
        if not 2 <= len(incoming) <= 15:
            raise ValueError('bounded multi-input count cell required')
        bits = (len(incoming) // 2).bit_length()
        axes = list(range(self.width, self.width + bits)); self.width += bits
        if self.width > 48:
            raise ValueError('finite affine-count physical-state budget exceeded')
        total = add(*incoming)
        residual = add(total, expression(0, ((axis, -(2 << j)) for j, axis in enumerate(axes))))
        self.gates.append(dict(inputs=incoming, carry_axes=axes, residual=residual))
        return residual, [expression(0, [(axis, 1)]) for axis in axes]

    def majority(self, incoming):
        if len(incoming) != 3:
            raise ValueError('three majority inputs required')
        _, carries = self.count(incoming)
        return carries[0]

    def equal_mux(self, incoming):
        if len(incoming) != 4:
            raise ValueError('a,d,b,c equality-mux inputs required')
        a, d, b, c = incoming
        u = self.majority([a, d, b]); v = self.majority([a, d, c])
        return add(b, scale(u, -1), v)

    def coefficients(self):
        result = [0] * (1 + self.width * (self.width + 1) // 2)
        for gate in self.gates:
            result = [a + b for a, b in zip(result, root_coefficients(gate['residual'], self.width))]
        return result

    def proof_program(self):
        return dict(format='cryptoqubo.integer-affine-count-DAG.v1', free_inputs=self.inputs,
                    variables=self.width, gates=self.gates)


def verify(leaf):
    """Self-contained global energy proof and exhaustive finite zero graph."""
    program = leaf['affine_count_dag']; n = leaf['variables']; m = leaf['modulus']
    if (program['format'] != 'cryptoqubo.integer-affine-count-DAG.v1' or program['variables'] != n
            or not 1 <= n <= 48 or not 1 <= program['free_inputs'] <= 13 or not 2 <= m <= 32768
            or leaf['target'] != 1):
        raise ValueError('bounded exact inverse affine-count proof required')
    available = set(range(program['free_inputs'])); rebuilt = [0] * (1 + n * (n + 1) // 2)
    for gate in program['gates']:
        incoming, axes = gate['inputs'], gate['carry_axes']
        if (not 2 <= len(incoming) <= 15 or len(axes) != (len(incoming) // 2).bit_length()
                or len(set(axes)) != len(axes) or any(type(i) is not int or i not in range(n) or i in available for i in axes)):
            raise ValueError('fresh binary count digits in topological order required')
        for part in incoming:
            if expression(part['constant'], part['terms']) != part or type(part['constant']) is not int:
                raise ValueError('canonical integer affine cell input required')
            if any(i not in available for i, _ in part['terms']):
                raise ValueError('cyclic or unbound integer affine input')
        residual = add(*incoming, expression(0, ((axis, -(2 << j)) for j, axis in enumerate(axes))))
        if residual != gate['residual']:
            raise ValueError('count-root residual identity changed')
        rebuilt = [a + b for a, b in zip(rebuilt, root_coefficients(residual, n))]
        available.update(axes)
    if available != set(range(n)) or rebuilt != list(leaf['coefficients']) or any(type(v) is not int for v in leaf['coefficients']):
        raise ValueError('whole polynomial is not exactly the declared nonnegative root sum')
    # A second, differently implemented identity check: 0/single/pair values
    # determine a Boolean quadratic completely. Evaluate integer roots
    # directly rather than reusing their expansion formula.
    constant, linear, quadratic = _zero_auxiliary_terms(leaf['coefficients'], n)
    points = [0, *(1 << i for i in range(n)),
              *((1 << i) | (1 << j) for i in range(n) for j in range(i + 1, n))]
    for word in points:
        actual = constant + sum(v * ((word >> i) & 1) for i, v in enumerate(linear))
        actual += sum(v * ((word >> i) & 1) * ((word >> j) & 1) for (i, j), v in quadratic.items())
        roots = [value(gate['residual'], word) for gate in program['gates']]
        if actual != sum(t * (t - 1) // 2 for t in roots):
            raise ValueError('independent Boolean quadratic-basis root identity failed')
    for side in ('left', 'right'):
        weights = leaf[side + '_weights']
        if len(weights) != n or type(leaf[side + '_offset']) is not int or not 0 <= leaf[side + '_offset'] < m or any(type(v) is not int or not 0 <= v < m for v in weights):
            raise ValueError('complete normalized integer affine residue decoders required')
    if leaf['auxiliary_bits'] != sum(not a and not b for a, b in zip(leaf['left_weights'], leaf['right_weights'])):
        raise ValueError('affine-count hidden auxiliary accounting changed')
    zeros = []; covered = {}
    for raw in range(1 << program['free_inputs']):
        word = raw
        for gate in program['gates']:
            inputs = [value(part, word) for part in gate['inputs']]
            if any(v not in (0, 1) for v in inputs):
                raise ValueError('claimed Boolean virtual input is not Boolean on the prior zero domain')
            carry = sum(inputs) // 2
            for j, axis in enumerate(gate['carry_axes']):
                word |= ((carry >> j) & 1) << axis
            if value(gate['residual'], word) not in (0, 1):
                raise ValueError('nonzero constructed integer count root')
        x, y = ((leaf[s + '_offset'] + sum(v * ((word >> i) & 1)
                 for i, v in enumerate(leaf[s + '_weights']))) % m for s in ('left', 'right'))
        if x * y % m != 1:
            raise ValueError('affine-count zero graph has a false inverse pair')
        zeros.append(word); covered[x, y] = word
    expected = {(x, pow(x, -1, m)) for x in range(1, m) if math.gcd(x, m) == 1}
    if set(covered) != expected:
        raise ValueError('affine-count zero graph misses an inverse unit pair')
    proof = dict(status='exact_integer_affine_count_DAG_verified',
        global_nonnegativity_by_integer_root_identity=True,
        whole_polynomial_coefficientwise_reconstructed=True,
        independent_quadratic_basis_identity_points=len(points),
        every_native_zero_generated_by_topological_unique_count_digits=True,
        all_zero_words=sorted(zeros), unit_pairs=len(covered),
        witnesses=sorted((a, b, w) for (a, b), w in covered.items()),
        input_assignments_enumerated=1 << program['free_inputs'],
        native_assignments_proved_nonnegative=1 << n,
        invalid_semantic_gap_lower_bound=1, complete_native_cube_enumerated=False,
        uniform_inverse_family_proved=False)
    used = {i for gate in program['gates'] for part in gate['inputs'] for i, _ in part['terms']}
    terminals = [i for gate in program['gates'] for i in gate['carry_axes'] if i not in used]
    for word in zeros:
        for axis in terminals:
            wrong = word ^ (1 << axis)
            energy = constant + sum(v * ((wrong >> i) & 1) for i, v in enumerate(linear))
            energy += sum(v * ((wrong >> i) & 1) * ((wrong >> j) & 1) for (i, j), v in quadratic.items())
            if energy != 1:
                continue
            x, y = ((leaf[s + '_offset'] + sum(v * ((wrong >> i) & 1)
                     for i, v in enumerate(leaf[s + '_weights']))) % m for s in ('left', 'right'))
            if x * y % m != 1:
                proof.update(invalid_semantic_gap=1,
                    exact_gap_witness=dict(zero_word=word, flipped_axis=axis, invalid_word=wrong, energy=1))
                return proof
    return proof


def prune_unused(leaf):
    """Exact dead-output elimination, followed by a fresh root polynomial.

    Keep every free input and all digits of each live count. A discarded
    count has no readout or live descendant, and its unique valid extension
    exists for every preceding Boolean input. The returned leaf still needs
    the independent whole-program verify() call.
    """
    result = copy.deepcopy(leaf); program = result['affine_count_dag']
    live = set(range(program['free_inputs']))
    live.update(i for i, (a, b) in enumerate(zip(result['left_weights'], result['right_weights'])) if a or b)
    retained = []
    for gate in reversed(program['gates']):
        if any(i in live for i in gate['carry_axes']):
            retained.append(gate); live.update(gate['carry_axes'])
            live.update(i for part in gate['inputs'] for i, _ in part['terms'])
    retained.reverse(); order = sorted(live); mapping = {i: j for j, i in enumerate(order)}
    for gate in retained:
        gate['inputs'] = [expression(p['constant'], ((mapping[i], v) for i, v in p['terms'])) for p in gate['inputs']]
        gate['carry_axes'] = [mapping[i] for i in gate['carry_axes']]
        gate['residual'] = add(*gate['inputs'], expression(0,
            ((axis, -(2 << j)) for j, axis in enumerate(gate['carry_axes']))))
    program.update(variables=len(order), gates=retained)
    result.update(variables=len(order), pruned_unused_physical_states=[i for i in range(leaf['variables']) if i not in live])
    for side in ('left', 'right'):
        result[side + '_weights'] = [result[side + '_weights'][i] for i in order]
    q = [0] * (1 + len(order) * (len(order) + 1) // 2)
    for gate in retained:
        q = [a + b for a, b in zip(q, root_coefficients(gate['residual'], len(order)))]
    result['coefficients'] = q
    result.pop('verification', None); result.pop('metrics', None)
    result['auxiliary_bits'] = sum(not a and not b for a, b in zip(result['left_weights'], result['right_weights']))
    return result
