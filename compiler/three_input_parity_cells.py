"""Solver-free max|Q|<=2 cells for ALL three-input Boolean parity readouts.

Affine input/output parts are decoded by XOR,not materialized as a free
ordinary circuit output wire. The16affine cosets have0/1/2physical states:
one-edge=complementedAND2,triangle=complementedMAJ3,two-edge=twoAND2,
cubic=MAJ3+AND2 with an output gauge. Every primitive sum has maxQ<=2.
This is a bounded local technology compiler,NOT a multiplication compiler.
No global minimality or novelty relative to the literature is asserted.
"""
from itertools import combinations


def truth_from_anf(quadratic, cubic, *, linear=0, constant=0):
    if (type(quadratic) is not int or not 0 <= quadratic < 8 or cubic not in (0, 1)
            or type(linear) is not int or not 0 <= linear < 8 or constant not in (0, 1)):
        raise ValueError('three-input Boolean ANF parameters required')
    truth = 0
    for word in range(8):
        x = [word >> i & 1 for i in range(3)]
        value = constant ^ ((linear & word).bit_count() & 1) ^ (cubic*x[0]*x[1]*x[2])
        for bit, (i, j) in enumerate(combinations(range(3), 2)):
            if quadratic >> bit & 1:
                value ^= x[i]*x[j]
        truth |= value << word
    return truth


def compile_truth(truth):
    if type(truth) is not int or not 0 <= truth < 256:
        raise ValueError('complete three-input Boolean truth byte required')
    anf = [truth >> i & 1 for i in range(8)]
    for bit in range(3):
        for mask in range(8):
            if mask >> bit & 1:
                anf[mask] ^= anf[mask ^ (1 << bit)]
    constant = anf[0]
    linear = sum(anf[1 << i] << i for i in range(3))
    edges = [(i, j) for i, j in combinations(range(3), 2) if anf[(1 << i) | (1 << j)]]
    gates = []
    if anf[7]:
        # Every cubic coset is a product of literals plus an affine part.
        # For literals A,B,C,use h=MAJ(!A,B,C),g=(!A)&h;
        # h XORg=A*B*C. A zero-phase distinguished input keeps maxQ2.
        # The all-negative case uses the complemented h coordinate.
        e = [anf[6], anf[5], anf[3]]
        a = next((i for i in range(3) if not e[i]), 0)
        b, c = [i for i in range(3) if i != a]
        # With two negative literals,the ungauged constant would be3.
        # Complement h in the two/three-negative cases:all coefficients,
        # INCLUDING the constant,then remain within2.
        hflip = int(sum(e) >= 2)
        gates = [dict(kind='MAJ', inputs=[a, b, c], phases=[e[a]^1, e[b], e[c]], output_phase=hflip),
                 dict(kind='AND', inputs=[a, 3], phases=[e[a]^1, hflip], output_phase=0)]
        constant ^= e[0]*e[1]*e[2] ^ hflip
        linear ^= (e[1]*e[2]) | ((e[0]*e[2]) << 1) | ((e[0]*e[1]) << 2)
        output_mask = [1, 1]
    elif len(edges) == 3:
        gates = [dict(kind='MAJ', inputs=[0, 1, 2], phases=[1, 0, 0])]
        linear ^= 6
        output_mask = [1]
    elif edges:
        if len(edges) == 1:
            i, j = edges[0]
            gates = [dict(kind='AND', inputs=[i, j], phases=[1, 0])]
            linear ^= 1 << j
        else:
            a = next(iter(set(edges[0]) & set(edges[1])))
            others = [next(i for i in pair if i != a) for pair in edges]
            gates = [dict(kind='AND', inputs=[a, b], phases=[1, 0]) for b in others]
            linear ^= sum(1 << i for i in others)
        output_mask = [1]*len(gates)
    else:
        output_mask = []
    n = 3+len(gates)
    for gate in gates:
        gate.setdefault('output_phase', 0)
    linear_Q = [0]*n
    pairs = {(i, j): 0 for i, j in combinations(range(n), 2)}
    offset = 0
    for j, gate in enumerate(gates):
        c = sum(gate['phases'])-2*gate['output_phase']
        w = [0]*n
        for i, flip in zip(gate['inputs'], gate['phases']):
            w[i] += 1 if not flip else -1
        w[3+j] = 2 if gate['output_phase'] else -2
        offset += c*(c-1)//2
        for i in range(n):
            numerator = w[i]*(w[i]+2*c-1)
            if numerator % 2:
                raise ValueError('root expansion unexpectedly fractional')
            linear_Q[i] += numerator//2
        for i, k in pairs:
            pairs[i, k] += w[i]*w[k]
    coefficients = [*linear_Q, *pairs.values(), offset]
    if max(map(abs, coefficients), default=0) > 2:
        raise ValueError('three-input technology cell exceeded proven intrinsic coefficient cap2')
    return dict(format='cryptoqubo.three-input-parity-cell.v1', truth_byte=truth,
                input_variables=3, physical_state_cost=len(gates), variables=n, gates=gates,
                decoder_constant=constant, decoder_input_mask=linear, decoder_output_mask=output_mask,
                coefficients=coefficients, maxQ=max(map(abs, coefficients), default=0),
                nnz=sum(bool(c) for c in coefficients[:-1]),
                output_interface='affine_XOR_readout_NOT_an_unconditionally_free_materialized_circuit_wire',
                ordinary_gate_output_auxiliary_optimality_NOT_claimed=True)


def verify(cell):
    if cell != compile_truth(cell['truth_byte']):
        raise ValueError('three-input parity cell differs from its exact compiler')
    n = cell['variables']
    expected_zero_words = set()
    for x in range(8):
        values = [x >> i & 1 for i in range(3)]
        for gate in cell['gates']:
            inputs = [values[i] ^ flip for i, flip in zip(gate['inputs'], gate['phases'])]
            values.append((sum(inputs)//2) ^ gate['output_phase'])
        decoded = cell['decoder_constant'] ^ ((cell['decoder_input_mask'] & x).bit_count() & 1)
        for active, value in zip(cell['decoder_output_mask'], values[3:]):
            decoded ^= active*value
        if decoded != (cell['truth_byte'] >> x & 1):
            raise ValueError('compiled parity readout differs from truth table')
        expected_zero_words.add(sum(v << i for i, v in enumerate(values)))
    actual = set()
    for word in range(1 << n):
        bits = [word >> i & 1 for i in range(n)]
        energy = cell['coefficients'][-1]+sum(a*b for a, b in zip(cell['coefficients'][:n], bits))
        energy += sum(q*bits[i]*bits[j] for q, (i, j) in zip(cell['coefficients'][n:-1], combinations(range(n), 2)))
        if energy < 0:
            raise ValueError('negative energy in local technology cell')
        if not energy:
            actual.add(word)
    if actual != expected_zero_words:
        raise ValueError('local zero graph does not have unique complete gate outputs')
    return dict(all_boolean_vertices_verified=1 << n, complete_input_words=8,
                unique_physical_output_graph=True, exact_parity_readout=True,
                intrinsic_maxQ_bound=2)


def templates():
    return [dict(quadratic_anf_mask=q, cubic_anf_bit=c, **compile_truth(truth_from_anf(q, c)))
            for c in (0, 1) for q in range(8)]
