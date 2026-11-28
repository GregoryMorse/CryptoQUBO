"""Finite terminal-MAJ3 coordinate rewriting, not a general inverse compiler.

Recover a DAG from a verified parent's complete zero chart. Only terminal
outputs may change coordinates: changing an internal output would invalidate
its descendants. Every proposed energy is a sum of nonnegative MAJ3 cells.
The finite orientation MILP has no arithmetic-feasibility responsibility.
"""
from itertools import combinations

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, restrict_coefficients, complement_shared_leaf


def majority_table(phase):
    if type(phase) is not int or not 0 <= phase < 8:
        raise ValueError('three Boolean input phases required')
    return [int((word ^ phase).bit_count() >= 2) for word in range(8)]


def affine_majority(phase):
    """Exact f = sign*MAJ(a,b,c) + constant + sum(linear_i*x_i)."""
    f = majority_table(phase)
    anf = f.copy()
    for i in range(3):
        for w in range(8):
            if w >> i & 1:
                anf[w] -= anf[w ^ (1 << i)]
    sign = -anf[7] // 2
    constant, linear = anf[0], [anf[1 << i] for i in range(3)]
    if sign not in (-1, 1) or any(
        f[w] != sign * int(w.bit_count() >= 2) + constant
        + sum(linear[i] * ((w >> i) & 1) for i in range(3)) for w in range(8)
    ):
        raise ValueError('signed majority affine identity failed')
    return sign, constant, linear


def cell_coefficients(variables, output, inputs, phase):
    """The exact nonnegative relation z=MAJ(phased inputs), unit gap."""
    majority_table(phase)  # Validate rather than silently truncating phase bits.
    if len(set((output, *inputs))) != 4 or len(inputs) != 3:
        raise ValueError('four distinct cell coordinates required')
    # ab+ac+bc + z*(3-2a-2b-2c).
    local = _zero_auxiliary_vector(0, [0, 0, 0, 3],
        {(0, 1): 1, (0, 2): 1, (1, 2): 1, (0, 3): -2, (1, 3): -2, (2, 3): -2})
    aliases = [(axis, (phase >> j) & 1, 1 - 2 * ((phase >> j) & 1))
               for j, axis in enumerate(inputs)] + [(output, 0, 1)]
    return list(restrict_coefficients(local, aliases, variables))


def extract_circuit(parent, *, maximum_variables=24):
    """Deterministic greedy chart recognition, not a native-cube oracle.

    The default24-bit budget is unchanged. An explicit28-bit opt-in only
    permits recognition on at most8192 supplied chart words; it neither
    certifies the old polynomial globally nor relaxes any full-cube guard.
    """
    n = parent['variables']
    if maximum_variables not in (24, 28):
        raise ValueError('explicit bounded majority chart-recognition budget required')
    if parent['target'] != 1 or parent['auxiliary_bits'] or not 1 <= n <= maximum_variables:
        raise ValueError('small zero-auxiliary unit parent required')
    zeros = parent.get('verification', {}).get('all_zero_words')
    if not isinstance(zeros, (list, tuple)) or not zeros:
        raise ValueError('complete audited zero chart required')
    if len(zeros) > 8192:
        raise ValueError('bounded majority chart-recognition row budget exceeded')
    inputs = [i for i, w in enumerate(parent['right_weights']) if w]
    states = [i for i, w in enumerate(parent['left_weights']) if w and i not in inputs]
    if len(inputs) + len(states) != n or len(zeros) != 1 << len(inputs):
        raise ValueError('unique state per complete opposite-port cube required')
    words = {}
    residues = set()
    constant, linear, pairs = _zero_auxiliary_terms(parent['coefficients'], n)
    for word in zeros:
        if type(word) is not int or not 0 <= word < 1 << n:
            raise ValueError('invalid zero word')
        key = sum(((word >> axis) & 1) << j for j, axis in enumerate(inputs))
        if key in words:
            raise ValueError('ambiguous state chart')
        words[key] = word
        L, R = (parent[s + '_offset'] + sum(w * ((word >> i) & 1)
                    for i, w in enumerate(parent[s + '_weights'])) for s in ('left', 'right'))
        energy = constant + sum(v * ((word >> i) & 1) for i, v in enumerate(linear))
        energy += sum(v * ((word >> i) & 1) * ((word >> j) & 1) for (i, j), v in pairs.items())
        if energy or L * R % parent['modulus'] != 1:
            raise ValueError('source zero chart failed literal replay')
        residues.add(R % parent['modulus'])
    if len(residues) != len(zeros):
        raise ValueError('opposite-port cube must bijectively label the units')
    ordered = [words[i] for i in range(1 << len(inputs))]
    mask = (1 << len(ordered)) - 1
    columns = {i: sum(((w >> i) & 1) << j for j, w in enumerate(ordered)) for i in range(n)}
    available, remaining, cells = inputs.copy(), set(states), []
    while remaining:
        found = None
        for output in sorted(remaining):
            for triple in combinations(available, 3):
                for phase in range(8):
                    a, b, c = [columns[i] ^ (mask if phase >> k & 1 else 0)
                               for k, i in enumerate(triple)]
                    if (a & b) | (a & c) | (b & c) == columns[output]:
                        found = dict(output=output, inputs=list(triple), phase=phase)
                        break
                if found is not None:
                    break
            if found is not None:
                break
        if found is None:
            break
        cells.append(found)
        remaining.remove(found['output'])
        available.append(found['output'])
    used = {i for cell in cells for i in cell['inputs']}
    return dict(input_axes=inputs, cells=cells, unresolved_outputs=sorted(remaining),
        terminal_outputs=[c['output'] for c in cells if c['output'] not in used],
        source_fingerprint=inverse_leaf_fingerprint(parent),
        complete_source_zero_words=len(zeros), greedy_recognition_is_NOT_exhaustive=True)


def reconstruct(parent, circuit, phases, *, allow_decoder_nulls=False):
    """Fresh gate-sum energy, exact affine readout transport at terminals only."""
    if circuit['source_fingerprint'] != inverse_leaf_fingerprint(parent) or circuit['unresolved_outputs']:
        raise ValueError('complete source-bound majority DAG required')
    n, m = parent['variables'], parent['modulus']
    phase_map = {int(k): v for k, v in phases.items()}
    expected = set(circuit['terminal_outputs'])
    if set(phase_map) != expected:
        raise ValueError('all and only terminal outputs may be reoriented')
    left = list(parent['left_weights']); right = list(parent['right_weights'])
    offset = parent['left_offset']; right_offset = parent['right_offset']
    q = [0] * (1 + n + n * (n - 1) // 2)
    for cell in circuit['cells']:
        s, triple, old = cell['output'], cell['inputs'], cell['phase']
        phase = phase_map[s] if s in expected else old
        piece = cell_coefficients(n, s, triple, phase)
        q = [a + b for a, b in zip(q, piece)]
        if s not in expected:
            continue
        sign, c, linear = affine_majority(old)
        new_sign, d, new_linear = affine_majority(phase)
        scale = sign * new_sign
        w = parent['left_weights'][s]
        left[s] = w * scale % m
        offset += w * (c - scale * d)
        for i, a, b in zip(triple, linear, new_linear):
            left[i] = (left[i] + w * (a - scale * b)) % m
        w = parent['right_weights'][s]
        right[s] = w * scale % m
        right_offset += w * (c - scale * d)
        for i, a, b in zip(triple, linear, new_linear):
            right[i] = (right[i] + w * (a - scale * b)) % m
    nulls = sum(not a and not b for a, b in zip(left, right))
    if nulls and not allow_decoder_nulls:
        raise ValueError('coordinate rewrite created a hidden auxiliary')
    return dict(modulus=m, target=1, variables=n, auxiliary_bits=nulls,
        left_offset=offset % m, left_weights=left,
        right_offset=right_offset % m, right_weights=right,
        coefficients=q, interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,
        source_variables=n,
        source_variable_count_meaning='immediate verified shared parent width, NOT a disjoint factor-interface count',
        construction='sum_of_verified_MAJ3_cells_with_terminal_coordinate_reorientation',
        source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent)),
        terminal_majority_phases=phase_map, uniform_linear_recurrence_proved=False,
        global_minimality_proved=False)


def optimize(parent, circuit, seconds=15, *, zero_input_word=None):
    """Tiny finite lex MILP: maxQ, NNZ, L1. No global optimality claim.

    Optionally gauge each choice about the SAME free-input assignment and
    its own forced outputs. Terminal output gauges may differ by choice;
    no descendant consumes them. This removes a spurious constant-energy
    cost without changing the relation or substituting nonlinear expressions.
    """
    import gurobipy as gp
    if circuit['unresolved_outputs']:
        return dict(status='greedy_MAJ3_recognition_incomplete_NOT_infeasibility',
                    unresolved_outputs=circuit['unresolved_outputs'], candidate=None)
    n = parent['variables']
    width = 1 + n + n * (n - 1) // 2
    fixed = [0] * width
    choices = {}
    gauge = {}
    if zero_input_word is not None:
        if type(zero_input_word) is not int or not 0 <= zero_input_word < 1 << len(circuit['input_axes']):
            raise ValueError('bounded complete free-input gauge word required')
        gauge = {axis: zero_input_word >> j & 1 for j, axis in enumerate(circuit['input_axes'])}
        for cell in circuit['cells']:
            if cell['output'] not in circuit['terminal_outputs']:
                gauge[cell['output']] = int(sum(gauge[i] ^ (cell['phase'] >> j & 1)
                    for j, i in enumerate(cell['inputs'])) >= 2)

    def piece(cell, phase):
        q = cell_coefficients(n, cell['output'], cell['inputs'], phase)
        if zero_input_word is None:
            return q
        bits = dict(gauge)
        bits[cell['output']] = int(sum(gauge[i] ^ (phase >> j & 1)
            for j, i in enumerate(cell['inputs'])) >= 2)
        return list(restrict_coefficients(q,
            [(i, bits.get(i, 0), 1 - 2 * bits.get(i, 0)) for i in range(n)], n))

    for cell in circuit['cells']:
        s = cell['output']
        if s in circuit['terminal_outputs']:
            choices[s] = [piece(cell, p) for p in range(8)]
        else:
            fixed = [a + b for a, b in zip(fixed, piece(cell, cell['phase']))]
    bound = 4 * len(circuit['cells']) + 1
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        with gp.Model(env=env) as model:
            model.Params.TimeLimit = seconds
            model.Params.Threads = 1
            model.Params.MIPGap = 0
            x = model.addVars(list(choices), range(8), vtype=gp.GRB.BINARY)
            for s in choices:
                model.addConstr(gp.quicksum(x[s, p] for p in range(8)) == 1)
            q = [fixed[k] + gp.quicksum(v[p][k] * x[s, p] for s, v in choices.items()
                                       for p in range(8) if v[p][k]) for k in range(width)]
            cap = model.addVar(lb=0, ub=bound, vtype=gp.GRB.INTEGER)
            nnz = model.addVars(width, vtype=gp.GRB.BINARY)
            absolute = model.addVars(width, lb=0, ub=bound, vtype=gp.GRB.INTEGER)
            for k in range(width):
                model.addConstr(q[k] <= cap)
                model.addConstr(q[k] >= -cap)
                model.addConstr(q[k] <= bound * nnz[k])
                model.addConstr(q[k] >= -bound * nnz[k])
                model.addConstr(absolute[k] >= q[k])
                model.addConstr(absolute[k] >= -q[k])
            stages = []
            for name, objective in (('maxQ', cap), ('nnz', nnz.sum()), ('L1', absolute.sum())):
                model.setObjective(objective)
                model.optimize()
                if not model.SolCount:
                    return dict(status='finite_orientation_solve_unresolved', candidate=None, stages=stages)
                value = round(model.ObjVal)
                stages.append(dict(objective=name, value=value, solver_status=model.Status,
                                   finite_model_optimal=model.Status == gp.GRB.OPTIMAL))
                phases = {s: max(range(8), key=lambda p: x[s, p].X) for s in choices}
                if model.Status != gp.GRB.OPTIMAL:
                    break
                if name != 'L1':
                    model.addConstr(objective == value)
    candidate = reconstruct(parent, circuit, phases)
    if zero_input_word is not None:
        for cell in circuit['cells']:
            phase = phases.get(cell['output'], cell['phase'])
            gauge[cell['output']] = int(sum(gauge[i] ^ (phase >> j & 1)
                for j, i in enumerate(cell['inputs'])) >= 2)
        candidate = complement_shared_leaf(candidate, sum(bit << i for i, bit in gauge.items()))
        candidate['selected_zero_input_word'] = zero_input_word
    return dict(status='finite_terminal_orientation_candidate_constructed', candidate=candidate,
                selected_phases=phases, selected_zero_input_word=zero_input_word, stages=stages,
                global_quadratization_optimality_claimed=False)


def optimize_global_gauge(parent, circuit, seconds=20, *, allow_decoder_nulls=False):
    """Joint exact coordinate gauges and terminal phases on a fixed MAJ3 DAG.

    Internal phases are NOT independent rewrites: each is constrained by
    p'_ijk = p_ijk XOR gauge(input_i) XOR gauge(output). Terminal phases
    can change by the existing affine-majority decoder transport. Thus every
    feasible point reconstructs a fresh, equivalent nonnegative gate sum.
    This finite MILP does not discover an inverse DAG or reduce its width.
    """
    import gurobipy as gp
    if circuit['unresolved_outputs'] or circuit['source_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('complete source-bound majority DAG required')
    n = parent['variables']; cells = circuit['cells']; terminals = set(circuit['terminal_outputs'])
    width = 1 + n + n * (n - 1) // 2
    pieces = [[cell_coefficients(n, cell['output'], cell['inputs'], phase)
               for phase in range(8)] for cell in cells]
    bound = 4 * len(cells) + 1
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        with gp.Model(env=env) as model:
            model.Params.Threads = 1; model.Params.TimeLimit = seconds; model.Params.MIPGap = 0
            x = model.addVars(len(cells), range(8), vtype=gp.GRB.BINARY)
            gauge = model.addVars(n, vtype=gp.GRB.BINARY)
            for output in terminals:
                model.addConstr(gauge[output] == 0)
            for k, cell in enumerate(cells):
                model.addConstr(gp.quicksum(x[k, p] for p in range(8)) == 1)
                if cell['output'] in terminals:
                    continue
                for j, axis in enumerate(cell['inputs']):
                    phase_bit = gp.quicksum(x[k, p] for p in range(8) if p >> j & 1)
                    carry = model.addVar(vtype=gp.GRB.BINARY)
                    old = cell['phase'] >> j & 1
                    model.addConstr(gauge[axis] + gauge[cell['output']] - 2 * carry
                                    == old + (1 - 2 * old) * phase_bit)
            q = [gp.quicksum(pieces[k][p][i] * x[k, p] for k in range(len(cells))
                             for p in range(8) if pieces[k][p][i]) for i in range(width)]
            cap = model.addVar(lb=0, ub=bound, vtype=gp.GRB.INTEGER)
            nonzero = model.addVars(width, vtype=gp.GRB.BINARY)
            absolute = model.addVars(width, lb=0, ub=bound, vtype=gp.GRB.INTEGER)
            for i in range(width):
                model.addConstr(q[i] <= cap); model.addConstr(q[i] >= -cap)
                model.addConstr(q[i] <= bound * nonzero[i]); model.addConstr(q[i] >= -bound * nonzero[i])
                model.addConstr(absolute[i] >= q[i]); model.addConstr(absolute[i] >= -q[i])
            stages = []
            for name, objective in (('maxQ', cap), ('nnz', nonzero.sum()), ('L1', absolute.sum())):
                model.setObjective(objective); model.optimize()
                if not model.SolCount:
                    return dict(status='finite_global_gauge_unresolved', candidate=None, stages=stages)
                value = round(model.ObjVal)
                stages.append(dict(objective=name, value=value, solver_status=model.Status,
                                   finite_model_optimal=model.Status == gp.GRB.OPTIMAL))
                phases = {cell['output']: max(range(8), key=lambda p: x[k, p].X)
                          for k, cell in enumerate(cells)}
                bits = [round(gauge[i].X) for i in range(n)]
                if model.Status != gp.GRB.OPTIMAL:
                    break
                if name != 'L1':
                    model.addConstr(objective == value)
    terminal_phases = {}
    for cell in cells:
        if cell['output'] in terminals:
            terminal_phases[cell['output']] = phases[cell['output']] ^ sum(
                bits[axis] << j for j, axis in enumerate(cell['inputs']))
        else:
            expected = cell['phase'] ^ sum((bits[axis] ^ bits[cell['output']]) << j
                                          for j, axis in enumerate(cell['inputs']))
            if phases[cell['output']] != expected:
                raise AssertionError('internal coordinate-gauge parity constraint failed')
    candidate = reconstruct(parent, circuit, terminal_phases, allow_decoder_nulls=allow_decoder_nulls)
    word = sum(bit << i for i, bit in enumerate(bits))
    candidate = complement_shared_leaf(candidate, word)
    expected_q = [0] * width
    for cell in cells:
        piece = cell_coefficients(n, cell['output'], cell['inputs'], phases[cell['output']])
        expected_q = [a + b for a, b in zip(expected_q, piece)]
    if list(candidate['coefficients']) != expected_q:
        raise AssertionError('global orientation does not reconstruct coefficientwise')
    candidate['construction'] = 'source_bound_MAJ3_DAG_global_coordinate_gauge_and_terminal_reorientation'
    return dict(status='finite_global_gauge_candidate_constructed', candidate=candidate,
        selected_phases=terminal_phases, gauged_cell_phases=phases,
        selected_complement_gauge_word=word, stages=stages,
        global_quadratization_optimality_claimed=False)
