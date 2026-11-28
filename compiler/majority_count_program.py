"""Exact bridge between physical-literal MAJ DAGs and integer-root proofs."""
from compiler.affine_count_circuit import expression, add, verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def circuit_from_leaf(leaf):
    proof = verify(leaf); program = leaf['affine_count_dag']; cells = []
    for gate in program['gates']:
        if len(gate['inputs']) != 3 or len(gate['carry_axes']) != 1:
            raise ValueError('only single-output physical-literal majority count cells accepted')
        inputs = []; phase = 0
        for j, part in enumerate(gate['inputs']):
            if (len(part['terms']) != 1 or part['constant'] not in (0, 1)
                    or part['terms'][0][1] != 1 - 2 * part['constant']):
                raise ValueError('virtual majority port needs a different orientation model')
            inputs.append(part['terms'][0][0]); phase |= part['constant'] << j
        cells.append(dict(output=gate['carry_axes'][0], inputs=inputs, phase=phase))
    used = {i for cell in cells for i in cell['inputs']}
    return dict(input_axes=list(range(program['free_inputs'])), cells=cells,
        unresolved_outputs=[], terminal_outputs=[c['output'] for c in cells if c['output'] not in used],
        source_fingerprint=inverse_leaf_fingerprint(leaf),
        complete_source_zero_words=len(proof['all_zero_words']),
        exact_program_bridge_NOT_greedy_recognition=True)


def attach_proof(leaf, circuit, phases):
    gates = []
    for cell in circuit['cells']:
        phase = phases.get(cell['output'], phases.get(str(cell['output'])))
        if phase is None or type(phase) is not int or not 0 <= phase < 8:
            raise ValueError('complete actual gauged cell phases required')
        incoming = [expression((phase >> j) & 1, [(axis, 1 - 2 * ((phase >> j) & 1))])
                    for j, axis in enumerate(cell['inputs'])]
        gates.append(dict(inputs=incoming, carry_axes=[cell['output']],
            residual=add(*incoming, expression(0, [(cell['output'], -2)]))))
    leaf['affine_count_dag'] = dict(format='cryptoqubo.integer-affine-count-DAG.v1',
        free_inputs=len(circuit['input_axes']), variables=leaf['variables'], gates=gates)
    if circuit['input_axes'] != list(range(len(circuit['input_axes']))):
        raise ValueError('explicit free input renumbering required before count-proof bridge')
    return leaf
