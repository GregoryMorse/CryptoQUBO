import itertools

from sat_qubo.majority_radix_qubo import (
    _identify_existing_source_ports,
    direct_power_two_majority_dag_qubo_r11,
    direct_power_two_majority_dag_qubo_r11_auxfree,
    direct_power_two_zero_offset_majority_qubo_r11,
)
from sat_qubo.modular_qubo import qubo_energy
from scripts.wrap_affine_unit_leaf import restriction_vectors


def test_exact_alias_identity_on_a_complete_quadratic_interpolation_basis():
    problem, source = direct_power_two_majority_dag_qubo_r11()
    restricted, aliases = _identify_existing_source_ports(problem, source)
    assert len(aliases) == source.nsubs == 22
    assert not restricted.nsubs
    # Equality on 0, all singleton words and all two-bit words proves equality
    # of these multilinear quadratic polynomials on the ENTIRE Boolean cube.
    supports = [(), *((i,) for i in range(problem.n)),
                *itertools.combinations(range(problem.n), 2)]
    for support in supports:
        bits = tuple(int(i in support) for i in range(problem.n))
        auxiliary = tuple(bits[index] for index in aliases)
        assert qubo_energy(restricted.coefficients, bits) == qubo_energy(
            source.coefficients, bits, auxiliary)


def test_auxfree_majority_leaf_retains_all_unit_semantics_and_metrics():
    problem, encoding = direct_power_two_majority_dag_qubo_r11_auxfree()
    assert problem.n == 29 and encoding.nsubs == 0
    assert max(map(abs, encoding.coefficients)) == 3
    expected = {(a, pow(a, -1, 2048)) for a in range(1, 2048, 2)}
    assert {semantic for semantic, _word, _aux in encoding.zero_witnesses} == expected
    assert all(qubo_energy(encoding.coefficients, word) == 0
               for _semantic, word, _aux in encoding.zero_witnesses)


def test_wrapper_has_full_interfaces_exact_restrictions_and_no_auxiliaries():
    source_problem, source = direct_power_two_majority_dag_qubo_r11_auxfree()
    problem, wrapped = direct_power_two_zero_offset_majority_qubo_r11()
    assert problem.n == 31 and wrapped.nsubs == 0
    assert max(map(abs, wrapped.coefficients)) == 3
    assert len(wrapped.zero_witnesses) == 1024
    for basis in (problem.left_basis, problem.right_basis):
        residues = {0}
        for weight in basis:
            residues |= {(value + weight) % problem.modulus for value in tuple(residues)}
        assert residues == set(range(2048))
    restrictions = restriction_vectors(wrapped.coefficients, len(source_problem.left_basis), source_problem.n)
    for (a, b), restricted in restrictions.items():
        assert restricted == (*source.coefficients[:-1], source.coefficients[-1] + 1 - a * b)


def test_retargeting_by_a_unit_preserves_polynomial_and_all_semantics():
    problem, encoding = direct_power_two_zero_offset_majority_qubo_r11(37)
    _base, base_encoding = direct_power_two_zero_offset_majority_qubo_r11()
    assert encoding.coefficients == base_encoding.coefficients
    assert {semantic for semantic, _word, _aux in encoding.zero_witnesses} == {
        (a, 37 * pow(a, -1, 2048) % 2048) for a in range(1, 2048, 2)}


def test_source_is_exactly_the_sum_of_independently_verified_local_relations():
    # Independent reconstruction of the finite nine-gate graph, including
    # every equality chain. Interpolation proves the polynomial identity
    # without attempting to allocate the 2**51 source Boolean cube.
    gates = ((0, 1, 2), (0, 1, 3), (0, 1, 4), (0, 1, 5), (0, 1, 6),
             (0, 2, 3), (0, 2, 5), (1, 2, 4), (3, 4, 'm0'))
    occurrences = {i: [] for i in range(10)}
    for gate, inputs in enumerate(gates):
        for position, signal in enumerate(inputs):
            if isinstance(signal, int):
                occurrences[signal].append((gate, position))
    next_duplicate = 29
    equalities, inputs_by_gate = [], {}
    for raw in range(10):
        count = max(0, len(occurrences[raw]) - 2)
        chain = [19 + raw, raw, *range(next_duplicate, next_duplicate + count)]
        next_duplicate += count
        equalities.extend(zip(chain, chain[1:]))
        inputs_by_gate.update(zip(occurrences[raw], chain))
    assert next_duplicate == 42

    def gate_energy(a, b, c, m, z):
        return a*b + a*c + b*c - (m+z)*(a+b+c) - m*z + 2*m + 2*z

    for values in itertools.product((0, 1), repeat=5):
        a, b, c, m, z = values
        energy = gate_energy(*values)
        assert energy >= 0
        assert (energy == 0) == (m == int(a+b+c >= 2) and z == m)

    def independent_energy(bits):
        energy = sum((bits[a] - bits[b])**2 for a, b in equalities)
        for gate, inputs in enumerate(gates):
            nodes = [inputs_by_gate[gate, position] if isinstance(signal, int) else 10
                     for position, signal in enumerate(inputs)]
            energy += gate_energy(*(bits[node] for node in nodes), bits[10+gate], bits[42+gate])
        return energy

    problem, source = direct_power_two_majority_dag_qubo_r11()
    total = problem.n + source.nsubs
    for support in [(), *((i,) for i in range(total)), *itertools.combinations(range(total), 2)]:
        bits = tuple(int(i in support) for i in range(total))
        assert independent_energy(bits) == qubo_energy(source.coefficients, bits[:29], bits[29:])


def test_placed_leaf_is_a_sum_of_nonnegative_copy_and_majority_cells():
    problem, encoding = direct_power_two_majority_dag_qubo_r11_auxfree()
    inputs = ((0,1,2),(0,20,3),(19,1,4),(19,20,5),(0,1,6),
              (19,2,3),(19,21,5),(20,21,4),(22,23,10))
    for a,b,c,m in itertools.product((0,1), repeat=4):
        value = a*b+a*c+b*c-2*m*(a+b+c)+3*m
        assert value >= 0
        assert (value == 0) == (m == int(a+b+c >= 2))
    for support in [(), *((i,) for i in range(29)), *itertools.combinations(range(29), 2)]:
        bits = tuple(int(i in support) for i in range(29))
        independent = sum((bits[i]-bits[19+i])**2 for i in range(10))
        for gate, nodes in enumerate(inputs):
            a,b,c = (bits[i] for i in nodes)
            m = bits[10+gate]
            independent += a*b+a*c+b*c-2*m*(a+b+c)+3*m
        assert independent == qubo_energy(encoding.coefficients, bits)
