import itertools

from sat_qubo.majority_radix_qubo import (
  direct_power_two_majority_dag_qubo_r11,
  direct_power_two_majority_dag_qubo_r12,
  direct_power_two_majority_dag_qubo_r12_auxfree,
)
from sat_qubo.modular_qubo import qubo_energy


def test_majority_gate_gadget_truth_table():
  # Local coefficient order for (a,b,c,m,z).
  q = (0, 0, 0, 2, 2, 1, 1, -1, -1, 1, -1, -1, -1, -1, -1, 0)
  for a, b, c, m, z in itertools.product((0, 1), repeat=5):
    energy = qubo_energy(q, (a, b, c, m, z))
    valid = m == int(a + b + c >= 2)
    assert energy >= 0
    if valid:
      assert min(
        qubo_energy(q, (a, b, c, m, auxiliary))
        for auxiliary in (0, 1)
      ) == 0
    else:
      assert energy >= 1


def test_r11_majority_dag_compiler_metrics_and_witnesses():
  problem, encoding = direct_power_two_majority_dag_qubo_r11()
  assert problem.modulus == 2048
  assert problem.n == 29
  assert encoding.nsubs == 22
  assert problem.n + encoding.nsubs == 51
  assert max(map(abs, encoding.coefficients)) == 2
  assert encoding.coefficients[-1] == 0
  assert len(encoding.zero_witnesses) == 1024
  assert all(
    qubo_energy(encoding.coefficients, original, auxiliary) == 0
    for _semantic, original, auxiliary in encoding.zero_witnesses
  )


def test_r12_rebased_majority_dag_compiler():
  problem, encoding = direct_power_two_majority_dag_qubo_r12()
  assert problem.modulus == 4096
  assert problem.n == 35
  assert max(map(abs, encoding.coefficients)) == 2
  assert encoding.coefficients[-1] == 0
  assert len(encoding.zero_witnesses) == 2048
  assert all(
    qubo_energy(encoding.coefficients, original, auxiliary) == 0
    for _semantic, original, auxiliary in encoding.zero_witnesses
  )


def test_r12_rebased_auxfree_compiler():
  problem, encoding = direct_power_two_majority_dag_qubo_r12_auxfree()
  assert problem.modulus == 4096
  assert problem.n == 35
  assert encoding.nsubs == 0
  assert max(map(abs, encoding.coefficients)) == 3
  assert len(encoding.zero_witnesses) == 2048
  assert all(
    qubo_energy(encoding.coefficients, original) == 0
    for _semantic, original, _auxiliary in encoding.zero_witnesses
  )


def test_r12_balanced_cell_polynomial_identity_and_retargeting():
  problem, encoding = direct_power_two_majority_dag_qubo_r12_auxfree()
  nodes = ((0,25,26),(24,1,3),(0,25,4),(24,1,5),(24,1,6),
           (0,26,27),(24,2,5),(25,26,4),(27,28,11),
           (0,25,7),(24,2,6),(24,3,5),(0,27,19))
  for support in [(),*((i,) for i in range(35)),*itertools.combinations(range(35),2)]:
    bits=tuple(int(i in support) for i in range(35))
    energy=sum((bits[i]-bits[24+i])**2 for i in range(11))
    for gate,inputs in enumerate(nodes):
      a,b,c=(bits[i] for i in inputs); m=bits[11+gate]
      energy+=a*b+a*c+b*c-2*m*(a+b+c)+3*m
    assert energy == qubo_energy(encoding.coefficients,bits)
  retargeted,other = direct_power_two_majority_dag_qubo_r12_auxfree(37)
  assert other.coefficients == encoding.coefficients
  assert {semantic for semantic,_word,_aux in other.zero_witnesses} == {
    (a,37*pow(a,-1,4096)%4096) for a in range(1,4096,2)}
