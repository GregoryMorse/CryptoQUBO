module
public import CryptoQUBO.OlderCircuitAuxiliaryCounts
public import CryptoQUBO.CurrentCircuitTseitinQubo
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem older_gate_clause_literal_count {n : Nat} (output : Fin n) (g : CircuitGate n)
    (row : List (IndexedClauseLiteral n)) (h : row ∈ currentMethodGateClauses output g) :
    row.length = g.arity + 1 := by
  obtain ⟨cs, hc, rfl⟩ := List.mem_map.mp h
  obtain ⟨model, _, rfl⟩ := List.mem_map.mp hc
  simp [currentMethodPullbackClause, currentMethodForbiddenLiterals]

theorem older_binary_circuit_clause_arity {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) (row : List (IndexedClauseLiteral (n+k)))
    (h : row ∈ currentMethodCircuitClauses c) : row.length ≤ 3 := by
  induction c with
  | empty => simp [currentMethodCircuitClauses] at h
  | @append k prior gate ih =>
    obtain ⟨hp, hg⟩ := binary
    rcases List.mem_append.mp h with h | h
    · have he := older_gate_clause_literal_count _ _ row h
      simpa [liftCircuitGate, hg] using Nat.le_of_eq he
    · obtain ⟨cs, hc, rfl⟩ := List.mem_map.mp h
      simpa [currentMethodPullbackClause] using ih hp cs hc

theorem older_binary_assertion_clause_arity {n k m : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) (outputs : Fin m → Fin (n+k)) (target : Assignment m)
    (row : List (IndexedClauseLiteral (n+k)))
    (h : row ∈ currentMethodCircuitAssertionClauses c outputs target) : row.length ≤ 3 := by
  rcases List.mem_append.mp h with h | h
  · exact older_binary_circuit_clause_arity c binary row h
  · obtain ⟨i, rfl⟩ := List.mem_ofFn.mp h
    simp

end CryptoQUBO
