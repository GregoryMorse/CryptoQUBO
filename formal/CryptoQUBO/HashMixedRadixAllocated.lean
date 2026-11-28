module
public import CryptoQUBO.HashMixedRadixQubo
public import CryptoQUBO.BlockAdditionQuboCoefficients
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- One shared auxiliary assignment simultaneously realizes every carry bit. -/
theorem hash_carry_assignment_pack (n k : Nat) (bits : Fin n → Assignment k) :
    ∃ s : Assignment (n*k), ∀ i j, s (additionPairIndex i j) = bits i j := by
  classical
  let ij : Fin (n*k) → Fin n × Fin k := fun p =>
    ⟨Classical.choose (addition_pair_index_surjective p),
      Classical.choose (Classical.choose_spec (addition_pair_index_surjective p))⟩
  have hp : ∀ p, additionPairIndex (ij p).1 (ij p).2 = p := fun p =>
    Classical.choose_spec (Classical.choose_spec (addition_pair_index_surjective p))
  refine ⟨fun p => bits (ij p).1 (ij p).2, ?_⟩
  intro i j
  obtain ⟨hi,hj⟩ := addition_pair_index_injective _ _ _ _ (hp (additionPairIndex i j))
  change bits (ij (additionPairIndex i j)).1 (ij (additionPairIndex i j)).2 = bits i j
  rw [hi,hj]

/-- Primary bit maps may share wires; all carry bits occupy disjoint auxiliaries. -/
def hashMixedAllocatedQubo {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) : Quadratic (P+n*k) :=
  hashMixedBinaryQubo m n k w
    (fun j i d => inputIndex P (n*k) (a j i d))
    (fun i d => inputIndex P (n*k) (out i d))
    (fun i d => auxIndex P (n*k) (additionPairIndex i d))

theorem hash_mixed_allocated_qubo_eval {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (x : Assignment P) (s : Assignment (n*k)) :
    (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s) =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) 0
        (fun i => binaryValue k (fun d => s (additionPairIndex i d))) := by
  simp only [hashMixedAllocatedQubo, hash_mixed_binary_qubo_eval,
    joinAssignment_input, joinAssignment_aux]

/-- Full local addition encoding, with actual coefficients and common witnesses.
No premise asserts semantic preservation: witnesses are derived from the carry proof. -/
theorem hash_mixed_allocated_addition_encodes {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (n*k)) =>
      (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s))
      (fun x => hashMixedValue n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d)))) %
          hashMixedModulus n (fun i => 2^(w i)) =
        hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (fun d => x (out i d)))) := by
  refine ⟨?_, ?_⟩
  · intro x s
    exact hash_mixed_binary_qubo_nonnegative _ _ _ _ _ _ _ _
  · intro x
    have h := hash_mixed_addition_boolean_carries m n k hm hk
      (fun i => 2^(w i)) (fun i => power_two_positive (w i))
      (fun j i => ⟨binaryValue (w i) (fun d => x (a j i d)), binaryValue_bound _ _⟩)
      (fun i => ⟨binaryValue (w i) (fun d => x (out i d)), binaryValue_bound _ _⟩)
    constructor
    · rintro ⟨s,hs⟩
      apply h.mp
      exact ⟨fun i d => s (additionPairIndex i d), by
        simpa only [hash_mixed_allocated_qubo_eval] using hs⟩
    · intro hx
      obtain ⟨bits,hb⟩ := h.mpr hx
      obtain ⟨s,hs⟩ := hash_carry_assignment_pack n k bits
      refine ⟨s, ?_⟩
      simpa only [hash_mixed_allocated_qubo_eval, hs] using hb

end CryptoQUBO
