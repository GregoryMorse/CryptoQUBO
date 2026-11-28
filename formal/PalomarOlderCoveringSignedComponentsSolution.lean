module
public import CryptoQUBO.OlderCoveringSourceRecords

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem older_covering_source_signed_width (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    ∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m :=
  (older_covering_source_signed_contract n hn flags).2.1

def olderCoveringSignedConclusion (n : Nat) (flags : Assignment n) : Prop :=
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    (∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m) ∧
    (∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true)

/-- Assemble the exact signed statement from the independently stated unsigned
unit-cost and chosen-zero claims. The width clause is proved for arbitrary integer QUBOs. -/
theorem older_covering_source_assemble_signed
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n)
    (unit : RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (olderCoveringSourceQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1))
    (zero : ∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (olderCoveringSourceQubo n).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose (population n x))) = 0 ↔
      disjunction n x = true) :
    olderCoveringSignedConclusion n flags := by
  refine ⟨flip_input_realizes_cost n _ flags _ _ unit, older_covering_source_signed_width n hn flags, ?_⟩
  intro choose hc x
  rw [flip_input_qubo_eval]
  exact zero choose hc _

theorem older_covering_source_signed_contract_reassembled (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    (∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m) ∧
    (∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true) := by
  exact older_covering_source_assemble_signed n hn flags (older_covering_source_realizes_cost n hn)
    (fun choose hc x => older_covering_source_chosen_zero_iff n hn choose hc x)

end CryptoQUBO
