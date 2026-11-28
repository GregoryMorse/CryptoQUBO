module
public import CryptoQUBO.OlderCoveringSourceRecords

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem older_covering_source_signed_chosen_zero
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    ∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true :=
  (older_covering_source_signed_contract n hn flags).2.2

end CryptoQUBO
