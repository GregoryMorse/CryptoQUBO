module
public import CryptoQUBO.OlderCoveringSourceRecords

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem older_covering_source_signed_unit_cost
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) :=
  (older_covering_source_signed_contract n hn flags).1

end CryptoQUBO
