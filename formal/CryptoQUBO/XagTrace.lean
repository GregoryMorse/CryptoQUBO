module
public import CryptoQUBO.XagSupport
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagStateCheck {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → Assignment (n+k) → Bool
  | _,.empty,_ => true
  | _,.append prior g,z =>
    xagStateCheck prior (circuitPrefixAssignment z) &&
      (z (Fin.last _) == xagSupportGateValue g (circuitPrefixAssignment z))

theorem xag_state_check_correct {n k : Nat} (c : XagSupportCircuit n k)
    (z : Assignment (n+k)) :
    xagStateCheck c z = true ↔ XagCircuitRelation c z := by
  induction c with
  | empty => simp [xagStateCheck,XagCircuitRelation]
  | @append k prior g ih =>
    simp only [xagStateCheck,XagCircuitRelation,Bool.and_eq_true,beq_iff_eq,ih]

theorem xag_checked_trace_evaluation {n k : Nat} (c : XagSupportCircuit n k)
    (x : Assignment n) (trace : Assignment (n+k))
    (hin : ∀ i, trace (inputIndex n k i) = x i)
    (hcheck : xagStateCheck c trace = true) :
    trace = xagEvaluation c x := by
  have hr := (xag_state_check_correct c trace).mp hcheck
  have hi : circuitInitialAssignment n k trace = x := funext hin
  have he := (xag_relation_iff_evaluation c trace).mp hr
  rw [hi] at he
  exact he

theorem xag_checked_trace_output {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (x : Assignment n)
    (trace : Assignment (n+k)) (y : Assignment m)
    (hin : ∀ i, trace (inputIndex n k i) = x i)
    (hcheck : xagStateCheck c trace = true)
    (hout : ∀ i, xagSupportParity (outputs i) trace = y i) :
    ∀ i, xagSupportParity (outputs i) (xagEvaluation c x) = y i := by
  rw [← xag_checked_trace_evaluation c x trace hin hcheck]
  exact hout

end CryptoQUBO
