module
public import CryptoQUBO.Palomar.P13XagCompositionSolution

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section

/-- The complete fixed-output claim for the restricted compiler polynomial. -/
def xagFixedOutputClaim {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) : Prop :=
  let fixed := fixedLocalXagOutputData c outputs target
  Encodes (fun (x : Assignment n) (s : Assignment fixed.1) =>
    fixed.2.eval (joinAssignment x s))
    (fun x => ∀ i, target i = xagSupportParity (outputs i) (xagEvaluation c x))

/-- Identify the exact fixed-output claim and every coefficient of its restricted QUBO. -/
theorem xag_fixed_output_claim_exact {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    let pair := xagLocalOutputData c outputs
    let fixed := restrictPrimaryQubo n m pair.1 target pair.2
    xagFixedOutputClaim c outputs target =
      Encodes (fun (x : Assignment n) (s : Assignment pair.1) =>
        fixed.eval (joinAssignment x s))
        (fun x => ∀ i, target i = xagSupportParity (outputs i) (xagEvaluation c x)) := rfl

/-- Restriction to the target preserves nonnegativity and the zero witnesses. -/
theorem xag_fixed_output_from_pairs {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m)
    (pair : Encodes
      (fun (xy : Assignment n × Assignment m) (s : Assignment (xagLocalOutputData c outputs).1) =>
        (xagLocalOutputData c outputs).2.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => ∀ i, xy.2 i = xagSupportParity (outputs i) (xagEvaluation c xy.1))) :
    xagFixedOutputClaim c outputs target := by
  rw [xag_fixed_output_claim_exact]
  have eval := restrict_primary_qubo_eval n m (xagLocalOutputData c outputs).1
    target (xagLocalOutputData c outputs).2
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ (restrictPrimaryQubo n m (xagLocalOutputData c outputs).1
      target (xagLocalOutputData c outputs).2).eval (joinAssignment x s)
    rw [eval]
    exact pair.nonnegative (x, target) s
  · intro x
    simp only [eval]
    exact pair.zero_iff (x, target)

/-- Discharge the pair hypothesis with the checked compiler theorem. -/
theorem xag_fixed_output_principal_verified {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    xagFixedOutputClaim c outputs target :=
  xag_fixed_output_from_pairs c outputs target (xag_local_output_data_encodes c outputs)

example : @xag_fixed_output_principal_verified = @fixed_local_xag_output_data_encodes := rfl

end
end CryptoQUBO
