module
public import CryptoQUBO.CurrentCnfPreludeCoveredSound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_clause_cost_nonnegative (rows : List (List Int)) (x : Nat → Bool) :
    0≤cnfSignedViolationCost rows x := by
  unfold cnfSignedViolationCost
  apply List.sum_nonneg
  intro n hn
  obtain ⟨row,_,rfl⟩ := List.mem_map.mp hn
  split <;> omega

theorem current_cnf_prelude_clause_cost_zero (rows : List (List Int)) (x : Nat → Bool) :
    cnfSignedViolationCost rows x=0 ↔ ∀ row∈rows,cnfSignedTruth row x=true := by
  induction rows with
  | nil => simp [cnfSignedViolationCost]
  | cons row rows ih =>
    have hn := current_cnf_prelude_clause_cost_nonnegative rows x
    change ((if cnfSignedTruth row x then 0 else 1)+cnfSignedViolationCost rows x=0) ↔ _
    rw [List.forall_mem_cons]
    cases he : cnfSignedTruth row x with
    | false =>
      simp only [Bool.false_eq_true,↓reduceIte,false_and]
      constructor
      · intro hz; omega
      · intro hf; cases hf
    | true =>
      simpa only [he,↓reduceIte,zero_add,true_and] using ih

theorem current_cnf_prelude_source_fixed_base_contracts (rows : List (List Int))
    (oldVariableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    let base := cnfCallerSourceBase rows oldVariableKeys
    (∀ key name,vm key=some name → key≤base) ∧
    (∀ row∈rows.map (List.map cnfNussleinNumericLiteral),∀ lit∈row,
      lit.2≤base ∧ ∃ name,vm lit.2=some name ∧ name∈used) := by
  dsimp only
  have hw := current_cnf_nusslein_source_initial_well_formed rows oldVariableKeys used vm hkeys hv
  have hr := current_cnf_nusslein_source_initial_rows rows oldVariableKeys used vm hv hi
  refine ⟨by simpa only [cnfNussleinSourceInitial,add_zero] using hw.1,?_⟩
  intro row hrow lit hlit
  simpa only [cnfNussleinSourceInitial,add_zero] using hr row hrow lit hlit

end CryptoQUBO
