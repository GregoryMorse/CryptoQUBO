module
public import CryptoQUBO.CurrentCnfPreludeCnfInventory
public import CryptoQUBO.CurrentMixedSourceWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_empty_incoming_well_formed (base : Nat) (used : List String)
    (vm : Nat → Option String) (limit : Option Nat) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hi : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hb : ∀ key name,vm key=some name → key≤base)
    (hv : ∀ key name,vm key=some name → name∈used) :
    cnfNussleinLongWellFormed base
      (mixedPreludeIncomingState base (cnfPreludeEmptyState used) vm operations cnfNussleinEmptyStore) := by
  have h := current_cnf_prelude_empty_ready used
  have ha := current_mixed_source_ready limit (cnfPreludeEmptyState used) used maps operations he h hi hproviders
  exact current_mixed_prelude_incoming_well_formed base _ used vm operations cnfNussleinEmptyStore h ha.1
    (by change (0 : Int)≤0; omega) (by simpa [cnfPreludeEmptyState] using hb) hv
    (by simp [cnfNussleinEmptyStore])

theorem current_mixed_source_empty_incoming_canonical (base : Nat) (used : List String)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) :
    cnfSparseCanonical (mixedPreludeIncomingState base (cnfPreludeEmptyState used) vm operations cnfNussleinEmptyStore).2.2.2.2.entries := by
  exact current_mixed_prelude_run_canonical _ operations cnfNussleinEmptyStore (by intro key he; cases he)

theorem current_mixed_source_original_clause_cost (base : Nat) (used : List String)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation)
    (rows : List (List Int))
    (hr : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    cnfSignedViolationCost rows (fun key => x ((mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations key).getD ""))=
      cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) := by
  have truth : ∀ row : List Int,
      (∀ lit∈row,
        x ((mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations lit.natAbs).getD "")=
          original ((vm lit.natAbs).getD "")) →
      cnfSignedTruth row (fun key => x ((mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations key).getD ""))=
        cnfSignedTruth row (fun key => original ((vm key).getD "")) := by
    intro row hh
    unfold cnfSignedTruth
    induction row with
    | nil => rfl
    | cons lit rest ih =>
      simp only [List.any_cons]
      rw [hh lit (by simp),ih (fun k hk => hh k (List.mem_cons_of_mem lit hk))]
  unfold cnfSignedViolationCost
  congr 1
  apply List.map_congr_left
  intro row hrow
  have he := truth row (by
    intro lit hlit
    obtain ⟨hk,name,hm,hn⟩ := hr row hrow lit hlit
    rw [current_mixed_prelude_map_run_below base _ vm operations lit.natAbs hk,hm]
    exact hx name hn)
  rw [he]

end CryptoQUBO
