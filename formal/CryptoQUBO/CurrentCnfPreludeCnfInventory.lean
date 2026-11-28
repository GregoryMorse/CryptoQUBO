module
public import CryptoQUBO.CurrentCnfPreludeEmptyCoveredWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_empty_incoming_well_formed (base : Nat) (used : List String)
    (vm : Nat → Option String) (limit : Option Nat) (maps : List (Bool × List String × String))
    (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
    (hb : ∀ key name,vm key=some name → key≤base)
    (hv : ∀ key name,vm key=some name → name∈used) :
    cnfNussleinLongWellFormed base
      (cnfPreludeIncomingState base (cnfPreludeEmptyState used) vm operations cnfNussleinEmptyStore) := by
  have h := current_cnf_prelude_empty_ready used
  have ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames (cnfPreludeEmptyState used).dictionary.values
        (cnfPreludeEmptyState used).dictionary.keys used := by
    simpa [cnfPreludeEmptyState,pesTaggedAvailableNames] using hi
  exact current_cnf_prelude_incoming_well_formed base _ used vm operations h
    (current_cnf_prelude_source_execution_ready limit _ maps operations he used h ha).1
    (by change (0 : Int)≤0; omega) (by simpa [cnfPreludeEmptyState] using hb) hv cnfNussleinEmptyStore
    (by simp [cnfNussleinEmptyStore])

theorem current_cnf_prelude_empty_incoming_canonical (base : Nat) (used : List String)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) :
    cnfSparseCanonical (cnfPreludeIncomingState base (cnfPreludeEmptyState used) vm operations cnfNussleinEmptyStore).2.2.2.2.entries := by
  apply current_cnf_prelude_sparse_canonical
  intro key he
  cases he

theorem current_cnf_prelude_phase_inventory_covers (base : Nat) (initial : CnfNussleinLongState)
    (rows : List (List (Bool × Nat))) (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial rows) (start count : Nat) :
    ∀ name∈initial.2.1,∃ i,cnfCommonTraceNames (cnfNussleinLongPhase base rows initial).1.2.1 start count i=name := by
  intro name hn
  apply current_cnf_common_trace_inventory_covers
  have hf := (current_cnf_nusslein_long_phase_invariants base rows initial hw hv).2.1 name hn
  simp [cnfCommonTraceInventory,hf]

theorem current_cnf_prelude_original_clause_cost (base : Nat) (used : List String)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation)
    (rows : List (List Int))
    (hr : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    cnfSignedViolationCost rows (fun key => x ((cnfPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations key).getD ""))=
      cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) := by
  have truth : ∀ row : List Int,
      (∀ lit∈row,
        x ((cnfPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations lit.natAbs).getD "")=
          original ((vm lit.natAbs).getD "")) →
      cnfSignedTruth row (fun key => x ((cnfPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations key).getD ""))=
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
    rw [current_cnf_prelude_map_run_below base _ vm operations lit.natAbs hk,hm]
    exact hx name hn)
  rw [he]

end CryptoQUBO
