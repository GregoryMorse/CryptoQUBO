module
public import CryptoQUBO.CurrentXorReadinessReturn
public import Mathlib.Data.List.Range
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_xor_kahn_reversed_range_perm (n : Nat) (rowVars : Nat → Finset String) :
    (currentXorKahn (currentXorReadyOverlapEdges (Finset.range n) rowVars)
      (Finset.range n)).reverse.Perm (List.range n) := by
  have complete := current_xor_readiness_overlap_kahn_complete (Finset.range n) rowVars
  apply (List.perm_ext_iff_of_nodup (List.nodup_reverse.mpr complete.1) List.nodup_range).mpr
  intro i
  constructor
  · intro member
    have inSet := List.mem_toFinset.mpr (List.mem_reverse.mp member)
    rw [complete.2] at inSet
    exact List.mem_range.mpr (Finset.mem_range.mp inSet)
  · intro member
    apply List.mem_reverse.mpr
    apply List.mem_toFinset.mp
    rw [complete.2]
    exact Finset.mem_range.mpr (List.mem_range.mp member)

theorem current_xor_range_payload_identity {α : Type} (rows : List α) :
    (List.range rows.length).filterMap (fun i => rows[i]?)=rows := by
  induction rows with
  | nil => rfl
  | cons head tail ih =>
    simpa only [List.length_cons,List.range_succ_eq_map,List.filterMap_cons,
      List.getElem?_cons_zero,List.filterMap_map,Function.comp_def,List.getElem?_cons_succ] using
      congrArg (List.cons head) ih

def currentXorKahnPayloadSort {α : Type} (inputs : α → Finset String)
    (rows : List α) : List α :=
  let rowVars := fun i => ((rows[i]?).map inputs).getD ∅
  let nodes := Finset.range rows.length
  (currentXorKahn (currentXorReadyOverlapEdges nodes rowVars) nodes).reverse.filterMap
    (fun i => rows[i]?)

theorem current_xor_kahn_payload_sort_perm {α : Type} (inputs : α → Finset String)
    (rows : List α) : (currentXorKahnPayloadSort inputs rows).Perm rows := by
  have indices := current_xor_kahn_reversed_range_perm rows.length
    (fun i => ((rows[i]?).map inputs).getD ∅)
  have payload := List.Perm.filterMap (fun i => rows[i]?) indices
  rw [current_xor_range_payload_identity] at payload
  exact payload

/-- Actual ready-wave shape: untouched non-XOR tuples, then reversed Kahn XOR rows. -/
def currentXorSourceWaveSort {α : Type} (inputs : α → Finset String)
    (isXor : α → Bool) (rows : List α) : List α :=
  rows.filter (fun row => !isXor row)++currentXorKahnPayloadSort inputs (rows.filter isXor)

theorem current_xor_source_wave_sort_perm {α : Type} (inputs : α → Finset String)
    (isXor : α → Bool) (rows : List α) : (currentXorSourceWaveSort inputs isXor rows).Perm rows := by
  have partition : (rows.filter (fun row => !isXor row)++rows.filter isXor).Perm rows := by
    simpa only [Bool.not_not] using List.filter_append_perm (fun row => !isXor row) rows
  exact ((List.Perm.refl _).append (current_xor_kahn_payload_sort_perm inputs (rows.filter isXor))).trans partition

theorem current_xor_concrete_readiness_preserves_every_relation {α : Type}
    (inputs outputs : α → Finset String) (isXor : α → Bool)
    (processed : Finset String) (rows : List α) (truth : α → Prop) :
    (∀ row∈currentXorReadinessRun inputs outputs (currentXorSourceWaveSort inputs isXor)
      processed rows,truth row) ↔ ∀ row∈rows,truth row := by
  exact current_xor_readiness_preserves_every_relation inputs outputs
    (currentXorSourceWaveSort inputs isXor) (current_xor_source_wave_sort_perm inputs isXor)
    processed rows truth

theorem current_xor_concrete_readiness_then_greedy_complete
    (inputs outputs : (String × (Finset String × Bool)) → Finset String)
    (processed : Finset String) (rows : List (String × (Finset String × Bool)))
    (fixedPoint : Bool) (value : String → Bool) :
    CurrentXorGreedyTruth (currentXorGreedyNonOptimizingReturn fixedPoint
      (currentXorReadinessRun inputs outputs
        (currentXorSourceWaveSort inputs (fun _ => true)) processed rows)) value ↔
      CurrentXorGreedyTruth rows value := by
  exact current_xor_readiness_then_greedy_complete inputs outputs
    (currentXorSourceWaveSort inputs (fun _ => true))
    (current_xor_source_wave_sort_perm inputs (fun _ => true)) processed rows fixedPoint value

end CryptoQUBO
