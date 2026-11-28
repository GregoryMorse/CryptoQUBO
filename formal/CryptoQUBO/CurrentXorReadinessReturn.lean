module
public import CryptoQUBO.CurrentXorReadinessKahn
public import Mathlib.Data.List.Basic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorSourceReady {α : Type} (inputs : α → Finset String)
    (processed : Finset String) (row : α) : Bool := decide (inputs row⊆processed)

theorem current_xor_ready_pending_decreases {α : Type} (inputs : α → Finset String)
    (processed : Finset String) (rows : List α)
    (available : rows.filter (currentXorSourceReady inputs processed)≠[]) :
    (rows.filter (fun row => !currentXorSourceReady inputs processed row)).length<rows.length := by
  have partition := rows.length_eq_length_filter_add (currentXorSourceReady inputs processed)
  have nonzero : (rows.filter (currentXorSourceReady inputs processed)).length≠0 := by
    intro zero
    exact available (List.length_eq_zero_iff.mp zero)
  omega

/-- Pure observation of each source wave; the sorter keeps its exact interface. -/
def currentXorReadinessRun {α : Type} (inputs outputs : α → Finset String)
    (sort : List α → List α) (processed : Finset String) (rows : List α) : List α :=
  let selected := rows.filter (currentXorSourceReady inputs processed)
  if _empty : selected=[] then rows
  else
    let ordered := sort selected
    ordered++currentXorReadinessRun inputs outputs sort
      (ordered.foldl (fun seen row => seen∪outputs row) processed)
      (rows.filter (fun row => !currentXorSourceReady inputs processed row))
termination_by rows.length
decreasing_by
  have available : rows.filter (currentXorSourceReady inputs processed)≠[] := by
    simpa only [selected,List.unattach_filter,List.unattach_attach] using _empty
  simpa only [List.unattach_filter,List.unattach_attach] using
    (current_xor_ready_pending_decreases inputs processed rows available)

theorem current_xor_readiness_run_perm {α : Type} (inputs outputs : α → Finset String)
    (sort : List α → List α) (sorted : ∀ rows,(sort rows).Perm rows)
    (processed : Finset String) (rows : List α) :
    (currentXorReadinessRun inputs outputs sort processed rows).Perm rows := by
  have complete : ∀ n,∀ (processed : Finset String) (rows : List α),rows.length=n →
      (currentXorReadinessRun inputs outputs sort processed rows).Perm rows := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro processed rows hn
      rw [currentXorReadinessRun]
      split
      · exact List.Perm.refl rows
      · next available =>
        have smaller := current_xor_ready_pending_decreases inputs processed rows available
        have remaining := ih _ (by simpa only [← hn] using smaller)
          ((sort (rows.filter (currentXorSourceReady inputs processed))).foldl
            (fun seen row => seen∪outputs row) processed)
          (rows.filter (fun row => !currentXorSourceReady inputs processed row)) rfl
        exact ((sorted _).append remaining).trans
          (List.filter_append_perm (currentXorSourceReady inputs processed) rows)
  exact complete _ processed rows rfl

theorem current_xor_readiness_preserves_every_relation {α : Type}
    (inputs outputs : α → Finset String) (sort : List α → List α)
    (sorted : ∀ rows,(sort rows).Perm rows) (processed : Finset String)
    (rows : List α) (truth : α → Prop) :
    (∀ row∈currentXorReadinessRun inputs outputs sort processed rows,truth row) ↔
      ∀ row∈rows,truth row := by
  have perm := current_xor_readiness_run_perm inputs outputs sort sorted processed rows
  constructor
  · intro all row member
    exact all row (perm.mem_iff.mpr member)
  · intro all row member
    exact all row (perm.mem_iff.mp member)

theorem current_xor_readiness_stalled_suffix_returned {α : Type}
    (inputs outputs : α → Finset String) (sort : List α → List α)
    (processed : Finset String) (rows : List α)
    (stalled : rows.filter (currentXorSourceReady inputs processed)=[]) :
    currentXorReadinessRun inputs outputs sort processed rows=rows := by
  rw [currentXorReadinessRun,dite_eq_left stalled]

theorem current_xor_readiness_cycle_boolean_truth (x y z : Bool) :
    (x=y ∧ y=z ∧ z=Bool.xor x y) ↔ x=false ∧ y=false ∧ z=false := by
  cases x <;> cases y <;> cases z <;> decide

theorem current_xor_readiness_then_greedy_complete
    (inputs outputs : (String × (Finset String × Bool)) → Finset String)
    (sort : List (String × (Finset String × Bool)) → List (String × (Finset String × Bool)))
    (sorted : ∀ rows,(sort rows).Perm rows) (processed : Finset String)
    (rows : List (String × (Finset String × Bool))) (fixedPoint : Bool)
    (value : String → Bool) :
    CurrentXorGreedyTruth (currentXorGreedyNonOptimizingReturn fixedPoint
      (currentXorReadinessRun inputs outputs sort processed rows)) value ↔
      CurrentXorGreedyTruth rows value := by
  have greedy := (current_xor_greedy_nonoptimizing_return_complete fixedPoint
    (currentXorReadinessRun inputs outputs sort processed rows)).1 value
  exact greedy.trans (current_xor_readiness_preserves_every_relation inputs outputs sort sorted
    processed rows (fun row => currentAffineRowTruth (currentXorGreedyEquation row.1 row.2) value))

end CryptoQUBO
