module
public import CryptoQUBO.CurrentXorKahnOutgoingLoop
public import CryptoQUBO.CurrentXorReadyWaveSort
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- A finite clock for the source while-loop; the complete theorem derives adequacy. -/
def currentXorKahnSourceLoop (edges : Nat → Finset Nat) :
    Nat → (Nat → Finset Nat) → Finset Nat →
      (List Nat × (Nat → Finset Nat) × Finset Nat)
  | 0,pred,frontier => ([],pred,frontier)
  | fuel+1,pred,frontier =>
    if available : frontier.Nonempty then
      let chosen := frontier.min' available
      let next := currentXorKahnOutgoingRun chosen (edges chosen).sort pred (frontier.erase chosen)
      let rest := currentXorKahnSourceLoop edges fuel next.1 next.2
      (chosen::rest.1,rest.2)
    else ([],pred,frontier)

def CurrentXorKahnSourceLoopSafe (edges : Nat → Finset Nat) :
    Nat → (Nat → Finset Nat) → Finset Nat → Prop
  | 0,pred,frontier => frontier=∅ ∧ ∀ node,pred node=∅
  | fuel+1,pred,frontier =>
    if available : frontier.Nonempty then
      let chosen := frontier.min' available
      let next := currentXorKahnOutgoingRun chosen (edges chosen).sort pred (frontier.erase chosen)
      CurrentXorKahnOutgoingSafe chosen (edges chosen).sort pred ∧
        CurrentXorKahnSourceLoopSafe edges fuel next.1 next.2
    else ∀ node,pred node=∅

theorem current_xor_kahn_source_loop_complete (edges : Nat → Finset Nat)
    (weight : Nat → Nat)
    (ranked : ∀ prior node,node∈edges prior → weight node<weight prior)
    (fuel : Nat) (pending : Finset Nat) (enough : pending.card≤fuel)
    (past : ∀ node,node∉pending → currentXorKahnPredView edges pending node=∅) :
    currentXorKahnSourceLoop edges fuel (currentXorKahnPredView edges pending)
      (currentXorKahnFrontier edges pending)=
        (currentXorKahn edges pending,(fun _ => ∅),∅) := by
  have viewEmpty : currentXorKahnPredView edges ∅=(fun _ => ∅) := by
    funext node
    simp [currentXorKahnPredView]
  induction fuel generalizing pending with
  | zero =>
    have empty : pending=∅ := Finset.card_eq_zero.mp (by omega)
    subst pending
    have unavailable : ¬(currentXorKahnFrontier edges ∅).Nonempty := by simp [currentXorKahnFrontier]
    rw [currentXorKahn,dite_eq_right unavailable]
    change ([],currentXorKahnPredView edges ∅,currentXorKahnFrontier edges ∅)=_
    rw [viewEmpty]
    simp [currentXorKahnFrontier]
  | succ fuel ih =>
    by_cases available : (currentXorKahnFrontier edges pending).Nonempty
    · let chosen := (currentXorKahnFrontier edges pending).min' available
      have ready : chosen∈currentXorKahnFrontier edges pending := Finset.min'_mem _ available
      have member : chosen∈pending := (Finset.mem_filter.mp ready).1
      have smaller := Finset.card_erase_lt_of_mem member
      have nextPast := current_xor_kahn_source_past_preserved edges pending chosen ready past
      have result := ih (pending:=pending.erase chosen) (by omega) nextPast
      have sourceStep := current_xor_kahn_outgoing_source_step edges pending chosen member
        (currentXorKahnFrontier edges pending)
      have predUpdate := current_xor_kahn_pred_remove_view edges pending chosen
      have frontierUpdate := current_xor_kahn_source_frontier_update edges pending chosen ready past
      have emitted : currentXorKahn edges pending=chosen::currentXorKahn edges (pending.erase chosen) := by
        rw [currentXorKahn,dite_eq_left available]
      simp only [currentXorKahnSourceLoop,dite_eq_left available]
      change (chosen::(currentXorKahnSourceLoop edges fuel
        (currentXorKahnOutgoingRun chosen (edges chosen).sort
          (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).1
        (currentXorKahnOutgoingRun chosen (edges chosen).sort
          (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).2).1,
        (currentXorKahnSourceLoop edges fuel
        (currentXorKahnOutgoingRun chosen (edges chosen).sort
          (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).1
        (currentXorKahnOutgoingRun chosen (edges chosen).sort
          (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).2).2)=_
      rw [sourceStep.2,predUpdate,frontierUpdate,result,emitted]
    · have empty : pending=∅ := by
        by_contra notEmpty
        exact available (current_xor_kahn_frontier_nonempty edges weight ranked pending
          (Finset.nonempty_iff_ne_empty.mpr notEmpty))
      subst pending
      rw [currentXorKahnSourceLoop,dite_eq_right available,
        currentXorKahn,dite_eq_right available,viewEmpty]
      simp [currentXorKahnFrontier]

theorem current_xor_kahn_source_loop_safe (edges : Nat → Finset Nat)
    (weight : Nat → Nat)
    (ranked : ∀ prior node,node∈edges prior → weight node<weight prior)
    (fuel : Nat) (pending : Finset Nat) (enough : pending.card≤fuel)
    (past : ∀ node,node∉pending → currentXorKahnPredView edges pending node=∅) :
    CurrentXorKahnSourceLoopSafe edges fuel (currentXorKahnPredView edges pending)
      (currentXorKahnFrontier edges pending) := by
  induction fuel generalizing pending with
  | zero =>
    have empty : pending=∅ := Finset.card_eq_zero.mp (by omega)
    subst pending
    simp [CurrentXorKahnSourceLoopSafe,currentXorKahnFrontier,currentXorKahnPredView]
  | succ fuel ih =>
    by_cases available : (currentXorKahnFrontier edges pending).Nonempty
    · let chosen := (currentXorKahnFrontier edges pending).min' available
      have ready : chosen∈currentXorKahnFrontier edges pending := Finset.min'_mem _ available
      have member : chosen∈pending := (Finset.mem_filter.mp ready).1
      have smaller := Finset.card_erase_lt_of_mem member
      have sourceStep := current_xor_kahn_outgoing_source_step edges pending chosen member
        (currentXorKahnFrontier edges pending)
      simp only [CurrentXorKahnSourceLoopSafe,dite_eq_left available]
      change CurrentXorKahnOutgoingSafe chosen (edges chosen).sort
        (currentXorKahnPredView edges pending) ∧
        CurrentXorKahnSourceLoopSafe edges fuel
          (currentXorKahnOutgoingRun chosen (edges chosen).sort
            (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).1
          (currentXorKahnOutgoingRun chosen (edges chosen).sort
            (currentXorKahnPredView edges pending) ((currentXorKahnFrontier edges pending).erase chosen)).2
      refine ⟨sourceStep.1,?_⟩
      rw [sourceStep.2,current_xor_kahn_pred_remove_view,
        current_xor_kahn_source_frontier_update edges pending chosen ready past]
      exact ih (pending:=pending.erase chosen) (by omega)
        (current_xor_kahn_source_past_preserved edges pending chosen ready past)
    · have empty : pending=∅ := by
        by_contra notEmpty
        exact available (current_xor_kahn_frontier_nonempty edges weight ranked pending
          (Finset.nonempty_iff_ne_empty.mpr notEmpty))
      subst pending
      simp only [CurrentXorKahnSourceLoopSafe,dite_eq_right available]
      intro node
      simp [currentXorKahnPredView]

def currentXorKahnSource (nodes : Finset Nat) (rowVars : Nat → Finset String) :
    List Nat × (Nat → Finset Nat) × Finset Nat :=
  let edges := currentXorReadyOverlapEdges nodes rowVars
  currentXorKahnSourceLoop edges nodes.card (currentXorKahnPredView edges nodes)
    (currentXorKahnFrontier edges nodes)

/-- Exact emitted order and final predecessor/frontier state, with no supplied DAG or clock. -/
theorem current_xor_kahn_source_complete (nodes : Finset Nat)
    (rowVars : Nat → Finset String) :
    currentXorKahnSource nodes rowVars=
      (currentXorKahn (currentXorReadyOverlapEdges nodes rowVars) nodes,(fun _ => ∅),∅) := by
  apply current_xor_kahn_source_loop_complete _ (fun node => (rowVars node).card)
  · intro prior node edge
    exact (Finset.mem_filter.mp edge).2.1
  · exact Nat.le_refl _
  · apply current_xor_kahn_source_initial_past
    intro prior member node edge
    exact (Finset.mem_filter.mp edge).1

theorem current_xor_kahn_source_safe (nodes : Finset Nat)
    (rowVars : Nat → Finset String) :
    CurrentXorKahnSourceLoopSafe (currentXorReadyOverlapEdges nodes rowVars) nodes.card
      (currentXorKahnPredView (currentXorReadyOverlapEdges nodes rowVars) nodes)
      (currentXorKahnFrontier (currentXorReadyOverlapEdges nodes rowVars) nodes) := by
  apply current_xor_kahn_source_loop_safe _ (fun node => (rowVars node).card)
  · intro prior node edge
    exact (Finset.mem_filter.mp edge).2.1
  · exact Nat.le_refl _
  · apply current_xor_kahn_source_initial_past
    intro prior member node edge
    exact (Finset.mem_filter.mp edge).1

def currentXorKahnSourcePayloadSort {α : Type} (inputs : α → Finset String)
    (rows : List α) : List α :=
  let rowVars := fun i => ((rows[i]?).map inputs).getD ∅
  (currentXorKahnSource (Finset.range rows.length) rowVars).1.reverse.filterMap
    (fun i => rows[i]?)

theorem current_xor_kahn_source_payload_sort_eq {α : Type} (inputs : α → Finset String)
    (rows : List α) : currentXorKahnSourcePayloadSort inputs rows=currentXorKahnPayloadSort inputs rows := by
  unfold currentXorKahnSourcePayloadSort
  dsimp only
  rw [current_xor_kahn_source_complete]
  rfl

def currentXorMutableSourceWaveSort {α : Type} (inputs : α → Finset String)
    (isXor : α → Bool) (rows : List α) : List α :=
  rows.filter (fun row => !isXor row)++currentXorKahnSourcePayloadSort inputs (rows.filter isXor)

theorem current_xor_mutable_source_wave_sort_eq {α : Type} (inputs : α → Finset String)
    (isXor : α → Bool) (rows : List α) :
    currentXorMutableSourceWaveSort inputs isXor rows=currentXorSourceWaveSort inputs isXor rows := by
  unfold currentXorMutableSourceWaveSort
  rw [current_xor_kahn_source_payload_sort_eq]
  rfl

theorem current_xor_mutable_source_readiness_preserves_every_relation {α : Type}
    (inputs outputs : α → Finset String) (isXor : α → Bool)
    (processed : Finset String) (rows : List α) (truth : α → Prop) :
    (∀ row∈currentXorReadinessRun inputs outputs (currentXorMutableSourceWaveSort inputs isXor)
      processed rows,truth row) ↔ ∀ row∈rows,truth row := by
  have sorter : currentXorMutableSourceWaveSort inputs isXor=currentXorSourceWaveSort inputs isXor := by
    funext wave
    exact current_xor_mutable_source_wave_sort_eq inputs isXor wave
  rw [sorter]
  exact current_xor_concrete_readiness_preserves_every_relation inputs outputs isXor processed rows truth

theorem current_xor_mutable_source_readiness_then_greedy_complete
    (inputs outputs : (String × (Finset String × Bool)) → Finset String)
    (processed : Finset String) (rows : List (String × (Finset String × Bool)))
    (fixedPoint : Bool) (value : String → Bool) :
    CurrentXorGreedyTruth (currentXorGreedyNonOptimizingReturn fixedPoint
      (currentXorReadinessRun inputs outputs
        (currentXorMutableSourceWaveSort inputs (fun _ => true)) processed rows)) value ↔
      CurrentXorGreedyTruth rows value := by
  have sorter : currentXorMutableSourceWaveSort inputs (fun _ => true)=
      currentXorSourceWaveSort inputs (fun _ => true) := by
    funext wave
    exact current_xor_mutable_source_wave_sort_eq inputs (fun _ => true) wave
  rw [sorter]
  exact current_xor_concrete_readiness_then_greedy_complete inputs outputs processed rows fixedPoint value

end CryptoQUBO
