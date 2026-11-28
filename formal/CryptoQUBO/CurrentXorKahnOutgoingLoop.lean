module
public import CryptoQUBO.CurrentXorKahnMutableState
public import Mathlib.Data.Finset.Sort
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorKahnOutgoingRun (chosen : Nat) :
    List Nat → (Nat → Finset Nat) → Finset Nat → ((Nat → Finset Nat) × Finset Nat)
  | [],pred,frontier => (pred,frontier)
  | node::rest,pred,frontier =>
    let nextPred := fun vertex => if vertex=node then (pred node).erase chosen else pred vertex
    let nextFrontier := if (pred node).erase chosen=∅ then insert node frontier else frontier
    currentXorKahnOutgoingRun chosen rest nextPred nextFrontier

def CurrentXorKahnOutgoingSafe (chosen : Nat) : List Nat → (Nat → Finset Nat) → Prop
  | [],_ => True
  | node::rest,pred => chosen∈pred node ∧
    CurrentXorKahnOutgoingSafe chosen rest
      (fun vertex => if vertex=node then (pred node).erase chosen else pred vertex)

theorem current_xor_kahn_outgoing_run_formula (chosen : Nat) (targets : List Nat)
    (pred : Nat → Finset Nat) (frontier : Finset Nat) (distinct : targets.Nodup) :
    currentXorKahnOutgoingRun chosen targets pred frontier=
      ((fun node => if node∈targets then (pred node).erase chosen else pred node),
       frontier ∪ targets.toFinset.filter (fun node => (pred node).erase chosen=∅)) := by
  induction targets generalizing pred frontier with
  | nil => simp [currentXorKahnOutgoingRun]
  | cons node rest ih =>
    obtain ⟨absent,tailDistinct⟩ := List.nodup_cons.mp distinct
    let nextPred := fun vertex => if vertex=node then (pred node).erase chosen else pred vertex
    let nextFrontier := if (pred node).erase chosen=∅ then insert node frontier else frontier
    have recursive := ih nextPred nextFrontier tailDistinct
    change currentXorKahnOutgoingRun chosen rest nextPred nextFrontier=_
    rw [recursive]
    apply Prod.ext
    · funext vertex
      by_cases equal : vertex=node
      · subst vertex
        simp [nextPred,absent]
      · simp [nextPred,equal]
    · ext vertex
      by_cases equal : vertex=node
      · subst vertex
        by_cases empty : (pred node).erase chosen=∅ <;>
          simp [nextPred,nextFrontier,absent,empty]
      · by_cases empty : (pred node).erase chosen=∅ <;>
          simp [nextPred,nextFrontier,equal,empty]

theorem current_xor_kahn_outgoing_run_safe (chosen : Nat) (targets : List Nat)
    (pred : Nat → Finset Nat) (distinct : targets.Nodup)
    (present : ∀ node∈targets,chosen∈pred node) :
    CurrentXorKahnOutgoingSafe chosen targets pred := by
  induction targets generalizing pred with
  | nil => trivial
  | cons node rest ih =>
    obtain ⟨absent,tailDistinct⟩ := List.nodup_cons.mp distinct
    refine ⟨present node (by simp),ih _ tailDistinct ?_⟩
    intro vertex member
    have different : vertex≠node := by intro equal;subst vertex;exact absent member
    simpa only [ite_eq_right different] using present vertex (List.mem_cons_of_mem _ member)

/-- The actual sorted successor loop: every remove is valid, and its full state is exact. -/
theorem current_xor_kahn_outgoing_source_step (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen : Nat) (member : chosen∈pending)
    (frontier : Finset Nat) :
    CurrentXorKahnOutgoingSafe chosen (edges chosen).sort
      (currentXorKahnPredView edges pending) ∧
    currentXorKahnOutgoingRun chosen (edges chosen).sort
      (currentXorKahnPredView edges pending) (frontier.erase chosen)=
        (currentXorKahnPredRemove edges (currentXorKahnPredView edges pending) chosen,
         currentXorKahnFrontierUpdate edges (currentXorKahnPredView edges pending) frontier chosen) := by
  constructor
  · apply current_xor_kahn_outgoing_run_safe _ _ _ (Finset.sort_nodup _ _)
    intro node edge
    exact current_xor_kahn_source_remove_present edges pending chosen node member
      (by simpa only [Finset.mem_sort] using edge)
  · rw [current_xor_kahn_outgoing_run_formula _ _ _ _ (Finset.sort_nodup _ _)]
    apply Prod.ext
    · funext node
      simp [currentXorKahnPredRemove]
    · change frontier.erase chosen ∪ (edges chosen).sort.toFinset.filter
        (fun node => (currentXorKahnPredView edges pending node).erase chosen=∅)=
        frontier.erase chosen ∪ (edges chosen).filter
          (fun node => currentXorKahnPredRemove edges (currentXorKahnPredView edges pending) chosen node=∅)
      rw [Finset.sort_toFinset]
      apply congrArg (fun added => frontier.erase chosen ∪ added)
      apply Finset.filter_congr
      intro node edge
      simp [currentXorKahnPredRemove,edge]

end CryptoQUBO
