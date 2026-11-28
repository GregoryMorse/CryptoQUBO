module
public import CryptoQUBO.CurrentXorMaskSourceBridge
public import Mathlib.Data.Finset.Max
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- true: the new row points to the old row; false: the reverse edge. -/
def currentXorOverlapPairDirection (newSize oldSize overlap : Nat) : Option Bool :=
  if 2*overlap>newSize ∧ 2*overlap>oldSize then
    if newSize≠oldSize then some (decide (oldSize<newSize)) else none
  else if 2*overlap>newSize then some false
  else if 2*overlap>oldSize then some true else none

theorem current_xor_overlap_pair_direction_true (newSize oldSize overlap : Nat) :
    currentXorOverlapPairDirection newSize oldSize overlap=some true ↔
      oldSize<newSize ∧ oldSize<2*overlap := by
  unfold currentXorOverlapPairDirection
  split <;> rename_i h
  · split <;> rename_i equal
    · simp only [Option.some.injEq,decide_eq_true_eq]
      omega
    · simp only [reduceCtorEq,false_iff]
      omega
  · split <;> rename_i hn
    · simp only [Option.some.injEq,Bool.false_eq_true,false_iff]
      omega
    · (split <;> simp_all); omega

theorem current_xor_overlap_pair_direction_false (newSize oldSize overlap : Nat) :
    currentXorOverlapPairDirection newSize oldSize overlap=some false ↔
      newSize<oldSize ∧ newSize<2*overlap := by
  unfold currentXorOverlapPairDirection
  split <;> rename_i h
  · split <;> rename_i equal
    · simp only [Option.some.injEq,decide_eq_false_iff_not]
      omega
    · simp only [reduceCtorEq,false_iff]
      omega
  · split <;> rename_i hn
    · simp only [true_iff]
      omega
    · split <;> simp_all

def currentXorKahnFrontier (edges : Nat → Finset Nat) (pending : Finset Nat) : Finset Nat :=
  pending.filter (fun node => ∀ prior∈pending,node∉edges prior)

theorem current_xor_kahn_frontier_nonempty (edges : Nat → Finset Nat)
    (weight : Nat → Nat) (ranked : ∀ prior node,node∈edges prior → weight node<weight prior)
    (pending : Finset Nat) (nonempty : pending.Nonempty) :
    (currentXorKahnFrontier edges pending).Nonempty := by
  obtain ⟨node,member,maximal⟩ := pending.exists_max_image weight nonempty
  refine ⟨node,Finset.mem_filter.mpr ⟨member,?_⟩⟩
  intro prior present edge
  have descending := ranked prior node edge
  have upper := maximal prior present
  omega

/-- Recomputed frontier is the source's remaining-predecessor view; choose min. -/
def currentXorKahn (edges : Nat → Finset Nat) (pending : Finset Nat) : List Nat :=
  if available : (currentXorKahnFrontier edges pending).Nonempty then
    let node := (currentXorKahnFrontier edges pending).min' available
    node::currentXorKahn edges (pending.erase node)
  else []
termination_by pending.card
decreasing_by
  exact Finset.card_erase_lt_of_mem
    (Finset.mem_filter.mp (Finset.min'_mem (currentXorKahnFrontier edges pending) available)).1

theorem current_xor_kahn_complete (edges : Nat → Finset Nat) (weight : Nat → Nat)
    (ranked : ∀ prior node,node∈edges prior → weight node<weight prior)
    (pending : Finset Nat) :
    (currentXorKahn edges pending).Nodup ∧ (currentXorKahn edges pending).toFinset=pending := by
  have complete : ∀ n,∀ pending : Finset Nat,pending.card=n →
      (currentXorKahn edges pending).Nodup ∧ (currentXorKahn edges pending).toFinset=pending := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro pending hn
      by_cases available : (currentXorKahnFrontier edges pending).Nonempty
      · let node := (currentXorKahnFrontier edges pending).min' available
        have member : node∈pending :=
          (Finset.mem_filter.mp (Finset.min'_mem (currentXorKahnFrontier edges pending) available)).1
        have smaller := Finset.card_erase_lt_of_mem member
        have rest := ih _ (by simpa only [← hn] using smaller) (pending.erase node) rfl
        have equation : currentXorKahn edges pending=node::currentXorKahn edges (pending.erase node) := by
          rw [currentXorKahn,dite_eq_left available]
        rw [equation]
        constructor
        · rw [List.nodup_cons]
          refine ⟨?_,rest.1⟩
          intro found
          have inSet := List.mem_toFinset.mpr found
          rw [rest.2] at inSet
          exact Finset.notMem_erase node pending inSet
        · rw [List.toFinset_cons,rest.2,Finset.insert_erase member]
      · have empty : pending=∅ := by
          by_contra notEmpty
          exact available (current_xor_kahn_frontier_nonempty edges weight ranked pending
            (Finset.nonempty_iff_ne_empty.mpr notEmpty))
        have equation : currentXorKahn edges pending=[] := by
          rw [currentXorKahn,dite_eq_right available]
        rw [equation,empty]
        exact ⟨by simp,rfl⟩
  exact complete _ pending rfl

/-- Closed form of the source's two directions, after the exact pair lemmas. -/
def currentXorReadyOverlapEdges (nodes : Finset Nat) (rowVars : Nat → Finset String)
    (prior : Nat) : Finset Nat :=
  nodes.filter (fun node => (rowVars node).card<(rowVars prior).card ∧
    (rowVars node).card<2*((rowVars prior)∩(rowVars node)).card)

theorem current_xor_readiness_overlap_kahn_complete (nodes : Finset Nat)
    (rowVars : Nat → Finset String) :
    (currentXorKahn (currentXorReadyOverlapEdges nodes rowVars) nodes).Nodup ∧
      (currentXorKahn (currentXorReadyOverlapEdges nodes rowVars) nodes).toFinset=nodes := by
  apply current_xor_kahn_complete _ (fun node => (rowVars node).card)
  intro prior node edge
  exact (Finset.mem_filter.mp edge).2.1

end CryptoQUBO
