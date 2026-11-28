module
public import CryptoQUBO.CurrentXorIncidenceGraph
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_xor_kahn_frontier_congr_on (left right : Nat → Finset Nat)
    (pending : Finset Nat) (agreement : ∀ prior∈pending,left prior=right prior) :
    currentXorKahnFrontier left pending=currentXorKahnFrontier right pending := by
  ext node
  simp only [currentXorKahnFrontier,Finset.mem_filter]
  constructor
  · rintro ⟨member,noPred⟩
    refine ⟨member,?_⟩
    intro prior present
    rw [← agreement prior present]
    exact noPred prior present
  · rintro ⟨member,noPred⟩
    refine ⟨member,?_⟩
    intro prior present
    rw [agreement prior present]
    exact noPred prior present

theorem current_xor_kahn_congr_on (left right : Nat → Finset Nat)
    (pending : Finset Nat) (agreement : ∀ prior∈pending,left prior=right prior) :
    currentXorKahn left pending=currentXorKahn right pending := by
  have congruent : ∀ size,∀ pending : Finset Nat,pending.card=size →
      (∀ prior∈pending,left prior=right prior) → currentXorKahn left pending=currentXorKahn right pending := by
    intro size
    induction size using Nat.strong_induction_on with
    | h size ih =>
      intro pending cardinal same
      have frontier := current_xor_kahn_frontier_congr_on left right pending same
      have leftStep : currentXorKahn left pending=
          if available : (currentXorKahnFrontier right pending).Nonempty then
            let chosen := (currentXorKahnFrontier right pending).min' available
            chosen::currentXorKahn left (pending.erase chosen) else [] := by
        rw [currentXorKahn,frontier]
      have rightStep : currentXorKahn right pending=
          if available : (currentXorKahnFrontier right pending).Nonempty then
            let chosen := (currentXorKahnFrontier right pending).min' available
            chosen::currentXorKahn right (pending.erase chosen) else [] := by
        rw [currentXorKahn]
      rw [leftStep,rightStep]
      by_cases available : (currentXorKahnFrontier right pending).Nonempty
      · simp only [dite_eq_left available]
        let chosen := (currentXorKahnFrontier right pending).min' available
        have member : chosen∈pending :=
          (Finset.mem_filter.mp (Finset.min'_mem _ available)).1
        apply congrArg (List.cons chosen)
        have smaller := Finset.card_erase_lt_of_mem member
        apply ih _ (by simpa only [← cardinal] using smaller) (pending.erase chosen) rfl
        intro prior present
        exact same prior (Finset.mem_of_mem_erase present)
      · simp only [dite_eq_right available]
  exact congruent _ pending rfl agreement

/-- Actual finite incidence/count/key/pair insertion feeds the entire safe mutable Kahn return. -/
theorem current_xor_incidence_source_kahn_complete (n : Nat)
    (rowVars : Nat → Finset String) (iterations : Nat → List String)
    (enumerations : ∀ index,index<n → (iterations index).Nodup ∧ (iterations index).toFinset=rowVars index) :
    let edges := currentXorSourceGraph n rowVars iterations
    currentXorKahnSourceLoop edges n (currentXorKahnPredView edges (Finset.range n))
        (currentXorKahnFrontier edges (Finset.range n))=
      (currentXorKahn (currentXorReadyOverlapEdges (Finset.range n) rowVars) (Finset.range n),
        (fun _ => ∅),∅) ∧
    CurrentXorKahnSourceLoopSafe edges n (currentXorKahnPredView edges (Finset.range n))
      (currentXorKahnFrontier edges (Finset.range n)) := by
  let edges := currentXorSourceGraph n rowVars iterations
  have ranked : ∀ prior node,node∈edges prior → (rowVars node).card<(rowVars prior).card := by
    intro prior node member
    have bounds := current_xor_source_graph_nodes n rowVars iterations prior node member
    change node∈currentXorSourceGraph n rowVars iterations prior at member
    rw [current_xor_source_graph_eq_overlap n rowVars iterations enumerations prior bounds.1] at member
    exact (Finset.mem_filter.mp member).2.1
  have closed : ∀ prior∈Finset.range n,edges prior⊆Finset.range n := by
    intro prior present node member
    exact Finset.mem_range.mpr (current_xor_source_graph_nodes n rowVars iterations prior node member).2
  have past := current_xor_kahn_source_initial_past edges (Finset.range n) closed
  have result := current_xor_kahn_source_loop_complete edges (fun node => (rowVars node).card)
    ranked n (Finset.range n) (by simp) past
  have safe := current_xor_kahn_source_loop_safe edges (fun node => (rowVars node).card)
    ranked n (Finset.range n) (by simp) past
  have order := current_xor_kahn_congr_on edges (currentXorReadyOverlapEdges (Finset.range n) rowVars)
    (Finset.range n) (fun prior member =>
      current_xor_source_graph_eq_overlap n rowVars iterations enumerations prior (Finset.mem_range.mp member))
  exact ⟨by simpa only [order] using result,safe⟩

theorem current_xor_incidence_key_order_source_kahn_complete (n : Nat)
    (rowVars : Nat → Finset String) (iterations : Nat → List String)
    (enumerations : ∀ index,index<n → (iterations index).Nodup ∧ (iterations index).toFinset=rowVars index)
    (keyIterations : Nat → List Nat)
    (keyComplete : ∀ index,index<n → (keyIterations index).toFinset=
      currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars index) (iterations index)) :
    let edges := currentXorSourceGraphWithKeyOrder n rowVars iterations keyIterations
    currentXorKahnSourceLoop edges n (currentXorKahnPredView edges (Finset.range n))
        (currentXorKahnFrontier edges (Finset.range n))=
      (currentXorKahn (currentXorReadyOverlapEdges (Finset.range n) rowVars) (Finset.range n),
        (fun _ => ∅),∅) ∧
    CurrentXorKahnSourceLoopSafe edges n (currentXorKahnPredView edges (Finset.range n))
      (currentXorKahnFrontier edges (Finset.range n)) := by
  have graph := current_xor_source_graph_key_order_independent n rowVars iterations keyIterations keyComplete
  dsimp only
  rw [graph]
  exact current_xor_incidence_source_kahn_complete n rowVars iterations enumerations

end CryptoQUBO
