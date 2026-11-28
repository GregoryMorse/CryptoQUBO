module
public import CryptoQUBO.CurrentXorReadinessKahn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorKahnPredView (edges : Nat → Finset Nat) (pending : Finset Nat)
    (node : Nat) : Finset Nat := pending.filter (fun prior => node∈edges prior)

def currentXorKahnPredRemove (edges : Nat → Finset Nat) (pred : Nat → Finset Nat)
    (chosen node : Nat) : Finset Nat :=
  if node∈edges chosen then (pred node).erase chosen else pred node

def currentXorKahnFrontierUpdate (edges : Nat → Finset Nat) (pred : Nat → Finset Nat)
    (frontier : Finset Nat) (chosen : Nat) : Finset Nat :=
  frontier.erase chosen ∪ (edges chosen).filter
    (fun node => currentXorKahnPredRemove edges pred chosen node=∅)

theorem current_xor_kahn_pred_view_empty (edges : Nat → Finset Nat)
    (pending : Finset Nat) (node : Nat) :
    currentXorKahnPredView edges pending node=∅ ↔
      ∀ prior∈pending,node∉edges prior := by
  simp [currentXorKahnPredView,Finset.filter_eq_empty_iff]

theorem current_xor_kahn_frontier_pred_view (edges : Nat → Finset Nat)
    (pending : Finset Nat) (node : Nat) :
    node∈currentXorKahnFrontier edges pending ↔
      node∈pending ∧ currentXorKahnPredView edges pending node=∅ := by
  simp only [currentXorKahnFrontier,Finset.mem_filter,current_xor_kahn_pred_view_empty]

theorem current_xor_kahn_pred_remove_view (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen : Nat) :
    currentXorKahnPredRemove edges (currentXorKahnPredView edges pending) chosen=
      currentXorKahnPredView edges (pending.erase chosen) := by
  funext node
  ext prior
  by_cases edge : node∈edges chosen
  · simp only [currentXorKahnPredRemove,ite_eq_left edge,currentXorKahnPredView,
      Finset.mem_erase,Finset.mem_filter]
    tauto
  · simp only [currentXorKahnPredRemove,ite_eq_right edge,currentXorKahnPredView,
      Finset.mem_filter,Finset.mem_erase]
    constructor
    · rintro ⟨member,link⟩
      exact ⟨⟨by intro equal;subst prior;exact edge link,member⟩,link⟩
    · tauto

theorem current_xor_kahn_source_remove_present (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen node : Nat)
    (member : chosen∈pending) (edge : node∈edges chosen) :
    chosen∈currentXorKahnPredView edges pending node := by
  exact Finset.mem_filter.mpr ⟨member,edge⟩

theorem current_xor_kahn_source_outgoing_pending (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen : Nat)
    (ready : chosen∈currentXorKahnFrontier edges pending)
    (past : ∀ node,node∉pending → currentXorKahnPredView edges pending node=∅) :
    edges chosen⊆pending.erase chosen := by
  have chosenInfo := (current_xor_kahn_frontier_pred_view edges pending chosen).mp ready
  intro node edge
  have present := current_xor_kahn_source_remove_present edges pending chosen node chosenInfo.1 edge
  have member : node∈pending := by
    by_contra absent
    rw [past node absent] at present
    exact Finset.notMem_empty chosen present
  have different : node≠chosen := by
    intro equal
    subst node
    rw [chosenInfo.2] at present
    exact Finset.notMem_empty chosen present
  exact Finset.mem_erase.mpr ⟨different,member⟩

theorem current_xor_kahn_source_frontier_update (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen : Nat)
    (ready : chosen∈currentXorKahnFrontier edges pending)
    (past : ∀ node,node∉pending → currentXorKahnPredView edges pending node=∅) :
    currentXorKahnFrontierUpdate edges (currentXorKahnPredView edges pending)
      (currentXorKahnFrontier edges pending) chosen=
        currentXorKahnFrontier edges (pending.erase chosen) := by
  have outgoing := current_xor_kahn_source_outgoing_pending edges pending chosen ready past
  ext node
  simp only [currentXorKahnFrontierUpdate,Finset.mem_union,Finset.mem_erase,
    Finset.mem_filter,current_xor_kahn_frontier_pred_view]
  rw [← current_xor_kahn_pred_remove_view]
  by_cases edge : node∈edges chosen
  · obtain ⟨different,member⟩ := Finset.mem_erase.mp (outgoing edge)
    have emptyNew (emptyOld : currentXorKahnPredView edges pending node=∅) :
        currentXorKahnPredRemove edges (currentXorKahnPredView edges pending) chosen node=∅ := by
      simp [currentXorKahnPredRemove,edge,emptyOld]
    simp only [edge,member,true_and]
    tauto
  · simp [currentXorKahnPredRemove,edge,and_assoc]

theorem current_xor_kahn_source_past_preserved (edges : Nat → Finset Nat)
    (pending : Finset Nat) (chosen : Nat)
    (ready : chosen∈currentXorKahnFrontier edges pending)
    (past : ∀ node,node∉pending → currentXorKahnPredView edges pending node=∅) :
    ∀ node,node∉pending.erase chosen →
      currentXorKahnPredView edges (pending.erase chosen) node=∅ := by
  intro node absent
  rw [← current_xor_kahn_pred_remove_view]
  by_cases equal : node=chosen
  · subst node
    have empty := ((current_xor_kahn_frontier_pred_view edges pending chosen).mp ready).2
    simp [currentXorKahnPredRemove,empty]
  · have outside : node∉pending := by
      intro member
      exact absent (Finset.mem_erase.mpr ⟨equal,member⟩)
    simp [currentXorKahnPredRemove,past node outside]

theorem current_xor_kahn_source_initial_past (edges : Nat → Finset Nat)
    (nodes : Finset Nat) (closed : ∀ prior∈nodes,edges prior⊆nodes) :
    ∀ node,node∉nodes → currentXorKahnPredView edges nodes node=∅ := by
  intro node outside
  apply (current_xor_kahn_pred_view_empty edges nodes node).mpr
  intro prior member edge
  exact outside (closed prior member edge)

end CryptoQUBO
