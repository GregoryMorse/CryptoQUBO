module
public import CryptoQUBO.CurrentWffFrozenTokenizer
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Instantiate the accepted identity-graph reservation collector with WFF shapes.
def currentWffReservationObject {N : Nat} : CurrentWffHeapShape N → PesReservationObject N
  | .variable name => .label name
  | .constant _ => .atom
  | .negative child => .container [child]
  | .binary _ a b => .container [a,b]
  | .marker _ _ _ children => .container children

theorem current_wff_reservation_children {N : Nat} (shape : CurrentWffHeapShape N) :
    pesReservationChildren (currentWffReservationObject shape) = currentWffHeapChildren shape := by
  cases shape <;> rfl

theorem current_wff_reservation_label {N : Nat} (shape : CurrentWffHeapShape N) (name : String) :
    currentWffReservationObject shape = .label name ↔ shape = .variable name := by
  cases shape <;> simp [currentWffReservationObject]

-- The exact name recurrence, including zero-child markers and both binary arms.
theorem current_wff_frozen_name_descent {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (node : Fin N) (name : String) :
    CurrentWffToken.variable name ∈ currentWffFrozenTokens heap rank acyclic node ↔
      heap node = .variable name ∨ ∃ child, child ∈ currentWffHeapChildren (heap node) ∧
        CurrentWffToken.variable name ∈ currentWffFrozenTokens heap rank acyclic child := by
  rw [currentWffFrozenTokens]
  split <;> simp_all [currentWffHeapChildren,List.mem_flatMap,eq_comm]

theorem current_wff_frozen_name_reachable {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (roots : List (Fin N)) (node : Fin N)
    (hn : PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots node)
    (name : String) (hm : CurrentWffToken.variable name ∈ currentWffFrozenTokens heap rank acyclic node) :
    ∃ leaf, PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots leaf ∧
      heap leaf = .variable name := by
  rcases (current_wff_frozen_name_descent heap rank acyclic node name).mp hm with hl | ⟨child,hc,hm⟩
  · exact ⟨node,hn,hl⟩
  · have hc' : child ∈ pesReservationChildren (currentWffReservationObject (heap node)) := by
      rw [current_wff_reservation_children]; exact hc
    exact current_wff_frozen_name_reachable heap rank acyclic roots child
      (.child hn hc') name hm
termination_by rank node
decreasing_by exact acyclic node child hc

theorem current_wff_reachable_name_in_root {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (roots : List (Fin N)) (node : Fin N)
    (hn : PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots node) :
    ∀ name, CurrentWffToken.variable name ∈ currentWffFrozenTokens heap rank acyclic node →
      ∃ root, root ∈ roots ∧ CurrentWffToken.variable name ∈ currentWffFrozenTokens heap rank acyclic root := by
  induction hn with
  | root hr => intro name hm; exact ⟨_,hr,hm⟩
  | @child parent child hp hc ih =>
    intro name hm
    apply ih name
    apply (current_wff_frozen_name_descent heap rank acyclic parent name).mpr
    right
    refine ⟨child,?_,hm⟩
    rw [current_wff_reservation_children] at hc
    exact hc

theorem current_wff_frozen_names_graph_exact {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (roots : List (Fin N)) (name : String) :
    CurrentWffToken.variable name ∈ roots.flatMap (currentWffFrozenTokens heap rank acyclic) ↔
      ∃ leaf, PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots leaf ∧
        currentWffReservationObject (heap leaf) = .label name := by
  constructor
  · intro hm
    rcases List.mem_flatMap.mp hm with ⟨root,hr,hm⟩
    rcases current_wff_frozen_name_reachable heap rank acyclic roots root (.root hr) name hm with ⟨leaf,hl,hv⟩
    exact ⟨leaf,hl,(current_wff_reservation_label _ _).mpr hv⟩
  · rintro ⟨leaf,hl,hv⟩
    have hv' := (current_wff_reservation_label _ _).mp hv
    have hm := (current_wff_frozen_name_descent heap rank acyclic leaf name).mpr (Or.inl hv')
    rcases current_wff_reachable_name_in_root heap rank acyclic roots leaf hl name hm with ⟨root,hr,hm⟩
    exact List.mem_flatMap.mpr ⟨root,hr,hm⟩

def currentWffTokenName {N : Nat} : CurrentWffToken N → Option String
  | .variable name => some name
  | _ => none

def currentWffTokenNames {N : Nat} (tokens : List (CurrentWffToken N)) : Finset String :=
  (tokens.filterMap currentWffTokenName).toFinset

theorem current_wff_token_names_mem {N : Nat} (tokens : List (CurrentWffToken N)) (name : String) :
    name ∈ currentWffTokenNames tokens ↔ CurrentWffToken.variable name ∈ tokens := by
  simp only [currentWffTokenNames,List.mem_toFinset,List.mem_filterMap]
  constructor
  · rintro ⟨token,ht,hn⟩
    cases token <;> simp_all [currentWffTokenName]
  · intro hm
    exact ⟨.variable name,hm,rfl⟩

-- Full source original-name prepass: no supplied name-coverage provider.
theorem current_wff_token_reservation_exact {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (roots : List (Fin N)) (initial : Finset String) :
    initial ∪ currentWffTokenNames
      (roots.flatMap (fun node => currentWffFrozenTokenize heap rank acyclic [.expression node])) =
      (pesReservationCollect (fun i => currentWffReservationObject (heap i)) roots initial).used := by
  ext name
  rw [Finset.mem_union,current_wff_token_names_mem,current_pes_reservation_collect_exact]
  simp_rw [current_wff_frozen_tokenize_root]
  rw [current_wff_frozen_names_graph_exact]

-- Compose the exact same prepass with the accepted physical-identity codec.
-- The heap condition is object representation, not a name-coverage oracle.
theorem current_wff_uid_token_reservation_exact {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (uid : Fin N ↪ Nat) (physical : Nat → PesReservationUidObject)
    (codec : ∀ node, physical (uid node) =
      pesReservationUidObject uid (currentWffReservationObject (heap node)))
    (roots : List (Fin N)) (initial : Finset String) :
    let result := pesReservationUidRun physical
      (pesReservationPotential (fun i => currentWffReservationObject (heap i)) ⟨roots,∅,initial⟩)
      (roots.map uid,∅,initial)
    result.1 = [] ∧ result.2.2 = initial ∪ currentWffTokenNames
      (roots.flatMap (fun node => currentWffFrozenTokenize heap rank acyclic [.expression node])) := by
  have hu := current_pes_reservation_uid_collect_exact
    (fun i => currentWffReservationObject (heap i)) uid physical codec roots initial
  constructor
  · exact hu.1
  · ext name
    rw [hu.2 name,Finset.mem_union,current_wff_token_names_mem]
    simp_rw [current_wff_frozen_tokenize_root]
    rw [current_wff_frozen_names_graph_exact]

end CryptoQUBO
