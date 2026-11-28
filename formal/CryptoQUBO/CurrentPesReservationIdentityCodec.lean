module
public import CryptoQUBO.CurrentPesReservationGraph
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive PesReservationUidObject where
  | label : String → PesReservationUidObject
  | container : List Nat → PesReservationUidObject
  | atom : PesReservationUidObject

def pesReservationUidObject {N : Nat} (uid : Fin N ↪ Nat) :
    PesReservationObject N → PesReservationUidObject
  | .label name => .label name
  | .container children => .container (children.map uid)
  | .atom => .atom

def PesReservationUidState := List Nat × Finset Nat × Finset String

def pesReservationUidState {N : Nat} (uid : Fin N ↪ Nat) (s : PesReservationState N) :
    PesReservationUidState := (s.todo.map uid,s.visited.map uid,s.used)

def pesReservationUidStep (heap : Nat → PesReservationUidObject)
    (s : PesReservationUidState) : PesReservationUidState :=
  match s.1 with
  | [] => s
  | node::rest => match heap node with
    | .label name => (rest,s.2.1,insert name s.2.2)
    | .atom => (rest,s.2.1,s.2.2)
    | .container children =>
      if node∈s.2.1 then (rest,s.2.1,s.2.2)
      else (children.reverse++rest,insert node s.2.1,s.2.2)

def pesReservationUidRun (heap : Nat → PesReservationUidObject) :
    Nat → PesReservationUidState → PesReservationUidState
  | 0,s => s
  | fuel+1,s => if s.1=[] then s else pesReservationUidRun heap fuel (pesReservationUidStep heap s)

theorem current_pes_reservation_uid_step {N : Nat} (graph : Fin N → PesReservationObject N)
    (uid : Fin N ↪ Nat) (heap : Nat → PesReservationUidObject)
    (hheap : ∀ node,heap (uid node)=pesReservationUidObject uid (graph node))
    (s : PesReservationState N) :
    pesReservationUidStep heap (pesReservationUidState uid s)=
      pesReservationUidState uid (pesReservationStep graph s) := by
  cases s with
  | mk todo visited used =>
    cases todo with
    | nil => rfl
    | cons node rest =>
      cases hg : graph node with
      | label name => simp [pesReservationUidStep,pesReservationUidState,pesReservationStep,hheap,hg,pesReservationUidObject]; rfl
      | atom => simp [pesReservationUidStep,pesReservationUidState,pesReservationStep,hheap,hg,pesReservationUidObject]; rfl
      | container children =>
        by_cases hv : node∈visited <;>
          simp [pesReservationUidStep,pesReservationUidState,pesReservationStep,hheap,hg,pesReservationUidObject,hv,List.map_reverse] <;> rfl

theorem current_pes_reservation_uid_run {N : Nat} (graph : Fin N → PesReservationObject N)
    (uid : Fin N ↪ Nat) (heap : Nat → PesReservationUidObject)
    (hheap : ∀ node,heap (uid node)=pesReservationUidObject uid (graph node))
    (fuel : Nat) (s : PesReservationState N) :
    pesReservationUidRun heap fuel (pesReservationUidState uid s)=
      pesReservationUidState uid (pesReservationRun graph fuel s) := by
  induction fuel generalizing s with
  | zero => rfl
  | succ fuel ih =>
    by_cases ht : s.todo=[]
    · simp [pesReservationUidRun,pesReservationRun,pesReservationUidState,ht]; rfl
    · simp only [pesReservationUidRun,pesReservationUidState,List.map_eq_nil_iff,ht,↓reduceIte]
      change pesReservationUidRun heap fuel (pesReservationUidStep heap (pesReservationUidState uid s))=_
      rw [current_pes_reservation_uid_step graph uid heap hheap,ih]
      simp only [pesReservationRun,ht,↓reduceIte]
      rfl

theorem current_pes_reservation_uid_collect_exact {N : Nat} (graph : Fin N → PesReservationObject N)
    (uid : Fin N ↪ Nat) (heap : Nat → PesReservationUidObject)
    (hheap : ∀ node,heap (uid node)=pesReservationUidObject uid (graph node))
    (roots : List (Fin N)) (initial : Finset String) :
    let result := pesReservationUidRun heap
      (pesReservationPotential graph ⟨roots,∅,initial⟩) (roots.map uid,∅,initial)
    result.1=[] ∧ ∀ name,name∈result.2.2 ↔ name∈initial ∨
      ∃ node,PesReservationReachable graph roots node ∧ graph node=.label name := by
  intro result
  have he : result=pesReservationUidState uid (pesReservationCollect graph roots initial) := by
    exact current_pes_reservation_uid_run graph uid heap hheap _ ⟨roots,∅,initial⟩
  rw [he]
  constructor
  · change (pesReservationCollect graph roots initial).todo.map uid=[]
    change (pesReservationRun graph (pesReservationPotential graph ⟨roots,∅,initial⟩) ⟨roots,∅,initial⟩).todo.map uid=[]
    rw [current_pes_reservation_run_terminates graph _ _ (Nat.le_refl _)]
    rfl
  · exact current_pes_reservation_collect_exact graph roots initial

end CryptoQUBO
