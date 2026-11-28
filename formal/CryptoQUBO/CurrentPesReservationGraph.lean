module
public import CryptoQUBO.CurrentPesSparseStore
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Builtin object-identity graph; dict children are keys followed by values. -/
inductive PesReservationObject (N : Nat) where
  | label : String → PesReservationObject N
  | container : List (Fin N) → PesReservationObject N
  | atom : PesReservationObject N

def pesReservationChildren {N : Nat} : PesReservationObject N → List (Fin N)
  | .container children => children
  | _ => []

structure PesReservationState (N : Nat) where
  todo : List (Fin N)
  visited : Finset (Fin N)
  used : Finset String

/-- Head is the source stack's last element, hence reversed extension. -/
def pesReservationStep {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) : PesReservationState N :=
  match state.todo with
  | [] => state
  | node :: rest =>
    match graph node with
    | .label name => ⟨rest,state.visited,insert name state.used⟩
    | .atom => ⟨rest,state.visited,state.used⟩
    | .container children =>
      if node ∈ state.visited then ⟨rest,state.visited,state.used⟩
      else ⟨children.reverse ++ rest,insert node state.visited,state.used⟩

def pesReservationBudget {N : Nat} (graph : Fin N → PesReservationObject N)
    (visited : Finset (Fin N)) : Nat :=
  ∑ i, if i ∈ visited then 0 else (pesReservationChildren (graph i)).length

def pesReservationPotential {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) : Nat := state.todo.length + pesReservationBudget graph state.visited

theorem current_pes_reservation_budget_insert {N : Nat} (graph : Fin N → PesReservationObject N)
    (visited : Finset (Fin N)) (node : Fin N) (hn : node ∉ visited) :
    pesReservationBudget graph (insert node visited) + (pesReservationChildren (graph node)).length =
      pesReservationBudget graph visited := by
  unfold pesReservationBudget
  have he : ∀ i : Fin N,
      (if i ∈ visited then 0 else (pesReservationChildren (graph i)).length) =
      (if i ∈ insert node visited then 0 else (pesReservationChildren (graph i)).length) +
        (if i = node then (pesReservationChildren (graph node)).length else 0) := by
    intro i
    by_cases hi : i = node
    · subst i; simp [hn]
    · simp [hi, Ne.symm hi]
  simp_rw [he]
  simp [Finset.sum_add_distrib]

theorem current_pes_reservation_step_potential {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) (ht : state.todo ≠ []) :
    pesReservationPotential graph (pesReservationStep graph state) + 1 =
      pesReservationPotential graph state := by
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => contradiction
    | cons node rest =>
      cases hg : graph node with
      | label name => simp [pesReservationPotential,pesReservationStep,hg,List.length_cons]; omega
      | atom => simp [pesReservationPotential,pesReservationStep,hg,List.length_cons]; omega
      | container children =>
        by_cases hn : node ∈ visited
        · simp [pesReservationPotential,pesReservationStep,hg,hn,List.length_cons]; omega
        · have hb := current_pes_reservation_budget_insert graph visited node hn
          simp only [hg,pesReservationChildren] at hb
          simp [pesReservationPotential,pesReservationStep,hg,hn,List.length_cons]
          omega

def pesReservationRun {N : Nat} (graph : Fin N → PesReservationObject N) :
    Nat → PesReservationState N → PesReservationState N
  | 0,state => state
  | fuel+1,state => if state.todo = [] then state else pesReservationRun graph fuel (pesReservationStep graph state)

theorem current_pes_reservation_run_terminates {N : Nat} (graph : Fin N → PesReservationObject N)
    (fuel : Nat) (state : PesReservationState N) (hf : pesReservationPotential graph state ≤ fuel) :
    (pesReservationRun graph fuel state).todo = [] := by
  induction fuel generalizing state with
  | zero =>
    simp only [pesReservationRun]
    have hl : state.todo.length = 0 := by unfold pesReservationPotential at hf; omega
    exact List.length_eq_zero_iff.mp hl
  | succ fuel ih =>
    by_cases ht : state.todo = []
    · simp [pesReservationRun,ht]
    · simp only [pesReservationRun,ht,↓reduceIte]
      apply ih
      have hp := current_pes_reservation_step_potential graph state ht
      omega


inductive PesReservationReachable {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) : Fin N → Prop where
  | root {node} : node ∈ roots → PesReservationReachable graph roots node
  | child {parent node} : PesReservationReachable graph roots parent →
      node ∈ pesReservationChildren (graph parent) → PesReservationReachable graph roots node

def pesReservationCovered {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) (node : Fin N) : Prop :=
  node ∈ state.todo ∨ match graph node with
    | .label name => name ∈ state.used
    | .container _ => node ∈ state.visited
    | .atom => True

theorem current_pes_reservation_step_used_mono {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) : state.used ⊆ (pesReservationStep graph state).used := by
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => simp [pesReservationStep]
    | cons node rest =>
      cases hg : graph node <;> simp [pesReservationStep,hg]
      split <;> simp

theorem current_pes_reservation_step_visited_mono {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) : state.visited ⊆ (pesReservationStep graph state).visited := by
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => simp [pesReservationStep]
    | cons node rest =>
      cases hg : graph node <;> simp [pesReservationStep,hg]
      split <;> simp

theorem current_pes_reservation_head_covered {N : Nat} (graph : Fin N → PesReservationObject N)
    (node : Fin N) (rest : List (Fin N)) (visited : Finset (Fin N)) (used : Finset String) :
    pesReservationCovered graph (pesReservationStep graph ⟨node::rest,visited,used⟩) node := by
  cases hg : graph node <;> simp [pesReservationCovered,pesReservationStep,hg]
  split <;> simp_all

theorem current_pes_reservation_rest_pending {N : Nat} (graph : Fin N → PesReservationObject N)
    (head : Fin N) (rest : List (Fin N)) (visited : Finset (Fin N)) (used : Finset String)
    (node : Fin N) (hn : node ∈ rest) :
    node ∈ (pesReservationStep graph ⟨head::rest,visited,used⟩).todo := by
  cases hg : graph head <;> simp [pesReservationStep,hg,hn]
  split <;> simp [hn]

theorem current_pes_reservation_covered_preserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) (node : Fin N) (hc : pesReservationCovered graph state node) :
    pesReservationCovered graph (pesReservationStep graph state) node := by
  rcases hc with ht | hc
  · cases state with
    | mk todo visited used =>
      cases todo with
      | nil => simp at ht
      | cons head rest =>
        rcases List.mem_cons.mp ht with he | hr
        · subst node; exact current_pes_reservation_head_covered graph head rest visited used
        · exact Or.inl (current_pes_reservation_rest_pending graph head rest visited used node hr)
  · right
    cases hg : graph node with
    | label name =>
      simp only [hg] at hc ⊢
      exact current_pes_reservation_step_used_mono graph state hc
    | container children =>
      simp only [hg] at hc ⊢
      exact current_pes_reservation_step_visited_mono graph state hc
    | atom => trivial

def pesReservationVisitedClosed {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) : Prop :=
  ∀ node ∈ state.visited, ∀ child ∈ pesReservationChildren (graph node),
    pesReservationCovered graph state child

theorem current_pes_reservation_visited_closed_step {N : Nat} (graph : Fin N → PesReservationObject N)
    (state : PesReservationState N) (hc : pesReservationVisitedClosed graph state) :
    pesReservationVisitedClosed graph (pesReservationStep graph state) := by
  intro node hn child hchild
  have old : node ∈ state.visited → pesReservationCovered graph (pesReservationStep graph state) child :=
    fun hm => current_pes_reservation_covered_preserved graph state child (hc node hm child hchild)
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => exact old hn
    | cons head rest =>
      cases hg : graph head with
      | label name => exact old (by simpa [pesReservationStep,hg] using hn)
      | atom => exact old (by simpa [pesReservationStep,hg] using hn)
      | container children =>
        by_cases hv : head ∈ visited
        · exact old (by simpa [pesReservationStep,hg,hv] using hn)
        · simp only [pesReservationStep,hg,hv,↓reduceIte,Finset.mem_insert] at hn
          rcases hn with he | hn
          · subst node
            left
            simpa [pesReservationStep,hg,hv,pesReservationChildren] using
              (List.mem_append_left rest (List.mem_reverse.mpr (by simpa [hg,pesReservationChildren] using hchild)))
          · exact old hn

theorem current_pes_reservation_pending_reachable_step {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (state : PesReservationState N)
    (hr : ∀ node ∈ state.todo, PesReservationReachable graph roots node) :
    ∀ node ∈ (pesReservationStep graph state).todo, PesReservationReachable graph roots node := by
  intro node hn
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => exact hr node hn
    | cons head rest =>
      have hh : PesReservationReachable graph roots head := hr head (by simp)
      have restReach : node ∈ rest → PesReservationReachable graph roots node :=
        fun hm => hr node (by simp [hm])
      cases hg : graph head with
      | label name => exact restReach (by simpa [pesReservationStep,hg] using hn)
      | atom => exact restReach (by simpa [pesReservationStep,hg] using hn)
      | container children =>
        by_cases hv : head ∈ visited
        · exact restReach (by simpa [pesReservationStep,hg,hv] using hn)
        · simp only [pesReservationStep,hg,hv,↓reduceIte,List.mem_append,List.mem_reverse] at hn
          rcases hn with hc | hr
          · exact PesReservationReachable.child hh (by simpa [hg,pesReservationChildren] using hc)
          · exact restReach hr

def pesReservationUsedSound {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (state : PesReservationState N) : Prop :=
  ∀ name ∈ state.used, name ∈ initial ∨ ∃ node,
    PesReservationReachable graph roots node ∧ graph node = .label name

theorem current_pes_reservation_used_sound_step {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (state : PesReservationState N)
    (hr : ∀ node ∈ state.todo, PesReservationReachable graph roots node)
    (hs : pesReservationUsedSound graph roots initial state) :
    pesReservationUsedSound graph roots initial (pesReservationStep graph state) := by
  intro name hn
  cases state with
  | mk todo visited used =>
    cases todo with
    | nil => exact hs name hn
    | cons head rest =>
      cases hg : graph head with
      | atom => exact hs name (by simpa [pesReservationStep,hg] using hn)
      | container children =>
        by_cases hv : head ∈ visited <;> exact hs name (by simpa [pesReservationStep,hg,hv] using hn)
      | label label =>
        simp only [pesReservationStep,hg,Finset.mem_insert] at hn
        rcases hn with he | hn
        · subst name; exact Or.inr ⟨head,hr head (by simp),hg⟩
        · exact hs name hn



def pesReservationInvariant {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (state : PesReservationState N) : Prop :=
  (∀ node ∈ state.todo, PesReservationReachable graph roots node) ∧
  pesReservationUsedSound graph roots initial state ∧
  (∀ node ∈ roots, pesReservationCovered graph state node) ∧
  pesReservationVisitedClosed graph state ∧ initial ⊆ state.used

theorem current_pes_reservation_initial_invariant {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) :
    pesReservationInvariant graph roots initial ⟨roots,∅,initial⟩ := by
  refine ⟨?_,?_,?_,?_,?_⟩
  · intro node hn; exact PesReservationReachable.root hn
  · intro name hn; exact Or.inl hn
  · intro node hn; exact Or.inl hn
  · intro node hn; simp at hn
  · exact Finset.Subset.refl _

theorem current_pes_reservation_invariant_step {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (state : PesReservationState N)
    (hi : pesReservationInvariant graph roots initial state) :
    pesReservationInvariant graph roots initial (pesReservationStep graph state) := by
  rcases hi with ⟨hr,hs,hc,hv,hm⟩
  refine ⟨current_pes_reservation_pending_reachable_step graph roots state hr,
    current_pes_reservation_used_sound_step graph roots initial state hr hs,?_,
    current_pes_reservation_visited_closed_step graph state hv,
    hm.trans (current_pes_reservation_step_used_mono graph state)⟩
  intro node hn
  exact current_pes_reservation_covered_preserved graph state node (hc node hn)

theorem current_pes_reservation_run_invariant {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (fuel : Nat) (state : PesReservationState N)
    (hi : pesReservationInvariant graph roots initial state) :
    pesReservationInvariant graph roots initial (pesReservationRun graph fuel state) := by
  induction fuel generalizing state with
  | zero => exact hi
  | succ fuel ih =>
    by_cases ht : state.todo = []
    · simpa [pesReservationRun,ht] using hi
    · simp only [pesReservationRun,ht,↓reduceIte]
      exact ih _ (current_pes_reservation_invariant_step graph roots initial state hi)

theorem current_pes_reservation_terminal_reachable_covered {N : Nat}
    (graph : Fin N → PesReservationObject N) (roots : List (Fin N)) (initial : Finset String)
    (state : PesReservationState N) (hi : pesReservationInvariant graph roots initial state)
    (ht : state.todo = []) (node : Fin N) (hr : PesReservationReachable graph roots node) :
    pesReservationCovered graph state node := by
  induction hr with
  | root hn => exact hi.2.2.1 _ hn
  | @child parent child hp hc ih =>
    rcases ih with htodo | ih
    · simp [ht] at htodo
    · cases hg : graph parent with
      | label name => simp [hg,pesReservationChildren] at hc
      | atom => simp [hg,pesReservationChildren] at hc
      | container children =>
        exact hi.2.2.2.1 parent (by simpa [hg] using ih) child hc

def pesReservationCollect {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) : PesReservationState N :=
  let state : PesReservationState N := ⟨roots,∅,initial⟩
  pesReservationRun graph (pesReservationPotential graph state) state

theorem current_pes_reservation_collect_terminal {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) :
    (pesReservationCollect graph roots initial).todo = [] := by
  exact current_pes_reservation_run_terminates graph _ _ (Nat.le_refl _)

theorem current_pes_reservation_collect_exact {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (name : String) :
    name ∈ (pesReservationCollect graph roots initial).used ↔ name ∈ initial ∨
      ∃ node, PesReservationReachable graph roots node ∧ graph node = .label name := by
  have hi := current_pes_reservation_run_invariant graph roots initial
    (pesReservationPotential graph ⟨roots,∅,initial⟩) ⟨roots,∅,initial⟩
    (current_pes_reservation_initial_invariant graph roots initial)
  change pesReservationInvariant graph roots initial (pesReservationCollect graph roots initial) at hi
  constructor
  · exact hi.2.1 name
  · rintro (hn | ⟨node,hr,hg⟩)
    · exact hi.2.2.2.2 hn
    · have hc := current_pes_reservation_terminal_reachable_covered graph roots initial
        (pesReservationCollect graph roots initial) hi
        (current_pes_reservation_collect_terminal graph roots initial) node hr
      simpa [pesReservationCovered,current_pes_reservation_collect_terminal,hg] using hc

/-- Literal while-loop execution, distinct from the sufficient-fuel implementation. -/
inductive PesReservationExecution {N : Nat} (graph : Fin N → PesReservationObject N) :
    PesReservationState N → PesReservationState N → Prop where
  | done {state} : state.todo = [] → PesReservationExecution graph state state
  | step {state final} : state.todo ≠ [] →
      PesReservationExecution graph (pesReservationStep graph state) final →
      PesReservationExecution graph state final

theorem current_pes_reservation_run_source_execution {N : Nat} (graph : Fin N → PesReservationObject N)
    (fuel : Nat) (state : PesReservationState N) (hf : pesReservationPotential graph state ≤ fuel) :
    PesReservationExecution graph state (pesReservationRun graph fuel state) := by
  induction fuel generalizing state with
  | zero =>
    exact PesReservationExecution.done (current_pes_reservation_run_terminates graph 0 state hf)
  | succ fuel ih =>
    by_cases ht : state.todo = []
    · simpa [pesReservationRun,ht] using (PesReservationExecution.done ht : PesReservationExecution graph state state)
    · simp only [pesReservationRun,ht,↓reduceIte]
      refine PesReservationExecution.step ht (ih _ ?_)
      have hp := current_pes_reservation_step_potential graph state ht
      omega



theorem current_pes_reservation_execution_unique {N : Nat} (graph : Fin N → PesReservationObject N)
    (state left right : PesReservationState N)
    (hl : PesReservationExecution graph state left) (hr : PesReservationExecution graph state right) :
    left = right := by
  induction hl generalizing right with
  | done ht =>
    cases hr with
    | done => rfl
    | step hn _ => contradiction
  | step hn hl ih =>
    cases hr with
    | done ht => contradiction
    | step _ hr => exact ih _ hr

theorem current_pes_reservation_source_result_exact {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (final : PesReservationState N)
    (he : PesReservationExecution graph ⟨roots,∅,initial⟩ final) (name : String) :
    name ∈ final.used ↔ name ∈ initial ∨
      ∃ node, PesReservationReachable graph roots node ∧ graph node = .label name := by
  have hc : PesReservationExecution graph ⟨roots,∅,initial⟩ (pesReservationCollect graph roots initial) :=
    current_pes_reservation_run_source_execution graph _ _ (Nat.le_refl _)
  rw [current_pes_reservation_execution_unique graph _ final _ he hc]
  exact current_pes_reservation_collect_exact graph roots initial name

theorem current_pes_reservation_root_string_covered {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (node : Fin N) (name : String)
    (hr : node ∈ roots) (hg : graph node = .label name) :
    name ∈ (pesReservationCollect graph roots initial).used := by
  exact (current_pes_reservation_collect_exact graph roots initial name).mpr
    (Or.inr ⟨node,PesReservationReachable.root hr,hg⟩)

theorem current_pes_reservation_pair_endpoints_covered {N : Nat}
    (graph : Fin N → PesReservationObject N) (roots : List (Fin N)) (initial : Finset String)
    (key left right : Fin N) (a b : String)
    (hk : PesReservationReachable graph roots key)
    (hg : graph key = .container [left,right])
    (ha : graph left = .label a) (hb : graph right = .label b) :
    a ∈ (pesReservationCollect graph roots initial).used ∧
    b ∈ (pesReservationCollect graph roots initial).used := by
  constructor
  · exact (current_pes_reservation_collect_exact graph roots initial a).mpr
      (Or.inr ⟨left,PesReservationReachable.child hk (by simp [hg,pesReservationChildren]),ha⟩)
  · exact (current_pes_reservation_collect_exact graph roots initial b).mpr
      (Or.inr ⟨right,PesReservationReachable.child hk (by simp [hg,pesReservationChildren]),hb⟩)


end CryptoQUBO
