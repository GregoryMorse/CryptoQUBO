module
public import CryptoQUBO.CurrentWffNamedEmission
public import CryptoQUBO.CurrentWffMutableTokenBound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Finite payload inventory, not a bound on legal source payloads. The concrete
-- wrapper uses candidate n = (n,), scanned before the compiler mutates its DAG.
theorem current_wff_payload_available {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) :
    ∃ offset, candidate (start + offset) ∉ used := by
  by_contra hn
  have hall : ∀ offset, candidate (start + offset) ∈ used := by
    simpa only [not_exists, not_not] using hn
  have hi : Function.Injective (fun j => candidate (start+j)) := by
    intro a b h
    have := injective h
    omega
  have hs : (Finset.range (used.card+1)).image (fun j => candidate (start+j)) ⊆ used := by
    intro x hx
    obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hx
    exact hall j
  have hc := Finset.card_le_card hs
  rw [Finset.card_image_of_injective _ hi, Finset.card_range] at hc
  omega

def currentWffPayloadOffset {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) : Nat :=
  Nat.find (current_wff_payload_available candidate injective used start)

theorem current_wff_payload_offset_contract {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) :
    candidate (start + currentWffPayloadOffset candidate injective used start) ∉ used ∧
    ∀ j < currentWffPayloadOffset candidate injective used start,
      candidate (start+j) ∈ used := by
  exact ⟨Nat.find_spec (current_wff_payload_available candidate injective used start),
    fun j hj => not_not.mp (Nat.find_min (current_wff_payload_available candidate injective used start) hj)⟩

theorem current_wff_payload_offset_hit {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) (hit : candidate start ∈ used) :
    currentWffPayloadOffset candidate injective used start =
      currentWffPayloadOffset candidate injective used (start+1)+1 := by
  have hc := current_wff_payload_offset_contract candidate injective used start
  have hn := (current_wff_payload_offset_contract candidate injective used (start+1)).1
  have hp : 0 < currentWffPayloadOffset candidate injective used start := by
    by_contra hz
    have he : currentWffPayloadOffset candidate injective used start = 0 := by omega
    exact hc.1 (by simpa only [he, Nat.add_zero] using hit)
  have ha : currentWffPayloadOffset candidate injective used (start+1) ≤
      currentWffPayloadOffset candidate injective used start-1 := by
    apply Nat.find_min' (current_wff_payload_available candidate injective used (start+1))
    have he : start+1+(currentWffPayloadOffset candidate injective used start-1) =
        start+currentWffPayloadOffset candidate injective used start := by omega
    simpa only [he] using hc.1
  have hb : currentWffPayloadOffset candidate injective used start ≤
      currentWffPayloadOffset candidate injective used (start+1)+1 := by
    apply Nat.find_min' (current_wff_payload_available candidate injective used start)
    simpa only [Nat.add_assoc, Nat.add_comm 1] using hn
  omega

-- Exact while-loop: increment on hits, return the first miss. No search fuel.
def currentWffPayloadSearch {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) : Nat :=
  if hit : candidate start ∈ used then currentWffPayloadSearch candidate injective used (start+1)
  else start
termination_by currentWffPayloadOffset candidate injective used start
decreasing_by
  have h := current_wff_payload_offset_hit candidate injective used start hit
  omega

theorem current_wff_payload_search_exact {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (used : Finset Payload) (start : Nat) :
    currentWffPayloadSearch candidate injective used start =
      start + currentWffPayloadOffset candidate injective used start := by
  suffices h : ∀ n, ∀ i, currentWffPayloadOffset candidate injective used i = n →
      currentWffPayloadSearch candidate injective used i =
        i + currentWffPayloadOffset candidate injective used i from h _ start rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih i hn
  rw [currentWffPayloadSearch]
  split
  · rename_i hit
    have hs := current_wff_payload_offset_hit candidate injective used i hit
    rw [ih _ (by omega) (i+1) rfl]
    omega
  · rename_i miss
    have hz : currentWffPayloadOffset candidate injective used i = 0 := by
      apply Nat.eq_zero_of_le_zero
      apply Nat.find_min' (current_wff_payload_available candidate injective used i)
      simpa only [Nat.add_zero] using miss
    omega

-- Reverse origin is derived from the actual append-on-miss transition. No
-- readiness, semantic cache invariant or successful-witness provider is assumed.
theorem current_wff_block_cache_step_log_origin {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (keys : Finset String) (key : Key)
    (state : CurrentWffBlockCacheState Key) (outputs : List String) (old : Key)
    (hm : (outputs,old) ∈ (currentWffBlockCacheStep recipe keys key state).2.1) :
    (outputs,old) ∈ state.1 ∨ old = key := by
  cases hh : state.2.1 key with
  | some previous => exact Or.inl (by simpa only [currentWffBlockCacheStep,hh] using hm)
  | none =>
    simp only [currentWffBlockCacheStep,hh,List.mem_append,List.mem_singleton] at hm
    rcases hm with hm | hm
    · exact Or.inl hm
    · exact Or.inr (congrArg Prod.snd hm)

theorem current_wff_block_cache_run_log_origin {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffBlockCacheState Key)
    (requests : List (Finset String × Key)) (outputs : List String) (key : Key)
    (hm : (outputs,key) ∈ (currentWffBlockCacheRun recipe state requests).2.1) :
    (outputs,key) ∈ state.1 ∨ key ∈ requests.map Prod.snd := by
  induction requests generalizing state with
  | nil => exact Or.inl hm
  | cons request requests ih =>
    rcases ih _ hm with hm | hm
    · rcases current_wff_block_cache_step_log_origin recipe request.1 request.2 state outputs key hm with hm | he
      · exact Or.inl hm
      · exact Or.inr (by simp [he])
    · exact Or.inr (List.mem_cons_of_mem _ hm)

-- Cache-map provenance also follows directly, even without semantic Ready.
theorem current_wff_block_cache_run_cache_origin {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffBlockCacheState Key)
    (requests : List (Finset String × Key)) (key : Key) (outputs : List String)
    (hh : (currentWffBlockCacheRun recipe state requests).2.2.1 key = some outputs) :
    state.2.1 key = some outputs ∨ key ∈ requests.map Prod.snd := by
  induction requests generalizing state with
  | nil => exact Or.inl hh
  | cons request requests ih =>
    rcases ih _ hh with hh | hm
    · cases hit : state.2.1 request.2 with
      | some previous => exact Or.inl (by simpa only [currentWffBlockCacheStep,hit] using hh)
      | none =>
        by_cases he : key = request.2
        · exact Or.inr (by simp [he])
        · exact Or.inl (by simpa [currentWffBlockCacheStep,hit,Function.update,he] using hh)
    · exact Or.inr (List.mem_cons_of_mem _ hm)

def currentWffConjunctionPayload {Payload : Type} :
    Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload) → Option Payload
  | .inr (.conjunction payload _) => some payload
  | _ => none

def currentWffConjunctionInventory {Payload : Type} [DecidableEq Payload]
    (requests : List (Finset String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))) :
    Finset Payload := (requests.filterMap (fun request => currentWffConjunctionPayload request.2)).toFinset

theorem current_wff_private_root_cache_miss {Payload : Type} [DecidableEq Payload]
    (recipe : CurrentWffCacheRecipe (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (reserved : Finset String)
    (requests : List (Finset String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (payload : Payload) (inputs : List String)
    (fresh : payload ∉ currentWffConjunctionInventory requests) :
    (currentWffBlockCacheRun recipe (currentWffBlockCacheInitial reserved) requests).2.2.1
      (.inr (.conjunction payload inputs)) = none := by
  cases hh : (currentWffBlockCacheRun recipe (currentWffBlockCacheInitial reserved) requests).2.2.1
      (.inr (.conjunction payload inputs)) with
  | none => rfl
  | some outputs =>
    have origin := current_wff_block_cache_run_cache_origin recipe
      (currentWffBlockCacheInitial reserved) requests (.inr (.conjunction payload inputs)) outputs hh
    rcases origin with impossible | origin
    · simp [currentWffBlockCacheInitial] at impossible
    · exfalso
      apply fresh
      obtain ⟨request,hm,he⟩ := List.mem_map.mp origin
      apply List.mem_toFinset.mpr
      exact List.mem_filterMap.mpr ⟨request,hm,by simp [currentWffConjunctionPayload,he]⟩

-- Source tuple singleton candidates are injective; the search starts at zero.
theorem current_wff_singleton_payload_injective :
    Function.Injective (fun n : Nat => [n]) := by
  intro a b h
  simpa only [List.cons.injEq, and_true] using h

-- A syntactic inventory superset suffices: it need not encode cached truth.
theorem current_wff_private_root_search_miss {Payload : Type} [DecidableEq Payload]
    (candidate : Nat → Payload) (injective : Function.Injective candidate)
    (sourcePayloads : Finset Payload)
    (recipe : CurrentWffCacheRecipe (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (reserved : Finset String)
    (requests : List (Finset String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (covered : currentWffConjunctionInventory requests ⊆ sourcePayloads)
    (inputs : List String) :
    (currentWffBlockCacheRun recipe (currentWffBlockCacheInitial reserved) requests).2.2.1
      (.inr (.conjunction (candidate (currentWffPayloadSearch candidate injective sourcePayloads 0)) inputs)) = none := by
  apply current_wff_private_root_cache_miss
  intro hm
  apply (current_wff_payload_offset_contract candidate injective sourcePayloads 0).1
  simpa only [current_wff_payload_search_exact, Nat.zero_add] using covered hm

-- A proved miss, rather than an assumed final-log shape, owns the final entry.
theorem current_wff_private_root_last_definition {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (keys : Finset String) (root : Key)
    (state : CurrentWffBlockCacheState Key) (miss : state.2.1 root = none) :
    let result := currentWffBlockCacheStep recipe keys root state
    result.2.1 = state.1 ++ [(result.1,root)] ∧
      result.1.length = recipe.2.1 root ∧ result.1.Nodup ∧
      (∀ wire ∈ result.1, wire ∉ state.2.2.2 ∧ wire ∉ keys) := by
  have hf := current_wff_name_block_contract keys state.2.2 (recipe.2.1 root)
  simp only [currentWffBlockCacheStep, miss]
  exact ⟨True.intro,hf.1,hf.2.1,hf.2.2.1⟩

-- The immutable pre-mutation token scan contains every reachable marker object,
-- including repeated/shared descendants and the zero-child case.
theorem current_wff_frozen_marker_descent {N : Nat}
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (node marker : Fin N) :
    CurrentWffToken.marker marker ∈ currentWffFrozenTokens heap rank acyclic node ↔
      (node = marker ∧ ∃ code index payload children, heap node = .marker code index payload children) ∨
      ∃ child, child ∈ currentWffHeapChildren (heap node) ∧
        CurrentWffToken.marker marker ∈ currentWffFrozenTokens heap rank acyclic child := by
  rw [currentWffFrozenTokens]
  split <;> simp_all [currentWffHeapChildren,List.mem_flatMap,eq_comm,or_comm]

theorem current_wff_reachable_marker_in_roots {N : Nat}
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (roots : List (Fin N)) (node marker : Fin N)
    (reachable : PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots node)
    (hm : CurrentWffToken.marker marker ∈ currentWffFrozenTokens heap rank acyclic node) :
    CurrentWffToken.marker marker ∈ roots.flatMap (currentWffFrozenTokens heap rank acyclic) := by
  induction reachable with
  | root hr => exact List.mem_flatMap.mpr ⟨_,hr,hm⟩
  | @child parent child hp hc ih =>
    apply ih
    apply (current_wff_frozen_marker_descent heap rank acyclic parent marker).mpr
    right
    exact ⟨child,by simpa only [current_wff_reservation_children] using hc,hm⟩

-- The shape model stores a payload ID; a codec maps that ID to the exact tuple.
def currentWffTokenAndPayload {N : Nat} {Payload : Type}
    (heap : Fin N → CurrentWffHeapShape N) (payload : Nat → Payload) (andCode : Nat) :
    CurrentWffToken N → Option Payload
  | .marker node => match heap node with
    | .marker code _ p _ => if code = andCode then some (payload p) else none
    | _ => none
  | _ => none

def currentWffFrozenAndInventory {N : Nat} {Payload : Type} [DecidableEq Payload]
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (payload : Nat → Payload) (andCode : Nat) (roots : List (Fin N)) : Finset Payload :=
    ((roots.flatMap (currentWffFrozenTokens heap rank acyclic)).filterMap
      (currentWffTokenAndPayload heap payload andCode)).toFinset

theorem current_wff_reachable_and_payload_scanned {N : Nat} {Payload : Type} [DecidableEq Payload]
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (payload : Nat → Payload) (andCode : Nat) (roots : List (Fin N))
    (node : Fin N) (index p : Nat) (children : List (Fin N))
    (reachable : PesReservationReachable (fun i => currentWffReservationObject (heap i)) roots node)
    (shape : heap node = .marker andCode index p children) :
    payload p ∈ currentWffFrozenAndInventory heap rank acyclic payload andCode roots := by
  apply List.mem_toFinset.mpr
  apply List.mem_filterMap.mpr
  refine ⟨.marker node,?_,?_⟩
  · apply current_wff_reachable_marker_in_roots heap rank acyclic roots node node reachable
    apply (current_wff_frozen_marker_descent heap rank acyclic node node).mpr
    exact Or.inl ⟨rfl,andCode,index,p,children,shape⟩
  · simp [currentWffTokenAndPayload,shape]

-- clear/append cannot introduce a new marker payload; object identity and its
-- marker fields come from the original heap whenever a marker is still read.
theorem current_wff_mutable_marker_original {N : Nat}
    (heap : Fin N → CurrentWffHeapShape N) (compiled : Fin N → Option String)
    (node : Fin N) (code index p : Nat) (children : List (Fin N))
    (shape : currentWffReadHeap heap compiled node = .marker code index p children) :
    heap node = .marker code index p children := by
  cases hh : compiled node with
  | none => simpa only [currentWffReadHeap,hh] using shape
  | some name => simp [currentWffReadHeap,hh] at shape

-- A mutable pop may replace an expression by a variable. It cannot add a marker
-- to the immutable pending meaning, even when a queued closing object collapsed.
theorem current_wff_mutable_plan_marker_origin {N : Nat}
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (compiled : Fin N → Option String) (task : CurrentWffTokenTask N) (marker : Fin N)
    (hm : CurrentWffToken.marker marker ∈
      (currentWffTokenPlan (currentWffReadHeap heap compiled) task).1 ::
        currentWffTokenPendingMeaning heap rank acyclic
          (currentWffTokenPlan (currentWffReadHeap heap compiled) task).2) :
    CurrentWffToken.marker marker ∈ currentWffTokenTaskMeaning heap rank acyclic task := by
  cases task with
  | emit token => exact hm
  | expression node =>
    cases hh : compiled node with
    | none =>
      have he : currentWffTokenPlan (currentWffReadHeap heap compiled) (.expression node) =
          currentWffTokenPlan heap (.expression node) := by
        simp only [currentWffTokenPlan,currentWffReadHeap,hh]
      rw [he] at hm
      rw [current_wff_token_plan_exact heap rank acyclic (.expression node)]
      exact hm
    | some name =>
      simp [currentWffTokenPlan,currentWffReadHeap,hh,currentWffTokenPendingMeaning] at hm

-- This relation records the actual token emitted by every pop, with arbitrary
-- interleaved compiler collapses. It imposes no semantic/cached-truth oracle.
inductive CurrentWffMutableTokenEvents {N : Nat} (heap : Fin N → CurrentWffHeapShape N) :
    List (CurrentWffTokenTask N) → List (CurrentWffToken N) → List (CurrentWffTokenTask N) → Prop where
  | stop : ∀ (tasks : List (CurrentWffTokenTask N)), CurrentWffMutableTokenEvents heap tasks [] tasks
  | step : ∀ (compiled : Fin N → Option String) (task : CurrentWffTokenTask N)
      (rest : List (CurrentWffTokenTask N)) (events : List (CurrentWffToken N))
      (final : List (CurrentWffTokenTask N)),
      CurrentWffMutableTokenEvents heap
        ((currentWffTokenPlan (currentWffReadHeap heap compiled) task).2 ++ rest) events final →
      CurrentWffMutableTokenEvents heap (task::rest)
        ((currentWffTokenPlan (currentWffReadHeap heap compiled) task).1 :: events) final

theorem current_wff_mutable_events_marker_origin {N : Nat}
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (tasks : List (CurrentWffTokenTask N)) (events : List (CurrentWffToken N))
    (final : List (CurrentWffTokenTask N))
    (trace : CurrentWffMutableTokenEvents heap tasks events final) (marker : Fin N)
    (hm : CurrentWffToken.marker marker ∈ events) :
    CurrentWffToken.marker marker ∈ currentWffTokenPendingMeaning heap rank acyclic tasks := by
  induction trace with
  | stop tasks => simp at hm
  | step compiled task rest events final tail ih =>
    simp only [List.mem_cons] at hm
    simp only [currentWffTokenPendingMeaning,List.flatMap_cons,List.mem_append]
    rcases hm with he | hm
    · left
      apply current_wff_mutable_plan_marker_origin heap rank acyclic compiled task marker
      exact List.mem_cons.mpr (Or.inl he)
    · have ht := ih hm
      simp only [currentWffTokenPendingMeaning,List.flatMap_append,List.mem_append] at ht
      rcases ht with ht | ht
      · left
        apply current_wff_mutable_plan_marker_origin heap rank acyclic compiled task marker
        exact List.mem_cons_of_mem _ ht
      · exact Or.inr ht

theorem current_wff_mutable_events_and_inventory {N : Nat} {Payload : Type} [DecidableEq Payload]
    (heap : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (payload : Nat → Payload) (andCode : Nat) (roots : List (Fin N))
    (events : List (CurrentWffToken N)) (final : List (CurrentWffTokenTask N))
    (trace : CurrentWffMutableTokenEvents heap (roots.map .expression) events final) :
    (events.filterMap (currentWffTokenAndPayload heap payload andCode)).toFinset ⊆
      currentWffFrozenAndInventory heap rank acyclic payload andCode roots := by
  intro p hp
  obtain ⟨token,ht,hp⟩ := List.mem_filterMap.mp (List.mem_toFinset.mp hp)
  cases token with
  | marker marker =>
    have hm := current_wff_mutable_events_marker_origin heap rank acyclic _ _ _ trace marker ht
    have hm' : CurrentWffToken.marker marker ∈ roots.flatMap (currentWffFrozenTokens heap rank acyclic) := by
      simpa [currentWffTokenPendingMeaning,currentWffTokenTaskMeaning] using hm
    exact List.mem_toFinset.mpr (List.mem_filterMap.mpr ⟨.marker marker,hm',hp⟩)
  | «variable» name => simp [currentWffTokenAndPayload] at hp
  | constant b => simp [currentWffTokenAndPayload] at hp
  | negative node => simp [currentWffTokenAndPayload] at hp
  | leftParen => simp [currentWffTokenAndPayload] at hp
  | rightParen node => simp [currentWffTokenAndPayload] at hp
  | binary code => simp [currentWffTokenAndPayload] at hp

end CryptoQUBO
