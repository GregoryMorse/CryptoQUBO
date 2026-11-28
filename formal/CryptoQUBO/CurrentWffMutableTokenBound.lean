module
public import CryptoQUBO.CurrentWffTokenReservation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source clear(); append(name) preserves object identity and removes all edges.
-- No semantic correctness of the compiled names is asserted by this heap view.
def currentWffReadHeap {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (compiled : Fin N → Option String) (node : Fin N) : CurrentWffHeapShape N :=
  match compiled node with
  | none => original node
  | some name => .variable name

theorem current_wff_read_heap_acyclic {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (compiled : Fin N → Option String) :
    ∀ node child, child ∈ currentWffHeapChildren (currentWffReadHeap original compiled node) →
      rank child < rank node := by
  intro node child hc
  cases hd : compiled node with
  | none => exact acyclic node child (by simpa [currentWffReadHeap,hd] using hc)
  | some name => simp [currentWffReadHeap,hd,currentWffHeapChildren] at hc

theorem current_wff_frozen_tokens_positive {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) : 0 < (currentWffFrozenTokens original rank acyclic node).length := by
  have h := congrArg List.length
    (current_wff_token_plan_exact original rank acyclic (.expression node))
  simp only [currentWffTokenTaskMeaning,List.length_cons] at h
  omega

-- The immutable ORIGINAL heap bounds every mutable generator pop, even after
-- arbitrary shared nodes collapse. The compiler must separately justify its
-- closing events, names, stack shape and semantics; no callback premise does so.
theorem current_wff_mutable_token_plan_decreases {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (compiled : Fin N → Option String) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N)) :
    (currentWffTokenPendingMeaning original rank acyclic
      ((currentWffTokenPlan (currentWffReadHeap original compiled) task).2++rest)).length <
    (currentWffTokenPendingMeaning original rank acyclic (task::rest)).length := by
  cases task with
  | emit token => exact current_wff_token_plan_decreases original rank acyclic (.emit token) rest
  | expression node =>
    cases hd : compiled node with
    | none =>
      have he : currentWffTokenPlan (currentWffReadHeap original compiled) (.expression node) =
          currentWffTokenPlan original (.expression node) := by
        simp only [currentWffTokenPlan,currentWffReadHeap,hd]
      rw [he]
      exact current_wff_token_plan_decreases original rank acyclic (.expression node) rest
    | some name =>
      have hp := current_wff_frozen_tokens_positive original rank acyclic node
      simp only [currentWffTokenPlan,currentWffReadHeap,hd,List.nil_append,
        currentWffTokenPendingMeaning,List.flatMap_cons,List.length_append,currentWffTokenTaskMeaning]
      omega

-- A finite actual trace may change the compiled heap between EVERY pop. Its
-- length is still bounded by the initial original token budget; no fixed heap,
-- unsharing, supplied fuel or invariant about name truth is needed for this bound.
def CurrentWffMutableTrace {N : Nat} (original : Fin N → CurrentWffHeapShape N) :
    List (CurrentWffTokenTask N) → Nat → List (CurrentWffTokenTask N) → Prop
  | tasks,0,final => tasks=final
  | [],_+1,_ => False
  | task::rest,steps+1,final => ∃ compiled : Fin N → Option String,
      CurrentWffMutableTrace original
        ((currentWffTokenPlan (currentWffReadHeap original compiled) task).2++rest) steps final

theorem current_wff_mutable_trace_budget {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (tasks : List (CurrentWffTokenTask N)) (steps : Nat) (final : List (CurrentWffTokenTask N))
    (trace : CurrentWffMutableTrace original tasks steps final) :
    steps + (currentWffTokenPendingMeaning original rank acyclic final).length ≤
      (currentWffTokenPendingMeaning original rank acyclic tasks).length := by
  induction steps generalizing tasks with
  | zero =>
    change tasks=final at trace
    subst tasks
    omega
  | succ steps ih =>
    cases tasks with
    | nil => exact False.elim trace
    | cons task rest =>
      rcases trace with ⟨compiled,ht⟩
      have hb := ih _ ht
      have hd := current_wff_mutable_token_plan_decreases original rank acyclic compiled task rest
      omega

end CryptoQUBO
