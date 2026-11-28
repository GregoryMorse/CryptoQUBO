module
public import CryptoQUBO.AesMixedSourceMachine
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem aes_mixed_source_run_append [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (a b : Nat)
    (before middle after : AesMixedSourceState N)
    (first : AesMixedSourceRun original a before middle)
    (second : AesMixedSourceRun original b middle after) :
    AesMixedSourceRun original (a+b) before after := by
  induction first with
  | zero => simpa only [Nat.zero_add] using second
  | step n before during middle one tail ih =>
    simpa only [Nat.add_assoc,Nat.add_comm,Nat.add_left_comm] using
      AesMixedSourceRun.step (original:=original) (n+b) before during after one (ih second)

/-- Install actual pending child tasks without changing the heap/cache/log. -/
def aesMixedSourceChildren {N : Nat} (before : AesMixedSourceState N)
    (children : List (Fin N)) (rest : List (CurrentWffTokenTask N)) : AesMixedSourceState N :=
  (children.map .expression++rest,none,before.2.2.1,before.2.2.2.1,
    before.2.2.2.2.1,before.2.2.2.2.2)

theorem aes_mixed_source_feed_variable [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (before : AesMixedSourceState N)
    (wire : String) (held : before.2.1 = some (.variable wire))
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    aesMixedSourceMicroStep original before = some
      (before.1,none,.variable wire::before.2.2.1,before.2.2.2.1,
        before.2.2.2.2.1,before.2.2.2.2.2) := by
  cases hs : before.2.2.1 with
  | nil => simp [aesMixedSourceMicroStep,held,hs]; rfl
  | cons token rest =>
    cases token <;> simp [currentWffStackTopNot,hs] at plain <;>
      simp [aesMixedSourceMicroStep,held,hs] <;> rfl

/-- Complete actual child delivery for arbitrary ordered names, aliases,
repeated nodes and zero children. The names are tied to actual heap reads;
neither a successful child trace nor a Boolean output callback is supplied.
Recursive production of children not already variables is a separate clause. -/
theorem aes_mixed_source_variable_children [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N)
    (cleared : Fin N → Option String)
    (children : List (Fin N)) (wires : List String)
    (reads : List.Forall₂ (fun node wire =>
      currentWffReadHeap original cleared node = .variable wire) children wires)
    (before : AesMixedSourceState N) (rest : List (CurrentWffTokenTask N))
    (heap : before.2.2.2.1 = cleared)
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    AesMixedSourceRun original (2*children.length) (aesMixedSourceChildren before children rest)
      (rest,none,wires.reverse.map .variable++before.2.2.1,before.2.2.2.1,
        before.2.2.2.2.1,before.2.2.2.2.2) := by
  induction reads generalizing before with
  | nil => simpa only [aesMixedSourceChildren,List.map_nil,List.nil_append,List.length_nil,
      Nat.mul_zero,List.reverse_nil] using (AesMixedSourceRun.zero (original:=original)
        (aesMixedSourceChildren before [] rest))
  | @cons node wire nodes wires read reads ih =>
    let start := aesMixedSourceChildren before (node::nodes) rest
    let fetched : AesMixedSourceState N :=
      (nodes.map .expression++rest,some (.variable wire),before.2.2.1,before.2.2.2.1,
        before.2.2.2.2.1,before.2.2.2.2.2)
    let middle : AesMixedSourceState N :=
      (nodes.map .expression++rest,none,.variable wire::before.2.2.1,before.2.2.2.1,
        before.2.2.2.2.1,before.2.2.2.2.2)
    have fetch : aesMixedSourceMicroStep original start = some fetched := by
      simp [start,aesMixedSourceChildren,aesMixedSourceMicroStep,currentWffTokenPlan,heap,read,fetched]
    have feed : aesMixedSourceMicroStep original fetched = some middle :=
      aes_mixed_source_feed_variable original fetched wire rfl plain
    have head : AesMixedSourceRun original 2 start middle :=
      .step 1 start fetched middle fetch (.step 0 fetched middle middle feed (.zero middle))
    have tail := ih middle heap (by simp [middle,currentWffStackTopNot])
    have tail' : AesMixedSourceRun original (2*nodes.length) middle
        (rest,none,wires.reverse.map .variable++(.variable wire::before.2.2.1),
          before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2) := by
      simpa only [aesMixedSourceChildren,middle] using tail
    simpa only [List.length_cons,Nat.mul_add,Nat.mul_one,List.reverse_cons,List.map_append,
      List.map_cons,List.map_nil,List.append_assoc,List.singleton_append,Nat.add_comm]
      using aes_mixed_source_run_append original 2 (2*nodes.length) start middle _ head tail'

/-- The actual marker caller completes its ordered name reads and the affine
cache close. Arbitrary current heap names include both literal leaves and
previously compiled roots. Repeated/aliased children and zero arity are allowed.
This local group contract does not assert recursive raw-child production. -/
theorem aes_mixed_source_affine_group [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (before : AesMixedSourceState N)
    (owner : Fin N) (index : Nat) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (children : List (Fin N))
    (wires : List String) (rest : List (CurrentWffTokenTask N))
    (tasks : before.1 = .expression owner::rest) (held : before.2.1 = none)
    (read : currentWffReadHeap original before.2.2.2.1 owner =
      .marker 23 index (aesAffineCompilerPayloadCode (masks,constants,basis)) children)
    (reads : List.Forall₂ (fun node wire =>
      currentWffReadHeap original before.2.2.2.1 node = .variable wire) children wires)
    (same : masks.length = constants.length) (basisWidth : basis.length = masks.length)
    (bound : index < masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps before.2.2.2.2.1)
    (available : AesMixedSourceAvailable original before) :
    let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
    result.1.length = masks.length ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps result.2 ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ before.2.2.2.2.1.2.1, wire ∈ result.2.2.1) ∧
      before.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 ∧
      ∃ selected : String, result.1[index]? = some selected ∧
        AesMixedSourceRun original (4+2*children.length) before
          (rest,some (.variable selected),before.2.2.1,
            Function.update before.2.2.2.1 owner (some selected),result.2,
            before.2.2.2.2.2++[input]) := by
  let pending := children.map CurrentWffTokenTask.expression++(.emit (.marker owner)::rest)
  let fetched : AesMixedSourceState N :=
    (pending,some .leftParen,before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  let opened : AesMixedSourceState N :=
    (pending,none,.leftParen::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  let delivered : AesMixedSourceState N :=
    (.emit (.marker owner)::rest,none,wires.reverse.map .variable++(.leftParen::before.2.2.1),
      before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  let closing : AesMixedSourceState N :=
    (rest,some (.marker owner),delivered.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : aesMixedSourceMicroStep original before = some fetched := by
    simp [aesMixedSourceMicroStep,held,tasks,currentWffTokenPlan,read,fetched,pending,List.append_assoc]
  have openStep : aesMixedSourceMicroStep original fetched = some opened := rfl
  have openingRun : AesMixedSourceRun original 2 before opened :=
    .step 1 before fetched opened fetch (.step 0 fetched opened opened openStep (.zero opened))
  have childRun : AesMixedSourceRun original (2*children.length) opened delivered := by
    simpa only [aesMixedSourceChildren,opened,delivered,pending] using
      aes_mixed_source_variable_children original before.2.2.2.1 children wires reads opened
        (.emit (.marker owner)::rest) rfl (by rfl)
  have markerFetch : aesMixedSourceMicroStep original delivered = some closing := rfl
  have markerRun : AesMixedSourceRun original 1 delivered closing :=
    .step 0 delivered closing closing markerFetch (.zero closing)
  have beforeClose := aes_mixed_source_run_append original (2+2*children.length) 1 before delivered closing
    (aes_mixed_source_run_append original 2 (2*children.length) before opened delivered openingRun childRun) markerRun
  have atClose := aes_mixed_source_run_available original (2+2*children.length+1) before closing
    beforeClose available invariant
  have block := aes_mixed_source_affine_microstep_full_block original closing owner index masks constants
    basis children wires before.2.2.1 rfl read rfl reads.length_eq.symm same basisWidth atClose.2.1 atClose.1
  dsimp only at block ⊢
  refine ⟨block.2.1,block.2.2.1,block.2.2.2.1,block.2.2.2.2.1,block.2.2.2.2.2.1,?_⟩
  have existsSelected : ∃ selected,
      (currentWffRegisteredCacheStep aesMixedCompilerRecipe
        (aesMixedCompilerEvent (.inr (masks,constants,basis,wires))) before.2.2.2.2.1).1[index]? = some selected := by
    have inBounds : index < (currentWffRegisteredCacheStep aesMixedCompilerRecipe
        (aesMixedCompilerEvent (.inr (masks,constants,basis,wires))) before.2.2.2.2.1).1.length := by
      rw [block.2.1]
      exact bound
    exact ⟨_,List.getElem?_eq_getElem inBounds⟩
  obtain ⟨selected,selection⟩ := existsSelected
  refine ⟨selected,selection,?_⟩
  have closeStep := block.1
  rw [selection] at closeStep
  have closeRun : AesMixedSourceRun original 1 closing
      (rest,some (.variable selected),before.2.2.1,
        Function.update before.2.2.2.1 owner (some selected),
        (currentWffRegisteredCacheStep aesMixedCompilerRecipe
          (aesMixedCompilerEvent (.inr (masks,constants,basis,wires))) before.2.2.2.2.1).2,
        before.2.2.2.2.2++[.inr (masks,constants,basis,wires)]) :=
    .step 0 closing _ _ closeStep (.zero _)
  have count : 2+2*children.length+1+1 = 4+2*children.length := by omega
  rw [← count]
  exact aes_mixed_source_run_append original (2+2*children.length+1) 1 before closing _ beforeClose closeRun

end CryptoQUBO
