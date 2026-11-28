module
public import CryptoQUBO.CurrentXorSearchIncidence
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

/-- Row-state projection: current arrays, maintained incidence, best arrays,
    unconstrained arrays. Cost/RNG/runtime realization is a separate bridge. -/
def CurrentXorSearchSemanticState (size : Nat) :=
  CurrentXorSearchRows size × (Nat → Finset (Fin size)) ×
    CurrentXorSearchRows size × CurrentXorSearchRows size

def currentXorSearchSemanticInit {size : Nat} (rows : CurrentXorSearchRows size) :
    CurrentXorSearchSemanticState size :=
  (rows,currentXorSearchIncidence rows,rows,rows)

def CurrentXorSearchSavedInvariant {size : Nat} (names : List String)
    (initial : CurrentXorSearchRows size) (width : Nat) (rows : CurrentXorSearchRows size) : Prop :=
  CurrentXorSearchBounds rows width ∧ (∀ index,(rows index).1≠0) ∧
    ∀ value,CurrentXorSearchTruth names rows value ↔ CurrentXorSearchTruth names initial value

def CurrentXorSearchSemanticValid {size : Nat} (names : List String)
    (initial : CurrentXorSearchRows size) (width : Nat)
    (state : CurrentXorSearchSemanticState size) : Prop :=
  state.2.1=currentXorSearchIncidence state.1 ∧
    CurrentXorSearchSavedInvariant names initial width state.1 ∧
    CurrentXorSearchSavedInvariant names initial width state.2.2.1 ∧
    CurrentXorSearchSavedInvariant names initial width state.2.2.2

theorem current_xor_search_semantic_init_valid {size : Nat} (names : List String)
    (rows : CurrentXorSearchRows size) (width : Nat) (bounded : CurrentXorSearchBounds rows width)
    (nonzero : ∀ index,(rows index).1≠0) :
    CurrentXorSearchSemanticValid names rows width (currentXorSearchSemanticInit rows) := by
  have saved : CurrentXorSearchSavedInvariant names rows width rows :=
    ⟨bounded,nonzero,fun _ => Iff.rfl⟩
  exact ⟨rfl,saved,saved,saved⟩

/-- Observed decision fields of one source iteration: target, sampled shared
    bit, selected source, accept, save-best, save-unconstrained. This does NOT
    implement the RNG, cost/proxy/tabu decisions or proposal-min scan. -/
def CurrentXorSearchIterationRead (size : Nat) := Fin size × Nat × Fin size × Bool × Bool × Bool

/-- Concrete row-state projection of an iteration. It checks the actual
    incidence read, explicit source exclusion and zero/maximum-weight rejection;
    then performs the exact SOURCE-bit toggles and BOTH conditional copies.
    Invalid observations stutter; actual-source observation realization is open. -/
def currentXorSearchObservedIteration {size : Nat} (maximumWeight : Nat)
    (read : CurrentXorSearchIterationRead size) (state : CurrentXorSearchSemanticState size) :
    CurrentXorSearchSemanticState size :=
  let target := read.1
  let bit := read.2.1
  let source := read.2.2.1
  if (state.1 target).1.testBit bit=true ∧ source∈state.2.1 bit ∧ source≠target then
    if (state.1 target).1 ^^^ (state.1 source).1=0 ∨
        currentXorMaskSourceWeight ((state.1 target).1 ^^^ (state.1 source).1)>maximumWeight then state
    else if read.2.2.2.1 then
      let after := currentXorSearchRowWrite state.1 target source
      (after,
        currentXorSearchIncidenceWrite (currentXorSourceBitLoop (state.1 source).1) target state.2.1,
        if read.2.2.2.2.1 then after else state.2.2.1,
        if read.2.2.2.2.2 then after else state.2.2.2)
    else state
  else state

theorem current_xor_search_observed_iteration_valid {size : Nat} (names : List String)
    (distinct : names.Nodup) (initial : CurrentXorSearchRows size) (width maximumWeight : Nat)
    (read : CurrentXorSearchIterationRead size) (state : CurrentXorSearchSemanticState size)
    (valid : CurrentXorSearchSemanticValid names initial width state) :
    CurrentXorSearchSemanticValid names initial width
      (currentXorSearchObservedIteration maximumWeight read state) := by
  rcases read with ⟨target,bit,source,accept,saveBest,saveUnconstrained⟩
  unfold currentXorSearchObservedIteration
  dsimp only
  split
  · rename_i sampled
    split
    · exact valid
    · rename_i rejected
      by_cases accepted : accept=true
      · rw [ite_eq_left accepted]
        rcases valid with ⟨incidence,current,best,unconstrained⟩
        have kept : (state.1 target).1 ^^^ (state.1 source).1≠0 :=
          fun zero => rejected (Or.inl zero)
        have next : CurrentXorSearchSavedInvariant names initial width
            (currentXorSearchRowWrite state.1 target source) := by
          refine ⟨current_xor_search_row_write_bounds _ _ _ width current.1,
            current_xor_search_row_write_nonzero _ _ _ current.2.1 kept,?_⟩
          intro value
          exact (current_xor_search_row_write_truth names distinct state.1 _ _ sampled.2.2 value).trans
            (current.2.2 value)
        have copy (flag : Bool) (old : CurrentXorSearchRows size)
            (good : CurrentXorSearchSavedInvariant names initial width old) :
            CurrentXorSearchSavedInvariant names initial width
              (if flag then currentXorSearchRowWrite state.1 target source else old) := by
          cases flag
          · exact good
          · exact next
        refine ⟨?_,next,copy _ _ best,copy _ _ unconstrained⟩
        rw [incidence]
        exact current_xor_search_incidence_row_write _ _ _
      · rw [ite_eq_right accepted]
        exact valid
  · exact valid

/-- None records empty-proposal/rejected iterations. Each Some records a
    selected source's observed decision fields; list length is the finite
    observed iteration count, not a replacement seed algorithm. -/
def currentXorSearchSemanticRun {size : Nat} (maximumWeight : Nat) :
    List (Option (CurrentXorSearchIterationRead size)) → CurrentXorSearchSemanticState size →
      CurrentXorSearchSemanticState size
  | [],state => state
  | none::rest,state => currentXorSearchSemanticRun maximumWeight rest state
  | some read::rest,state => currentXorSearchSemanticRun maximumWeight rest
      (currentXorSearchObservedIteration maximumWeight read state)

theorem current_xor_search_semantic_run_valid {size : Nat} (names : List String)
    (distinct : names.Nodup) (initial : CurrentXorSearchRows size) (width maximumWeight : Nat)
    (reads : List (Option (CurrentXorSearchIterationRead size)))
    (state : CurrentXorSearchSemanticState size)
    (valid : CurrentXorSearchSemanticValid names initial width state) :
    CurrentXorSearchSemanticValid names initial width
      (currentXorSearchSemanticRun maximumWeight reads state) := by
  induction reads generalizing state with
  | nil => exact valid
  | cons read rest ih =>
    cases read with
    | none => exact ih state valid
    | some read =>
      exact ih _ (current_xor_search_observed_iteration_valid names distinct initial width
        maximumWeight read state valid)

/-- ENTIRE finite projected row-state run: current and BOTH saved arrays retain
    original solution space, fixed indexing, nonzero masks and initial wire
    bounds, while actual incidence mutations equal the final current table. -/
theorem current_xor_search_semantic_run_complete {size : Nat} (names : List String)
    (distinct : names.Nodup) (initial : CurrentXorSearchRows size) (width maximumWeight : Nat)
    (bounded : CurrentXorSearchBounds initial width) (nonzero : ∀ index,(initial index).1≠0)
    (reads : List (Option (CurrentXorSearchIterationRead size))) :
    let result := currentXorSearchSemanticRun maximumWeight reads (currentXorSearchSemanticInit initial)
    result.2.1=currentXorSearchIncidence result.1 ∧
      CurrentXorSearchSavedInvariant names initial width result.1 ∧
      CurrentXorSearchSavedInvariant names initial width result.2.2.1 ∧
      CurrentXorSearchSavedInvariant names initial width result.2.2.2 := by
  exact current_xor_search_semantic_run_valid names distinct initial width maximumWeight reads _
    (current_xor_search_semantic_init_valid names initial width bounded nonzero)

end CryptoQUBO
