module
public import CryptoQUBO.AesMixColumnsAffineFreeze
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def aesAffinePythonNotTag : AesAffinePythonValue → Bool
  | .integer n => decide (n = 0)
  | .boolean b => !b
  | _ => false

def aesAffinePythonIterable : AesAffinePythonValue → Option (List AesAffinePythonValue)
  | .list _ children => some children
  | .tuple children => some children
  | .text text => some (text.toList.map (fun c => .text (String.singleton c)))
  | _ => none

/-- Flip bit, new stack prefix, optional atomic key. The stack head is Python's
last pending element: extend(left,right) therefore pushes right before left. -/
def aesAffinePythonChildrenPlan (term : AesAffinePythonValue)
    (children : List AesAffinePythonValue) : Option (Bool × List AesAffinePythonValue × Option AesAffineFrozenKey) :=
  let atomic := some (false, [], some (aesAffinePythonFreeze term))
  match children with
  | [tag, child] => if aesAffinePythonNotTag tag then some (true, [child], none) else atomic
  | [left, .integer opcode, right] =>
    if opcode = 16 ∨ opcode = 15 then some (decide (opcode = 15), [right, left], none) else atomic
  | [.integer tag, _, _, args] =>
    if tag = 21 ∨ tag = 22 then do
      let pending ← aesAffinePythonIterable args
      some (decide (tag = 22), pending.reverse, none)
    else atomic
  | _ => atomic

def aesAffinePythonPendingPlan (term : AesAffinePythonValue) :
    Option (Bool × List AesAffinePythonValue × Option AesAffineFrozenKey) :=
  match term with
  | .boolean b => some (b, [], none)
  | .text _ => some (false, [], some (aesAffinePythonFreeze term))
  | .list _ children => aesAffinePythonChildrenPlan term children
  | .tuple children => aesAffinePythonChildrenPlan term children
  | .integer _ => none
  | .none => none

/-- A character has weight one; a string iterable has enough weight for all
its characters. Container overhead pays for every pop/expansion. -/
def aesAffinePythonWork (term : AesAffinePythonValue) : Nat :=
  match term with
  | .text text => max 1 text.length
  | .list _ children => 1 + (children.attach.map (fun child => aesAffinePythonWork child.val)).sum
  | .tuple children => 1 + (children.attach.map (fun child => aesAffinePythonWork child.val)).sum
  | _ => 1
termination_by sizeOf term
decreasing_by all_goals simp_wf; have h := List.sizeOf_lt_of_mem child.property; omega

theorem aes_affine_work_container (children : List AesAffinePythonValue) (identity : Nat) :
    aesAffinePythonWork (.list identity children) = 1 + (children.map aesAffinePythonWork).sum ∧
    aesAffinePythonWork (.tuple children) = 1 + (children.map aesAffinePythonWork).sum := by
  simp [aesAffinePythonWork]

theorem aes_affine_work_positive (term : AesAffinePythonValue) : 0 < aesAffinePythonWork term := by
  cases term <;> simp [aesAffinePythonWork]

theorem aes_affine_iterable_work (term : AesAffinePythonValue) (children : List AesAffinePythonValue)
    (iterable : aesAffinePythonIterable term = some children) :
    (children.map aesAffinePythonWork).sum ≤ aesAffinePythonWork term := by
  cases term with
  | boolean b => simp [aesAffinePythonIterable] at iterable
  | integer n => simp [aesAffinePythonIterable] at iterable
  | none => simp [aesAffinePythonIterable] at iterable
  | list identity values =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    rw [(aes_affine_work_container values identity).1]
    omega
  | tuple values =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    rw [(aes_affine_work_container values 0).2]
    omega
  | text text =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    simp [List.map_map, Function.comp_def, aesAffinePythonWork, String.length]

theorem aes_affine_children_plan_work (term : AesAffinePythonValue)
    (children pushed : List AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (plan : aesAffinePythonChildrenPlan term children = some (flip, pushed, key)) :
    (pushed.map aesAffinePythonWork).sum < 1 + (children.map aesAffinePythonWork).sum := by
  unfold aesAffinePythonChildrenPlan at plan
  split at plan
  · split at plan
    · cases plan
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
      omega
    · cases plan
      simp
  · split at plan
    · cases plan
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
      omega
    · cases plan
      simp
  · split at plan
    · rename_i tag ignoredFirst ignoredSecond args tagCase
      cases he : aesAffinePythonIterable args with
      | none => simp [he] at plan
      | some values =>
        simp only [he] at plan
        rcases plan with ⟨rfl, rfl, rfl⟩
        have smaller := aes_affine_iterable_work args values he
        simp only [List.map_reverse, List.sum_reverse, List.map_cons, List.map_nil,
          List.sum_cons, List.sum_nil]
        omega
    · cases plan
      simp
  · cases plan
    simp

theorem aes_affine_pending_plan_work (term : AesAffinePythonValue)
    (flip : Bool) (pushed : List AesAffinePythonValue) (key : Option AesAffineFrozenKey)
    (plan : aesAffinePythonPendingPlan term = some (flip, pushed, key)) :
    (pushed.map aesAffinePythonWork).sum < aesAffinePythonWork term := by
  cases term with
  | boolean b => cases plan; simp [aesAffinePythonWork]
  | text text => cases plan; simp [aesAffinePythonWork]
  | integer n => simp [aesAffinePythonPendingPlan] at plan
  | none => simp [aesAffinePythonPendingPlan] at plan
  | list identity children =>
    rw [(aes_affine_work_container children identity).1]
    exact aes_affine_children_plan_work _ _ _ _ _ plan
  | tuple children =>
    rw [(aes_affine_work_container children 0).2]
    exact aes_affine_children_plan_work _ _ _ _ _ plan

def aesAffinePendingWork (pending : List AesAffinePythonValue) : Nat :=
  (pending.map aesAffinePythonWork).sum

theorem aes_affine_stack_work (term : AesAffinePythonValue) (rest pushed : List AesAffinePythonValue)
    (flip : Bool) (key : Option AesAffineFrozenKey)
    (plan : aesAffinePythonPendingPlan term = some (flip, pushed, key)) :
    aesAffinePendingWork (pushed ++ rest) < aesAffinePendingWork (term :: rest) := by
  have smaller := aes_affine_pending_plan_work term flip pushed key plan
  simp only [aesAffinePendingWork, List.map_append, List.sum_append, List.map_cons, List.sum_cons]
  omega

def aesAffineFrozenToggle [DecidableEq AesAffineFrozenKey]
    (support : Finset AesAffineFrozenKey) (key : AesAffineFrozenKey) : Finset AesAffineFrozenKey :=
  if key ∈ support then support.erase key else insert key support

def aesAffineFrozenParity (support : Finset AesAffineFrozenKey)
    (value : AesAffineFrozenKey → Bool) : Bool :=
  @Finset.fold AesAffineFrozenKey Bool Bool.xor currentXorCommutative currentXorAssociative false value support

theorem aes_affine_frozen_toggle_parity [DecidableEq AesAffineFrozenKey]
    (support : Finset AesAffineFrozenKey) (key : AesAffineFrozenKey)
    (value : AesAffineFrozenKey → Bool) :
    aesAffineFrozenParity (aesAffineFrozenToggle support key) value =
      Bool.xor (value key) (aesAffineFrozenParity support value) := by
  have := currentXorCommutative
  have := currentXorAssociative
  by_cases member : key ∈ support
  · have split : aesAffineFrozenParity support value =
        Bool.xor (value key) (aesAffineFrozenParity (support.erase key) value) := by
      conv_lhs => rw [← Finset.insert_erase member]
      exact Finset.fold_insert (op := Bool.xor) (Finset.notMem_erase key support)
    rw [aesAffineFrozenToggle, ite_eq_left member, split]
    cases value key <;> cases aesAffineFrozenParity (support.erase key) value <;> rfl
  · simp only [aesAffineFrozenToggle, ite_eq_right member, aesAffineFrozenParity,
      Finset.fold_insert member]

def aesAffineAtomsSetDefault [DecidableEq AesAffineFrozenKey]
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (key : AesAffineFrozenKey) (term : AesAffinePythonValue) :
    List (AesAffineFrozenKey × AesAffinePythonValue) :=
  if atoms.any (fun entry => decide (entry.1 = key)) then atoms else atoms ++ [(key, term)]

theorem aes_affine_atoms_setdefault_existing [DecidableEq AesAffineFrozenKey]
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (key : AesAffineFrozenKey) (term : AesAffinePythonValue)
    (present : ∃ entry ∈ atoms, entry.1 = key) : aesAffineAtomsSetDefault atoms key term = atoms := by
  have found : atoms.any (fun entry => decide (entry.1 = key)) = true := by
    simpa only [List.any_eq_true, decide_eq_true_eq] using present
  simp only [aesAffineAtomsSetDefault, found, ite_true]

theorem aes_affine_atoms_setdefault_new [DecidableEq AesAffineFrozenKey]
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (key : AesAffineFrozenKey) (term : AesAffinePythonValue)
    (absent : ∀ entry ∈ atoms, entry.1 ≠ key) :
    aesAffineAtomsSetDefault atoms key term = atoms ++ [(key, term)] := by
  have missing : atoms.any (fun entry => decide (entry.1 = key)) = false := by
    apply List.any_eq_false.mpr
    intro entry member
    simp [absent entry member]
  simp only [aesAffineAtomsSetDefault, missing, Bool.false_eq_true, ite_false]

def AesAffinePendingState :=
  (Finset AesAffineFrozenKey × Bool) × List (AesAffineFrozenKey × AesAffinePythonValue)

def aesAffinePendingStep [DecidableEq AesAffineFrozenKey] (term : AesAffinePythonValue)
    (flip : Bool) (key : Option AesAffineFrozenKey) (state : AesAffinePendingState) : AesAffinePendingState :=
  match key with
  | none => ((state.1.1, Bool.xor state.1.2 flip), state.2)
  | some key => ((aesAffineFrozenToggle state.1.1 key, Bool.xor state.1.2 flip),
      if key ∈ state.1.1 then state.2 else aesAffineAtomsSetDefault state.2 key term)

def aesAffineStateValue (state : AesAffinePendingState) (value : AesAffineFrozenKey → Bool) : Bool :=
  Bool.xor state.1.2 (aesAffineFrozenParity state.1.1 value)

def aesAffinePlanValue (flip : Bool) (key : Option AesAffineFrozenKey)
    (value : AesAffineFrozenKey → Bool) : Bool :=
  Bool.xor flip ((key.map value).getD false)

theorem aes_affine_pending_step_value [DecidableEq AesAffineFrozenKey]
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (value : AesAffineFrozenKey → Bool) :
    aesAffineStateValue (aesAffinePendingStep term flip key state) value =
      Bool.xor (aesAffineStateValue state value) (aesAffinePlanValue flip key value) := by
  cases key with
  | none =>
    simp only [aesAffinePendingStep, aesAffineStateValue, aesAffinePlanValue,
      Option.map_none, Option.getD_none, Bool.xor_false]
    cases state.1.2 <;> cases flip <;> cases aesAffineFrozenParity state.1.1 value <;> rfl
  | some key =>
    simp only [aesAffinePendingStep, aesAffineStateValue, aesAffinePlanValue,
      Option.map_some, Option.getD_some, aes_affine_frozen_toggle_parity]
    cases state.1.2 <;> cases flip <;> cases value key <;>
      cases aesAffineFrozenParity state.1.1 value <;> rfl

/-- Total finite source loop; unsupported inputs retain failure. No fuel or
termination provider is supplied. Dictionary values are projected only where
the source itself returns set(support); the ordered atoms dictionary is kept. -/
def aesAffinePythonPendingRun [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (state : AesAffinePendingState) : Option AesAffinePendingState :=
  match pending with
  | [] => some state
  | term :: rest =>
    match _plan : aesAffinePythonPendingPlan term with
    | none => none
    | some (flip, pushed, key) =>
      aesAffinePythonPendingRun (pushed ++ rest) (aesAffinePendingStep term flip key state)
termination_by aesAffinePendingWork pending
decreasing_by exact aes_affine_stack_work term rest pushed flip key _plan

/-- Uncancelled stack denotation. Each frozen atom is interpreted by the same
valuation, including any equal keys; no injectivity premise is used. -/
def aesAffinePythonPendingValue (value : AesAffineFrozenKey → Bool)
    (pending : List AesAffinePythonValue) : Option Bool :=
  match pending with
  | [] => some false
  | term :: rest =>
    match _plan : aesAffinePythonPendingPlan term with
    | none => none
    | some (flip, pushed, key) =>
      (aesAffinePythonPendingValue value (pushed ++ rest)).map
        (fun tail => Bool.xor (aesAffinePlanValue flip key value) tail)
termination_by aesAffinePendingWork pending
decreasing_by exact aes_affine_stack_work term rest pushed flip key _plan

theorem aes_affine_pending_run_value [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (state : AesAffinePendingState)
    (value : AesAffineFrozenKey → Bool) :
    (aesAffinePythonPendingRun pending state).map (fun final => aesAffineStateValue final value) =
      (aesAffinePythonPendingValue value pending).map
        (fun result => Bool.xor (aesAffineStateValue state value) result) := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ state,
      (aesAffinePythonPendingRun pending state).map (fun final => aesAffineStateValue final value) =
        (aesAffinePythonPendingValue value pending).map
          (fun result => Bool.xor (aesAffineStateValue state value) result) by
    exact all _ pending rfl state
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured state
    cases pending with
    | nil => simp [aesAffinePythonPendingRun, aesAffinePythonPendingValue]
    | cons term rest =>
      cases plan : aesAffinePythonPendingPlan term with
      | none =>
        rw [aesAffinePythonPendingRun, aesAffinePythonPendingValue]
        split <;> rename_i reduced
        · rfl
        · have wrong := plan.symm.trans reduced
          cases wrong
      | some action =>
        rcases action with ⟨flip, pushed, key⟩
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_stack_work term rest pushed flip key plan
        have next := ih _ smaller (pushed ++ rest) rfl (aesAffinePendingStep term flip key state)
        rw [aesAffinePythonPendingRun, aesAffinePythonPendingValue]
        split <;> rename_i reduced
        · rfl
        · have same := Option.some.inj (reduced.symm.trans plan)
          cases same
          rw [next]
          simp only [Option.map_map, Function.comp_def, aes_affine_pending_step_value]
          congr 1
          funext result
          exact Bool.xor_assoc _ _ _

/-- Appending a fresh key preserves every old representative and dictionary
insertion order; an existing key changes neither. -/
theorem aes_affine_atoms_setdefault_invariant [DecidableEq AesAffineFrozenKey]
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (key : AesAffineFrozenKey) (term : AesAffinePythonValue)
    (unique : (atoms.map Prod.fst).Nodup) :
    atoms <+: aesAffineAtomsSetDefault atoms key term ∧
      ((aesAffineAtomsSetDefault atoms key term).map Prod.fst).Nodup := by
  unfold aesAffineAtomsSetDefault
  split
  · exact ⟨List.prefix_rfl, unique⟩
  · rename_i missing
    refine ⟨List.prefix_append _ _, ?_⟩
    simp only [List.map_append, List.map_cons, List.map_nil, List.nodup_append,
      List.nodup_cons, List.not_mem_nil, List.nodup_nil, and_true]
    refine ⟨unique, by trivial, ?_⟩
    intro old member new singleton
    have same : new = key := by simpa only [List.mem_singleton] using singleton
    subst new
    intro equal
    rcases List.mem_map.mp member with ⟨entry, present, atKey⟩
    apply missing
    apply List.any_eq_true.mpr
    exact ⟨entry, present, by simp only [atKey, equal, decide_true]⟩

theorem aes_affine_pending_step_atoms [DecidableEq AesAffineFrozenKey]
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (unique : (state.2.map Prod.fst).Nodup) :
    state.2 <+: (aesAffinePendingStep term flip key state).2 ∧
      ((aesAffinePendingStep term flip key state).2.map Prod.fst).Nodup := by
  cases key with
  | none => exact ⟨List.prefix_rfl, unique⟩
  | some key =>
    simp only [aesAffinePendingStep]
    split
    · exact ⟨List.prefix_rfl, unique⟩
    · exact aes_affine_atoms_setdefault_invariant state.2 key term unique

/-- Successful execution preserves every initial representative in place and
adds at most one representative of each frozen key, even after cancellation. -/
theorem aes_affine_pending_run_atoms [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (finished : aesAffinePythonPendingRun pending initial = some final) :
    initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (initial.2.map Prod.fst).Nodup →
      aesAffinePythonPendingRun pending initial = some final →
      initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup by
    exact all _ pending rfl initial final unique finished
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final unique finished
    cases pending with
    | nil =>
      rw [aesAffinePythonPendingRun] at finished
      cases finished
      exact ⟨List.prefix_rfl, unique⟩
    | cons term rest =>
      rw [aesAffinePythonPendingRun] at finished
      split at finished
      · cases finished
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_stack_work term rest pushed flip key plan
        have step := aes_affine_pending_step_atoms term flip key initial unique
        have next := ih _ smaller (pushed ++ rest) rfl _ final step.2 finished
        exact ⟨step.1.trans next.1, next.2⟩

end CryptoQUBO
