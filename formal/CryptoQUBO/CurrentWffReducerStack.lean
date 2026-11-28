module
public import CryptoQUBO.CurrentNormalFormsSource
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive CurrentWffGate where
  | conjunction : CurrentWffGate
  | disjunction : CurrentWffGate
  | parity : CurrentWffGate
  deriving DecidableEq

inductive CurrentWffBinary where
  | conjunction : CurrentWffBinary
  | nor : CurrentWffBinary
  | nimply : CurrentWffBinary
  | cnimply : CurrentWffBinary
  | disjunction : CurrentWffBinary
  | nand : CurrentWffBinary
  | imply : CurrentWffBinary
  | cimply : CurrentWffBinary
  | parity : CurrentWffBinary
  | xnor : CurrentWffBinary
  deriving DecidableEq

inductive CurrentWffTree where
  | atom : Nat → CurrentWffTree
  | constant : Bool → CurrentWffTree
  | negate : CurrentWffTree → CurrentWffTree
  | binary : CurrentWffBinary → CurrentWffTree → CurrentWffTree → CurrentWffTree
  deriving DecidableEq

def currentWffCombine : CurrentWffGate → Bool → Bool → Bool
  | .conjunction, a, b => a && b
  | .disjunction, a, b => a || b
  | .parity, a, b => xor a b

def currentWffUnit : CurrentWffGate → Bool
  | .conjunction => true
  | _ => false

def currentWffBinaryValue : CurrentWffBinary → Bool → Bool → Bool
  | .conjunction, a, b => a && b
  | .nor, a, b => !(a || b)
  | .nimply, a, b => a && !b
  | .cnimply, a, b => !a && b
  | .disjunction, a, b => a || b
  | .nand, a, b => !(a && b)
  | .imply, a, b => !a || b
  | .cimply, a, b => a || !b
  | .parity, a, b => xor a b
  | .xnor, a, b => !(xor a b)

def currentWffTreeValue (assignment : Nat → Bool) : CurrentWffTree → Bool
  | .atom n => assignment n
  | .constant b => b
  | .negate child => !(currentWffTreeValue assignment child)
  | .binary tag a b => currentWffBinaryValue tag
      (currentWffTreeValue assignment a) (currentWffTreeValue assignment b)

-- Exact source not_: constants, double negation, and all ten dual binary tags.
def currentWffNegate : CurrentWffTree → CurrentWffTree
  | .constant b => .constant (!b)
  | .negate e => e
  | .binary tag a b => .binary (match tag with
      | .conjunction => .nand | .nand => .conjunction
      | .disjunction => .nor | .nor => .disjunction
      | .imply => .nimply | .nimply => .imply
      | .cimply => .cnimply | .cnimply => .cimply
      | .parity => .xnor | .xnor => .parity) a b
  | e => .negate e

theorem current_wff_negate_value (assignment : Nat → Bool) (e : CurrentWffTree) :
    currentWffTreeValue assignment (currentWffNegate e) =
      !(currentWffTreeValue assignment e) := by
  cases e with
  | constant b => rfl
  | atom n => rfl
  | negate child => simp [currentWffNegate,currentWffTreeValue]
  | binary tag a b =>
    cases tag <;> cases ha : currentWffTreeValue assignment a <;>
      cases hb : currentWffTreeValue assignment b <;>
      simp [currentWffNegate,currentWffTreeValue,currentWffBinaryValue,ha,hb]

def currentWffStackValue (g : CurrentWffGate) (assignment : Nat → Bool)
    (xs : List CurrentWffTree) : Bool :=
  xs.foldr (fun x rest => currentWffCombine g (currentWffTreeValue assignment x) rest)
    (currentWffUnit g)

-- The order is the order popped by Python after right then left are pushed.
-- XNOR pushes True last, so True is popped before its left and right children.
def currentWffExpand (g : CurrentWffGate) : CurrentWffTree → Option (List CurrentWffTree)
  | .binary tag a b => match g, tag with
    | .conjunction, .conjunction => some [a,b]
    | .conjunction, .nor => some [currentWffNegate a,currentWffNegate b]
    | .conjunction, .nimply => some [a,currentWffNegate b]
    | .conjunction, .cnimply => some [currentWffNegate a,b]
    | .disjunction, .disjunction => some [a,b]
    | .disjunction, .nand => some [currentWffNegate a,currentWffNegate b]
    | .disjunction, .imply => some [currentWffNegate a,b]
    | .disjunction, .cimply => some [a,currentWffNegate b]
    | .parity, .parity => some [a,b]
    | .parity, .xnor => some [.constant true,a,b]
    | _, _ => none
  | _ => none

theorem current_wff_combine_assoc (g : CurrentWffGate) (a b c : Bool) :
    currentWffCombine g (currentWffCombine g a b) c =
      currentWffCombine g a (currentWffCombine g b c) := by
  cases g <;> cases a <;> cases b <;> cases c <;> rfl

theorem current_wff_combine_comm (g : CurrentWffGate) (a b : Bool) :
    currentWffCombine g a b = currentWffCombine g b a := by
  cases g <;> cases a <;> cases b <;> rfl

theorem current_wff_combine_unit (g : CurrentWffGate) (a : Bool) :
    currentWffCombine g a (currentWffUnit g) = a := by
  cases g <;> cases a <;> rfl

theorem current_wff_stack_append (g : CurrentWffGate) (assignment : Nat → Bool)
    (xs ys : List CurrentWffTree) :
    currentWffStackValue g assignment (xs ++ ys) =
      currentWffCombine g (currentWffStackValue g assignment xs)
        (currentWffStackValue g assignment ys) := by
  induction xs with
  | nil => cases g <;> simp [currentWffStackValue,currentWffUnit,currentWffCombine]
  | cons x xs ih =>
    simp only [List.cons_append,currentWffStackValue,List.foldr_cons] at ih ⊢
    rw [ih,current_wff_combine_assoc]

theorem current_wff_expand_value (g : CurrentWffGate) (assignment : Nat → Bool)
    (e : CurrentWffTree) (children : List CurrentWffTree)
    (h : currentWffExpand g e = some children) :
    currentWffStackValue g assignment children = currentWffTreeValue assignment e := by
  cases e with
  | atom _ => simp [currentWffExpand] at h
  | constant _ => simp [currentWffExpand] at h
  | negate _ => simp [currentWffExpand] at h
  | binary tag a b =>
    cases g <;> cases tag <;> simp only [currentWffExpand,Option.some.injEq] at h <;>
      try contradiction
    all_goals subst children
    all_goals cases ha : currentWffTreeValue assignment a <;>
      cases hb : currentWffTreeValue assignment b <;>
      simp only [currentWffStackValue,List.foldr_cons,List.foldr_nil,
        current_wff_negate_value,currentWffTreeValue,currentWffBinaryValue,ha,hb,
        currentWffUnit,currentWffCombine] <;> rfl

-- Membership suffices for AND/OR idempotency. It cannot justify parity cancellation.
theorem current_wff_idempotent_seen (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (e : CurrentWffTree) (seen : List CurrentWffTree)
    (he : e ∈ seen) :
    currentWffCombine g (currentWffTreeValue assignment e)
      (currentWffStackValue g assignment seen) = currentWffStackValue g assignment seen := by
  induction seen with
  | nil => simp at he
  | cons x xs ih =>
    rcases List.mem_cons.mp he with rfl | he
    · cases g <;> simp_all [currentWffStackValue,currentWffCombine]
    · have hi := ih he
      cases hs : currentWffStackValue g assignment xs <;>
        cases g <;> cases hv : currentWffTreeValue assignment e <;>
        cases hx : currentWffTreeValue assignment x <;>
        simp_all [currentWffStackValue,currentWffCombine]

-- The pending list is first; the accumulated operands are second.
def CurrentWffStackState := List CurrentWffTree × List CurrentWffTree

def currentWffStateValue (g : CurrentWffGate) (assignment : Nat → Bool)
    (s : CurrentWffStackState) : Bool :=
  currentWffCombine g (currentWffStackValue g assignment s.1)
    (currentWffStackValue g assignment s.2)

-- This is the AND/OR loop relation, including the corrected append-if-absent branch.
-- Early complements and the identity-keyed parity dictionary are separate obligations.
inductive CurrentWffIdempotentStep (g : CurrentWffGate) :
    CurrentWffStackState → CurrentWffStackState → Prop where
  | expand : (e : CurrentWffTree) → (tail seen children : List CurrentWffTree) →
      currentWffExpand g e = some children →
      CurrentWffIdempotentStep g ⟨e::tail,seen⟩ ⟨children++tail,seen⟩
  | repeated : (e : CurrentWffTree) → (tail seen : List CurrentWffTree) →
      e ∈ seen → CurrentWffIdempotentStep g ⟨e::tail,seen⟩ ⟨tail,seen⟩
  | neutral : (tail seen : List CurrentWffTree) →
      CurrentWffIdempotentStep g ⟨.constant (currentWffUnit g)::tail,seen⟩ ⟨tail,seen⟩
  | fresh : (e : CurrentWffTree) → (tail seen : List CurrentWffTree) →
      e ∉ seen → CurrentWffIdempotentStep g ⟨e::tail,seen⟩ ⟨tail,seen++[e]⟩

theorem current_wff_idempotent_step_preserves (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (s t : CurrentWffStackState)
    (h : CurrentWffIdempotentStep g s t) :
    currentWffStateValue g assignment s = currentWffStateValue g assignment t := by
  have swap (a b c : Bool) : currentWffCombine g a (currentWffCombine g b c) =
      currentWffCombine g b (currentWffCombine g a c) := by
    cases g <;> cases a <;> cases b <;> cases c <;> rfl
  cases h with
  | expand e tail seen children he =>
    change currentWffCombine g
      (currentWffCombine g (currentWffTreeValue assignment e)
        (currentWffStackValue g assignment tail)) (currentWffStackValue g assignment seen) =
      currentWffCombine g (currentWffStackValue g assignment (children++tail))
        (currentWffStackValue g assignment seen)
    rw [current_wff_stack_append,current_wff_expand_value g assignment e children he]
  | repeated e tail seen he =>
    change currentWffCombine g
      (currentWffCombine g (currentWffTreeValue assignment e)
        (currentWffStackValue g assignment tail)) (currentWffStackValue g assignment seen) =
      currentWffCombine g (currentWffStackValue g assignment tail)
        (currentWffStackValue g assignment seen)
    rw [current_wff_combine_assoc,swap,
      current_wff_idempotent_seen g hg assignment e seen he]
  | neutral tail seen =>
    change currentWffCombine g
      (currentWffCombine g (currentWffUnit g) (currentWffStackValue g assignment tail))
      (currentWffStackValue g assignment seen) = _
    cases g <;> simp [currentWffStateValue,currentWffUnit,currentWffCombine]
  | fresh e tail seen _ =>
    change currentWffCombine g
      (currentWffCombine g (currentWffTreeValue assignment e)
        (currentWffStackValue g assignment tail)) (currentWffStackValue g assignment seen) =
      currentWffCombine g (currentWffStackValue g assignment tail)
        (currentWffStackValue g assignment (seen++[e]))
    rw [current_wff_stack_append]
    have singleton : currentWffStackValue g assignment [e] = currentWffTreeValue assignment e :=
      current_wff_combine_unit g _
    rw [singleton,current_wff_combine_assoc,swap,
      current_wff_combine_comm g (currentWffTreeValue assignment e)]

inductive CurrentWffIdempotentRun (g : CurrentWffGate) :
    CurrentWffStackState → CurrentWffStackState → Prop where
  | refl : (s : CurrentWffStackState) → CurrentWffIdempotentRun g s s
  | cons : {s t u : CurrentWffStackState} → CurrentWffIdempotentStep g s t →
      CurrentWffIdempotentRun g t u → CurrentWffIdempotentRun g s u

theorem current_wff_idempotent_run_preserves (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (s t : CurrentWffStackState)
    (h : CurrentWffIdempotentRun g s t) :
    currentWffStateValue g assignment s = currentWffStateValue g assignment t := by
  induction h with
  | refl => rfl
  | cons step _ ih => exact (current_wff_idempotent_step_preserves g hg assignment _ _ step).trans ih

-- This is the source early-return guard: an expression and its actual not_ image
-- both occur in the accumulator. Arbitrary pending work cannot change the result.
theorem current_wff_complement_early_return (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (e : CurrentWffTree) (pending seen : List CurrentWffTree)
    (he : e ∈ seen) (hn : currentWffNegate e ∈ seen) :
    currentWffStateValue g assignment ⟨pending,seen⟩ =
      (match g with | .conjunction => false | .disjunction => true | .parity => false) := by
  have ha := current_wff_idempotent_seen g hg assignment e seen he
  have hb := current_wff_idempotent_seen g hg assignment (currentWffNegate e) seen hn
  rw [current_wff_negate_value] at hb
  cases hv : currentWffTreeValue assignment e <;>
    cases hs : currentWffStackValue g assignment seen <;>
    cases hp : currentWffStackValue g assignment pending <;> cases g <;>
    simp_all [currentWffStateValue,currentWffCombine]

-- The v2 constant annihilator branch is valid before visiting the rest of S.
theorem current_wff_constant_early_return (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (tail seen : List CurrentWffTree) :
    currentWffStateValue g assignment
      ⟨.constant (!(currentWffUnit g))::tail,seen⟩ = !(currentWffUnit g) := by
  cases g <;> simp_all [currentWffStateValue,currentWffStackValue,currentWffTreeValue,
    currentWffUnit,currentWffCombine]

-- The actual len(inputs)==0 v2 branch uses the identity of the selected gate.
theorem current_wff_empty_accumulator (g : CurrentWffGate) (assignment : Nat → Bool) :
    currentWffStackValue g assignment [] = (g == .conjunction) := by
  cases g <;> rfl

-- No depth, width, or trace-length bound: every finite completed loop trace has
-- the original value. Termination and Python object representation remain bridges.
theorem current_wff_completed_idempotent_run (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (input : CurrentWffTree) (seen : List CurrentWffTree)
    (run : CurrentWffIdempotentRun g ⟨[input],[]⟩ ⟨[],seen⟩) :
    currentWffTreeValue assignment input = currentWffStackValue g assignment seen := by
  have h := current_wff_idempotent_run_preserves g hg assignment _ _ run
  cases g <;> simpa [currentWffStateValue,currentWffStackValue,currentWffUnit,
    currentWffCombine] using h

-- Binary nodes pay for both possible normalized child negations. Thus even NOR
-- flattening strictly decreases pending work, without a fuel or depth parameter.
def currentWffTreeWeight : CurrentWffTree → Nat
  | .atom _ => 1
  | .constant _ => 1
  | .negate e => currentWffTreeWeight e + 1
  | .binary _ a b => currentWffTreeWeight a + currentWffTreeWeight b + 3

def currentWffPendingWeight (xs : List CurrentWffTree) : Nat :=
  (xs.map currentWffTreeWeight).sum

theorem current_wff_tree_weight_positive (e : CurrentWffTree) :
    0 < currentWffTreeWeight e := by
  cases e <;> simp [currentWffTreeWeight] <;> omega

theorem current_wff_negate_weight (e : CurrentWffTree) :
    currentWffTreeWeight (currentWffNegate e) ≤ currentWffTreeWeight e + 1 := by
  cases e with
  | binary tag a b => cases tag <;> simp [currentWffNegate,currentWffTreeWeight]
  | _ => simp [currentWffNegate,currentWffTreeWeight] <;> omega

theorem current_wff_expand_weight (g : CurrentWffGate) (e : CurrentWffTree)
    (children : List CurrentWffTree) (h : currentWffExpand g e = some children) :
    currentWffPendingWeight children < currentWffTreeWeight e := by
  cases e with
  | atom _ => simp [currentWffExpand] at h
  | constant _ => simp [currentWffExpand] at h
  | negate _ => simp [currentWffExpand] at h
  | binary tag a b =>
    have ha := current_wff_negate_weight a
    have hb := current_wff_negate_weight b
    cases g <;> cases tag <;> simp only [currentWffExpand,Option.some.injEq] at h <;>
      try contradiction
    all_goals subst children
    all_goals simp [currentWffPendingWeight,currentWffTreeWeight] <;> omega

theorem current_wff_idempotent_step_decreases (g : CurrentWffGate)
    (s t : CurrentWffStackState) (h : CurrentWffIdempotentStep g s t) :
    currentWffPendingWeight t.1 < currentWffPendingWeight s.1 := by
  cases h with
  | expand e tail seen children he =>
    have hw := current_wff_expand_weight g e children he
    simpa [currentWffPendingWeight,List.map_append,List.sum_append] using
      Nat.add_lt_add_right hw (currentWffPendingWeight tail)
  | repeated e tail seen _ =>
    have hw := current_wff_tree_weight_positive e
    simp [currentWffPendingWeight] <;> omega
  | neutral tail seen =>
    simp [currentWffPendingWeight,currentWffTreeWeight]
  | fresh e tail seen _ =>
    have hw := current_wff_tree_weight_positive e
    simp [currentWffPendingWeight] <;> omega

-- Existence is derived from the decreasing concrete pending measure, rather
-- than assumed as a supplied completed trace. This theorem covers AND/OR and
-- does not assert correctness of a structural-equality parity dictionary.
theorem current_wff_idempotent_run_exists (g : CurrentWffGate)
    (s : CurrentWffStackState) :
    ∃ seen, CurrentWffIdempotentRun g s ⟨[],seen⟩ := by
  classical
  suffices h : ∀ n, ∀ state : CurrentWffStackState,
      currentWffPendingWeight state.1 = n →
      ∃ seen, CurrentWffIdempotentRun g state ⟨[],seen⟩ from h _ s rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih
  intro state hn
  rcases state with ⟨pending,seen⟩
  cases pending with
  | nil => exact ⟨seen,.refl _⟩
  | cons e tail =>
    have advance (next : CurrentWffStackState)
        (step : CurrentWffIdempotentStep g ⟨e::tail,seen⟩ next) :
        ∃ result, CurrentWffIdempotentRun g ⟨e::tail,seen⟩ ⟨[],result⟩ := by
      have hw := current_wff_idempotent_step_decreases g _ _ step
      rw [hn] at hw
      obtain ⟨result,rest⟩ := ih _ hw next rfl
      exact ⟨result,.cons step rest⟩
    cases he : currentWffExpand g e with
    | some children => exact advance ⟨children++tail,seen⟩ (.expand e tail seen children he)
    | none =>
      by_cases hm : e ∈ seen
      · exact advance ⟨tail,seen⟩ (.repeated e tail seen hm)
      · exact advance ⟨tail,seen++[e]⟩ (.fresh e tail seen hm)

theorem current_wff_idempotent_reduction_exists_and_preserves
    (g : CurrentWffGate) (hg : g ≠ .parity) (assignment : Nat → Bool)
    (input : CurrentWffTree) :
    ∃ seen, CurrentWffIdempotentRun g ⟨[input],[]⟩ ⟨[],seen⟩ ∧
      currentWffStackValue g assignment seen = currentWffTreeValue assignment input := by
  obtain ⟨seen,run⟩ := current_wff_idempotent_run_exists g ⟨[input],[]⟩
  exact ⟨seen,run,(current_wff_completed_idempotent_run g hg assignment input seen run).symm⟩

end CryptoQUBO
