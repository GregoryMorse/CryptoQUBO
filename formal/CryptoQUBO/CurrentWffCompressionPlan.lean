module
public import CryptoQUBO.CurrentWffReducerStack
public import Mathlib.Tactic.SplitIfs
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A source compression branch computes an exact two-input truth function,
-- then calls get_bin_op on its retained operands. This plan records that call.
def currentWffCompressionPlanValue (assignment : Nat → Bool)
    (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool))) : Bool :=
  plan.2.2 (currentWffTreeValue assignment plan.1) (currentWffTreeValue assignment plan.2.1)

def currentWffCompressLeftPlan (outer : CurrentWffBinary)
    (left right : CurrentWffTree) : Option (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)) :=
  match left with
  | .binary inner a b =>
    if a = right then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) x)
    else if a = currentWffNegate right ∨ currentWffNegate a = right then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (!x))
    else if b = right then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) y)
    else if b = currentWffNegate right ∨ currentWffNegate b = right then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (!y))
    else none
  | _ => none

def currentWffCompressRightPlan (outer : CurrentWffBinary)
    (left right : CurrentWffTree) : Option (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)) :=
  match right with
  | .binary inner a b =>
    if a = left then some (a,b,fun x y => currentWffBinaryValue outer x (currentWffBinaryValue inner x y))
    else if a = currentWffNegate left ∨ currentWffNegate a = left then some (a,b,fun x y => currentWffBinaryValue outer (!x) (currentWffBinaryValue inner x y))
    else if b = left then some (a,b,fun x y => currentWffBinaryValue outer y (currentWffBinaryValue inner x y))
    else if b = currentWffNegate left ∨ currentWffNegate b = left then some (a,b,fun x y => currentWffBinaryValue outer (!y) (currentWffBinaryValue inner x y))
    else none
  | _ => none

def currentWffCompressPairPlan (outer : CurrentWffBinary)
    (left right : CurrentWffTree) : Option (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)) :=
  match left,right with
  | .binary inner a b,.binary other c d =>
    if a = c ∧ b = d then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other x y))
    else if a = d ∧ b = c then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other y x))
    else if a = currentWffNegate c ∧ b = d then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other (!x) y))
    else if a = c ∧ b = currentWffNegate d then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other x (!y)))
    else if a = currentWffNegate c ∧ b = currentWffNegate d then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other (!x) (!y)))
    else if a = currentWffNegate d ∧ b = c then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other y (!x)))
    else if a = d ∧ b = currentWffNegate c then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other (!y) x))
    else if a = currentWffNegate d ∧ b = currentWffNegate c then some (a,b,fun x y => currentWffBinaryValue outer (currentWffBinaryValue inner x y) (currentWffBinaryValue other (!y) (!x)))
    else none
  | _,_ => none

def currentWffCompressionChoice (outer : CurrentWffBinary) (left right : CurrentWffTree) :
    Option (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)) :=
  match currentWffCompressLeftPlan outer left right with
  | some plan => some plan
  | none => match currentWffCompressRightPlan outer left right with
    | some plan => some plan
    | none => currentWffCompressPairPlan outer left right

theorem current_wff_compress_left_plan_value (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (assignment : Nat → Bool) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressLeftPlan outer left right = some plan) :
    currentWffCompressionPlanValue assignment plan = currentWffBinaryValue outer
      (currentWffTreeValue assignment left) (currentWffTreeValue assignment right) := by
  cases left <;> simp only [currentWffCompressLeftPlan] at h
  all_goals try contradiction
  all_goals split_ifs at h
  all_goals simp only [Option.some.injEq] at h
  all_goals subst plan
  all_goals try (rename_i hguard; rcases hguard with hguard | hguard)
  all_goals try
    have hvalue := congrArg (currentWffTreeValue assignment) hguard
    simp only [current_wff_negate_value] at hvalue
  all_goals simp_all [currentWffCompressionPlanValue,currentWffTreeValue,current_wff_negate_value]

theorem current_wff_compress_right_plan_value (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (assignment : Nat → Bool) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressRightPlan outer left right = some plan) :
    currentWffCompressionPlanValue assignment plan = currentWffBinaryValue outer
      (currentWffTreeValue assignment left) (currentWffTreeValue assignment right) := by
  cases right <;> simp only [currentWffCompressRightPlan] at h
  all_goals try contradiction
  all_goals split_ifs at h
  all_goals simp only [Option.some.injEq] at h
  all_goals subst plan
  all_goals try (rename_i hguard; rcases hguard with hguard | hguard)
  all_goals try
    have hvalue := congrArg (currentWffTreeValue assignment) hguard
    simp only [current_wff_negate_value] at hvalue
  all_goals simp_all [currentWffCompressionPlanValue,currentWffTreeValue,current_wff_negate_value]

theorem current_wff_compress_pair_plan_value (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (assignment : Nat → Bool) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressPairPlan outer left right = some plan) :
    currentWffCompressionPlanValue assignment plan = currentWffBinaryValue outer
      (currentWffTreeValue assignment left) (currentWffTreeValue assignment right) := by
  cases left <;> cases right <;> simp only [currentWffCompressPairPlan] at h
  all_goals try contradiction
  all_goals split_ifs at h
  all_goals simp only [Option.some.injEq] at h
  all_goals subst plan
  all_goals simp_all [currentWffCompressionPlanValue,currentWffTreeValue,current_wff_negate_value]

theorem current_wff_compression_choice_value (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (assignment : Nat → Bool) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressionChoice outer left right = some plan) :
    currentWffCompressionPlanValue assignment plan = currentWffBinaryValue outer
      (currentWffTreeValue assignment left) (currentWffTreeValue assignment right) := by
  unfold currentWffCompressionChoice at h
  split at h
  · rename_i p hp
    cases h
    exact current_wff_compress_left_plan_value outer left right assignment _ hp
  · split at h
    · rename_i p hp
      cases h
      exact current_wff_compress_right_plan_value outer left right assignment _ hp
    · exact current_wff_compress_pair_plan_value outer left right assignment plan h

-- Every selected compression removes a binary layer and reduces retained input
-- weight. This is the missing decrease for the smart-constructor/decode cycle.
theorem current_wff_compression_choice_decreases (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressionChoice outer left right = some plan) :
    currentWffTreeWeight plan.1 + currentWffTreeWeight plan.2.1 <
      currentWffTreeWeight left + currentWffTreeWeight right := by
  have boundLeft (l r : CurrentWffTree) (p : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
      (hp : currentWffCompressLeftPlan outer l r = some p) :
      currentWffTreeWeight p.1 + currentWffTreeWeight p.2.1 <
        currentWffTreeWeight l + currentWffTreeWeight r := by
    cases l <;> simp only [currentWffCompressLeftPlan] at hp
    all_goals try contradiction
    all_goals split_ifs at hp
    all_goals simp only [Option.some.injEq] at hp
    all_goals subst p
    all_goals simp only [currentWffTreeWeight]
    all_goals omega
  have boundRight (l r : CurrentWffTree) (p : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
      (hp : currentWffCompressRightPlan outer l r = some p) :
      currentWffTreeWeight p.1 + currentWffTreeWeight p.2.1 <
        currentWffTreeWeight l + currentWffTreeWeight r := by
    cases r <;> simp only [currentWffCompressRightPlan] at hp
    all_goals try contradiction
    all_goals split_ifs at hp
    all_goals simp only [Option.some.injEq] at hp
    all_goals subst p
    all_goals simp only [currentWffTreeWeight]
    all_goals omega
  have boundPair (l r : CurrentWffTree) (p : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
      (hp : currentWffCompressPairPlan outer l r = some p) :
      currentWffTreeWeight p.1 + currentWffTreeWeight p.2.1 <
        currentWffTreeWeight l + currentWffTreeWeight r := by
    cases l <;> cases r <;> simp only [currentWffCompressPairPlan] at hp
    all_goals try contradiction
    all_goals split_ifs at hp
    all_goals simp only [Option.some.injEq] at hp
    all_goals subst p
    all_goals simp only [currentWffTreeWeight]
    all_goals omega
  unfold currentWffCompressionChoice at h
  split at h
  · rename_i p hp
    cases h
    exact boundLeft left right _ hp
  · split at h
    · rename_i p hp
      cases h
      exact boundRight left right _ hp
    · exact boundPair left right plan h

-- Literal itertools.product((0,1), repeat=2) bit order in nary_func_to_num.
def currentWffTruthCode (f : Bool → Bool → Bool) : Nat :=
  (f false false).toNat + 2*(f false true).toNat +
    4*(f true false).toNat + 8*(f true true).toNat

def currentWffRawGetBinOp (a b : CurrentWffTree) (code : Nat) : CurrentWffTree :=
  match code with
  | 0 => .constant false
  | 1 => .binary .nor a b
  | 2 => .binary .cnimply a b
  | 3 => currentWffNegate a
  | 4 => .binary .nimply a b
  | 5 => currentWffNegate b
  | 6 => .binary .parity a b
  | 7 => .binary .nand a b
  | 8 => .binary .conjunction a b
  | 9 => .binary .xnor a b
  | 10 => b
  | 11 => .binary .imply a b
  | 12 => a
  | 13 => .binary .cimply a b
  | 14 => .binary .disjunction a b
  | _ => .constant true

theorem current_wff_truth_code_bound (f : Bool → Bool → Bool) :
    currentWffTruthCode f < 16 := by
  cases h00 : f false false <;> cases h01 : f false true <;>
    cases h10 : f true false <;> cases h11 : f true true <;>
    simp [currentWffTruthCode,h00,h01,h10,h11]

-- This proves the sixteen-entry truth lookup, using raw binary meanings. The
-- source eagerly invokes smart constructors for those entries; their recursive
-- compression/termination bridge must still be established, not assumed here.
theorem current_wff_raw_get_bin_op_value (f : Bool → Bool → Bool)
    (a b : CurrentWffTree) (assignment : Nat → Bool) :
    currentWffTreeValue assignment (currentWffRawGetBinOp a b (currentWffTruthCode f)) =
      f (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  cases h00 : f false false <;> cases h01 : f false true <;>
    cases h10 : f true false <;> cases h11 : f true true <;>
    cases ha : currentWffTreeValue assignment a <;> cases hb : currentWffTreeValue assignment b <;>
    simp [currentWffTruthCode,currentWffRawGetBinOp,currentWffTreeValue,
      currentWffBinaryValue,current_wff_negate_value,h00,h01,h10,h11,ha,hb]

theorem current_wff_compression_raw_decode_value (outer : CurrentWffBinary)
    (left right : CurrentWffTree) (assignment : Nat → Bool) (plan : (CurrentWffTree × CurrentWffTree × (Bool → Bool → Bool)))
    (h : currentWffCompressionChoice outer left right = some plan) :
    currentWffTreeValue assignment
      (currentWffRawGetBinOp plan.1 plan.2.1 (currentWffTruthCode plan.2.2)) =
      currentWffBinaryValue outer (currentWffTreeValue assignment left)
        (currentWffTreeValue assignment right) := by
  rw [current_wff_raw_get_bin_op_value]
  exact current_wff_compression_choice_value outer left right assignment plan h

end CryptoQUBO
