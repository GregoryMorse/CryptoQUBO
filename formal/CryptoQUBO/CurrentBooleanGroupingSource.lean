module
public import CryptoQUBO.CurrentBooleanBasis
public import CryptoQUBO.IndexedGates
public import CryptoQUBO.PairedConjunction
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def currentGenericPair (g : BooleanGateKind) (a b : Bool) : Bool :=
  match g with
  | .andGate => a && b
  | .orGate => a || b
  | .xorGate => a ^^ b

def currentGenericIdentity (g : BooleanGateKind) : Bool :=
  match g with
  | .andGate => true
  | .orGate | .xorGate => false

theorem current_generic_pair_comm (g : BooleanGateKind) (a b : Bool) :
    currentGenericPair g a b = currentGenericPair g b a := by
  cases g <;> cases a <;> cases b <;> rfl

theorem current_generic_pair_assoc (g : BooleanGateKind) (a b c : Bool) :
    currentGenericPair g (currentGenericPair g a b) c =
      currentGenericPair g a (currentGenericPair g b c) := by
  cases g <;> cases a <;> cases b <;> cases c <;> rfl

theorem current_generic_pair_identity (g : BooleanGateKind) (a : Bool) :
    currentGenericPair g a (currentGenericIdentity g) = a := by
  cases g <;> cases a <;> rfl

inductive CurrentNotFreeExpr (n : Nat) where
  | constant (value : Bool)
  | input (wire : Fin n)
  | operation (op : Fin 5) (left right : CurrentNotFreeExpr n)

def currentNotFreeOperation (op : Fin 5) (a b : Bool) : Bool :=
  match op.val with
  | 0 => !a || b
  | 1 => a || !b
  | 2 => a && !b
  | 3 => b && !a
  | _ => !(a ^^ b)

def currentNotFreeEval {n : Nat} : CurrentNotFreeExpr n → Assignment n → Bool
  | .constant v,_ => v
  | .input w,x => x w
  | .operation op l r,x => currentNotFreeOperation op
      (currentNotFreeEval l x) (currentNotFreeEval r x)

def currentNotFreeFromBasis {n : Nat} : BooleanBasisExpr n → CurrentNotFreeExpr n
  | .constant v => .constant v
  | .input w => .input w
  | .negate e => .operation 0 (currentNotFreeFromBasis e) (.constant false)
  | .conjoin l r => .operation 2 (currentNotFreeFromBasis l)
      (.operation 2 (currentNotFreeFromBasis l) (currentNotFreeFromBasis r))
  | .disjoin l r => .operation 0
      (.operation 0 (currentNotFreeFromBasis l) (currentNotFreeFromBasis r))
      (currentNotFreeFromBasis r)

theorem current_not_free_from_basis_eval {n : Nat} (e : BooleanBasisExpr n)
    (x : Assignment n) : currentNotFreeEval (currentNotFreeFromBasis e) x =
      booleanBasisEval e x := by
  induction e with
  | constant v => rfl
  | input w => rfl
  | negate e ih => simp [currentNotFreeFromBasis,currentNotFreeEval,
      currentNotFreeOperation,booleanBasisEval,ih]
  | conjoin l r il ir =>
    simp only [currentNotFreeFromBasis,currentNotFreeEval,booleanBasisEval,il,ir]
    cases booleanBasisEval l x <;> cases booleanBasisEval r x <;> rfl
  | disjoin l r il ir =>
    simp only [currentNotFreeFromBasis,currentNotFreeEval,booleanBasisEval,il,ir]
    cases booleanBasisEval l x <;> cases booleanBasisEval r x <;> rfl

theorem current_not_free_preserves_generic_root {n : Nat} (g : BooleanGateKind)
    (l r : BooleanBasisExpr n) (x : Assignment n) :
    currentGenericPair g (currentNotFreeEval (currentNotFreeFromBasis l) x)
      (currentNotFreeEval (currentNotFreeFromBasis r) x) =
    currentGenericPair g (booleanBasisEval l x) (booleanBasisEval r x) := by
  rw [current_not_free_from_basis_eval,current_not_free_from_basis_eval]

theorem current_every_boolean_function_has_not_free_basis (n : Nat)
    (f : Assignment n → Bool) : ∃ e : CurrentNotFreeExpr n,
      ∀ x, currentNotFreeEval e x = f x := by
  refine ⟨currentNotFreeFromBasis (booleanBasisFromFunction n f),?_⟩
  intro x
  rw [current_not_free_from_basis_eval,boolean_basis_from_function_eval]

theorem current_not_free_operation_list (op : Fin 5) (a b : Bool) :
    currentNotFreeOperation op a b =
      currentElementaryOperation (match op.val with
        | 0 => 7 | 1 => 9 | 2 => 8 | 3 => 10 | _ => 6) a b := by
  have h : ∀ op : Fin 5, ∀ a b : Bool, currentNotFreeOperation op a b =
      currentElementaryOperation (match op.val with
        | 0 => 7 | 1 => 9 | 2 => 8 | 3 => 10 | _ => 6) a b := by decide
  exact h op a b

inductive CurrentGroupingExpr (n : Nat) where
  | constant (value : Bool)
  | literal (wire : Fin n) (negative : Bool)
  | branch (gate : BooleanGateKind) (left right : CurrentGroupingExpr n)

def currentGroupingEval {n : Nat} : CurrentGroupingExpr n → Assignment n → Bool
  | .constant v,_ => v
  | .literal w s,x => x w ^^ s
  | .branch g l r,x => currentGenericPair g (currentGroupingEval l x)
      (currentGroupingEval r x)

def currentGroupingComplement {n : Nat} : CurrentGroupingExpr n → CurrentGroupingExpr n
  | .constant v => .constant (!v)
  | .literal w s => .literal w (!s)
  | .branch .andGate l r => .branch .orGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .orGate l r => .branch .andGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .xorGate l r => .branch .xorGate (currentGroupingComplement l) r

theorem current_grouping_complement_eval {n : Nat} (e : CurrentGroupingExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingComplement e) x =
      !(currentGroupingEval e x) := by
  induction e with
  | constant v => rfl
  | literal w s =>
    simp only [currentGroupingComplement,currentGroupingEval]
    cases x w <;> cases s <;> rfl
  | branch g l r il ir =>
    cases g <;> simp only [currentGroupingComplement,currentGroupingEval,il,ir]
    all_goals cases currentGroupingEval l x <;> cases currentGroupingEval r x <;> rfl

def currentGroupingConstantLeft {n : Nat} (g : BooleanGateKind) (v : Bool)
    (e : CurrentGroupingExpr n) : CurrentGroupingExpr n :=
  match g,v with
  | .andGate,false => .constant false
  | .andGate,true => e
  | .orGate,false => e
  | .orGate,true => .constant true
  | .xorGate,false => e
  | .xorGate,true => currentGroupingComplement e

theorem current_grouping_constant_left_eval {n : Nat} (g : BooleanGateKind)
    (v : Bool) (e : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingEval (currentGroupingConstantLeft g v e) x =
      currentGenericPair g v (currentGroupingEval e x) := by
  cases g <;> cases v <;>
    simp [currentGroupingConstantLeft,currentGroupingEval,currentGenericPair,
      current_grouping_complement_eval]

def currentGroupingSmart {n : Nat} (g : BooleanGateKind)
    (l r : CurrentGroupingExpr n) : CurrentGroupingExpr n :=
  match l,r with
  | .constant v,e => currentGroupingConstantLeft g v e
  | e,.constant v => currentGroupingConstantLeft g v e
  | .literal a s,.literal b t =>
    if a=b then
      if s=t then
        match g with
        | .xorGate => .constant false
        | .andGate | .orGate => .literal a s
      else
        match g with
        | .andGate => .constant false
        | .orGate | .xorGate => .constant true
    else .branch g l r
  | _,_ => .branch g l r

theorem current_grouping_smart_eval {n : Nat} (g : BooleanGateKind)
    (l r : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingEval (currentGroupingSmart g l r) x =
      currentGenericPair g (currentGroupingEval l x) (currentGroupingEval r x) := by
  cases l with
  | constant v => exact current_grouping_constant_left_eval g v r x
  | literal a s =>
    cases r with
    | constant v =>
      simpa [currentGroupingSmart,currentGroupingEval,current_generic_pair_comm] using
        current_grouping_constant_left_eval g v (.literal a s) x
    | literal b t =>
      by_cases hab : a=b
      · subst b
        by_cases hst : s=t
        · subst t
          cases g <;> cases x a <;> cases s <;>
            simp [currentGroupingSmart,currentGroupingEval,currentGenericPair]
        · cases g <;> cases s <;> cases t <;> cases x a <;>
            simp_all [currentGroupingSmart,currentGroupingEval,currentGenericPair]
      · simp [currentGroupingSmart,hab,currentGroupingEval]
    | branch h a b => rfl
  | branch h a b =>
    cases r with
    | constant v =>
      simpa [currentGroupingSmart,currentGroupingEval,current_generic_pair_comm] using
        current_grouping_constant_left_eval g v (.branch h a b) x
    | literal w s => rfl
    | branch h' a' b' => rfl

def currentGroupingSimplify {n : Nat} : CurrentGroupingExpr n → CurrentGroupingExpr n
  | .constant v => .constant v
  | .literal w s => .literal w s
  | .branch g l r => currentGroupingSmart g
      (currentGroupingSimplify l) (currentGroupingSimplify r)

theorem current_grouping_depth_first_eval {n : Nat} (e : CurrentGroupingExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingSimplify e) x =
      currentGroupingEval e x := by
  induction e with
  | constant v => rfl
  | literal w s => rfl
  | branch g l r il ir =>
    simp only [currentGroupingSimplify,current_grouping_smart_eval,il,ir,currentGroupingEval]

def currentGroupingListEval {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) (x : Assignment n) : Bool :=
  match es with
  | [] => currentGenericIdentity g
  | e::es => currentGenericPair g (currentGroupingEval e x) (currentGroupingListEval g es x)

theorem current_grouping_list_append {n : Nat} (g : BooleanGateKind)
    (a b : List (CurrentGroupingExpr n)) (x : Assignment n) :
    currentGroupingListEval g (a++b) x = currentGenericPair g
      (currentGroupingListEval g a x) (currentGroupingListEval g b x) := by
  induction a with
  | nil =>
    simp only [List.nil_append,currentGroupingListEval]
    rw [current_generic_pair_comm,current_generic_pair_identity]
  | cons e es ih =>
    simp only [List.cons_append,currentGroupingListEval,ih,current_generic_pair_assoc]

def currentGroupingFlatten {n : Nat} (gate : BooleanGateKind) :
    CurrentGroupingExpr n → List (CurrentGroupingExpr n)
  | .branch g l r => if g=gate then
      currentGroupingFlatten gate l ++ currentGroupingFlatten gate r
    else [.branch g l r]
  | e => [e]

theorem current_grouping_flatten_eval {n : Nat} (g : BooleanGateKind)
    (e : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingListEval g (currentGroupingFlatten g e) x = currentGroupingEval e x := by
  induction e with
  | constant v => simp [currentGroupingFlatten,currentGroupingListEval,current_generic_pair_identity]
  | literal w s => simp [currentGroupingFlatten,currentGroupingListEval,current_generic_pair_identity]
  | branch h l r il ir =>
    by_cases hh : h=g
    · subst h
      simp [currentGroupingFlatten,current_grouping_list_append,il,ir,currentGroupingEval]
    · simp [currentGroupingFlatten,hh,currentGroupingListEval,current_generic_pair_identity]

theorem current_grouping_complete_depth_first_flatten {n : Nat} (g : BooleanGateKind)
    (e : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingListEval g (currentGroupingFlatten g (currentGroupingSimplify e)) x =
      currentGroupingEval e x := by
  rw [current_grouping_flatten_eval,current_grouping_depth_first_eval]

theorem current_grouping_list_reorder {n : Nat} (g : BooleanGateKind)
    (a b : List (CurrentGroupingExpr n)) (h : a.Perm b) (x : Assignment n) :
    currentGroupingListEval g a x = currentGroupingListEval g b x := by
  induction h with
  | nil => rfl
  | cons a h ih => simp only [currentGroupingListEval,ih]
  | swap a b es =>
    simp only [currentGroupingListEval]
    rw [← current_generic_pair_assoc,current_generic_pair_comm g
      (currentGroupingEval b x) (currentGroupingEval a x),current_generic_pair_assoc]
  | trans h1 h2 i1 i2 => exact i1.trans i2

theorem current_grouping_context_duplicate {n : Nat} (g : BooleanGateKind)
    (pre mid post : List (CurrentGroupingExpr n)) (e : CurrentGroupingExpr n)
    (x : Assignment n) :
    currentGroupingListEval g (pre ++ e::(mid ++ e::post)) x =
      currentGroupingListEval g (pre ++ (if g=.xorGate then mid++post else e::(mid++post))) x := by
  have law : ∀ h : BooleanGateKind, ∀ a b c d : Bool,
      currentGenericPair h a (currentGenericPair h d
        (currentGenericPair h b (currentGenericPair h d c))) =
      currentGenericPair h a (if h=.xorGate then currentGenericPair h b c
        else currentGenericPair h d (currentGenericPair h b c)) := by
    intro h a b c d
    cases h <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl
  have hl := law g (currentGroupingListEval g pre x) (currentGroupingListEval g mid x)
    (currentGroupingListEval g post x) (currentGroupingEval e x)
  cases g <;> simpa only [current_grouping_list_append,currentGroupingListEval,
    reduceCtorEq,ite_true,ite_false] using hl

theorem current_grouping_context_complement {n : Nat} (g : BooleanGateKind)
    (pre mid post : List (CurrentGroupingExpr n)) (e : CurrentGroupingExpr n)
    (x : Assignment n) :
    currentGroupingListEval g (pre ++ e::(mid ++ currentGroupingComplement e::post)) x =
      match g with
      | .andGate => false
      | .orGate => true
      | .xorGate => !(currentGroupingListEval g (pre++mid++post) x) := by
  have law : ∀ h : BooleanGateKind, ∀ a b c d : Bool,
      currentGenericPair h a (currentGenericPair h d
        (currentGenericPair h b (currentGenericPair h (!d) c))) =
      match h with
      | .andGate => false
      | .orGate => true
      | .xorGate => !(currentGenericPair h (currentGenericPair h a b) c) := by
    intro h a b c d
    cases h <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl
  have hl := law g (currentGroupingListEval g pre x) (currentGroupingListEval g mid x)
    (currentGroupingListEval g post x) (currentGroupingEval e x)
  cases g <;> simpa only [current_grouping_list_append,currentGroupingListEval,
    current_grouping_complement_eval,current_generic_pair_assoc] using hl

theorem current_grouping_empty_singleton {n : Nat} (g : BooleanGateKind)
    (e : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingListEval g [] x = currentGenericIdentity g ∧
    currentGroupingListEval g [e] x = currentGroupingEval e x := by
  exact ⟨rfl,current_generic_pair_identity g _⟩

theorem current_grouping_constant_and_literal_cases {n : Nat} (w : Fin n) (s : Bool) :
    currentGroupingSmart .andGate (.constant true) (.literal w s) = .literal w s ∧
    currentGroupingSmart .orGate (.constant false) (.literal w s) = .literal w s ∧
    currentGroupingSmart .xorGate (.literal w s) (.literal w s) = .constant false := by
  simp [currentGroupingSmart,currentGroupingConstantLeft]

def currentGroupingFromBasis {n : Nat} : BooleanBasisExpr n → CurrentGroupingExpr n
  | .constant v => .constant v
  | .input w => .literal w false
  | .negate e => currentGroupingComplement (currentGroupingFromBasis e)
  | .conjoin l r => .branch .andGate (currentGroupingFromBasis l) (currentGroupingFromBasis r)
  | .disjoin l r => .branch .orGate (currentGroupingFromBasis l) (currentGroupingFromBasis r)

theorem current_grouping_from_basis_eval {n : Nat} (e : BooleanBasisExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingFromBasis e) x =
      booleanBasisEval e x := by
  induction e with
  | constant v => rfl
  | input w => simp [currentGroupingFromBasis,currentGroupingEval,booleanBasisEval]
  | negate e ih =>
    simp only [currentGroupingFromBasis,current_grouping_complement_eval,ih,booleanBasisEval]
  | conjoin l r il ir =>
    simp only [currentGroupingFromBasis,currentGroupingEval,currentGenericPair,il,ir,booleanBasisEval]
  | disjoin l r il ir =>
    simp only [currentGroupingFromBasis,currentGroupingEval,currentGenericPair,il,ir,booleanBasisEval]

theorem current_every_boolean_function_depth_first_grouping (n : Nat)
    (f : Assignment n → Bool) (g : BooleanGateKind) :
    ∃ es : List (CurrentGroupingExpr n), ∀ x, currentGroupingListEval g es x = f x := by
  refine ⟨currentGroupingFlatten g (currentGroupingSimplify
    (currentGroupingFromBasis (booleanBasisFromFunction n f))),?_⟩
  intro x
  rw [current_grouping_complete_depth_first_flatten,current_grouping_from_basis_eval,
    boolean_basis_from_function_eval]

def currentElementaryGrouping {n : Nat} (op : Fin 11)
    (l r : CurrentGroupingExpr n) : CurrentGroupingExpr n :=
  match op.val with
  | 0 => currentGroupingComplement l
  | 1 => .branch .andGate l r
  | 2 => .branch .orGate l r
  | 3 => .branch .orGate (currentGroupingComplement l) (currentGroupingComplement r)
  | 4 => .branch .andGate (currentGroupingComplement l) (currentGroupingComplement r)
  | 5 => .branch .andGate (.branch .orGate l r)
      (.branch .orGate (currentGroupingComplement l) (currentGroupingComplement r))
  | 6 => .branch .andGate (.branch .orGate l (currentGroupingComplement r))
      (.branch .orGate (currentGroupingComplement l) r)
  | 7 => .branch .orGate (currentGroupingComplement l) r
  | 8 => .branch .andGate l (currentGroupingComplement r)
  | 9 => .branch .orGate l (currentGroupingComplement r)
  | _ => .branch .andGate r (currentGroupingComplement l)

theorem current_elementary_grouping_eval {n : Nat} (op : Fin 11)
    (l r : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingEval (currentElementaryGrouping op l r) x =
      currentElementaryOperation op (currentGroupingEval l x) (currentGroupingEval r x) := by
  rcases op with ⟨i,hi⟩
  have hs : i=0 ∨ i=1 ∨ i=2 ∨ i=3 ∨ i=4 ∨ i=5 ∨ i=6 ∨
      i=7 ∨ i=8 ∨ i=9 ∨ i=10 := by omega
  rcases hs with h|h|h|h|h|h|h|h|h|h|h <;> subst i <;>
    simp only [currentElementaryGrouping,currentGroupingEval,currentGenericPair,
      current_grouping_complement_eval,currentElementaryOperation]
  all_goals cases currentGroupingEval l x <;> cases currentGroupingEval r x <;> rfl

theorem current_grouping_nary_gate_value {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) (x : Assignment n) :
    currentGroupingListEval g es x =
      booleanGateValue g es.length (fun i => currentGroupingEval (es.get i) x) := by
  induction es with
  | nil => cases g <;> rfl
  | cons e es ih =>
    cases g with
    | orGate =>
      simpa [currentGroupingListEval,currentGenericPair,booleanGateValue,disjunction] using
        congrArg (fun v => currentGroupingEval e x || v) ih
    | andGate =>
      simpa [currentGroupingListEval,currentGenericPair,booleanGateValue,conjunction] using
        congrArg (fun v => currentGroupingEval e x && v) ih
    | xorGate =>
      simpa [currentGroupingListEval,currentGenericPair,booleanGateValue,parity] using
        congrArg (fun v => currentGroupingEval e x ^^ v) ih

theorem current_grouping_flat_marker_encoding {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) :
    Encodes
      (fun (rx : Bool × Assignment n)
        (s : Assignment (booleanGateAuxiliaryCount g es.length)) =>
        (booleanGateQubo g es.length).eval (joinAssignment
          (Fin.cases rx.1 (fun i => currentGroupingEval (es.get i) rx.2)) s))
      (fun rx => rx.1 = currentGroupingListEval g es rx.2) := by
  have h := boolean_gate_encodes g es.length
  let z : Bool × Assignment n → Assignment (es.length+1) :=
    fun rx => Fin.cases rx.1 (fun i => currentGroupingEval (es.get i) rx.2)
  refine ⟨?_,?_⟩
  · intro rx s
    change 0 ≤ (booleanGateQubo g es.length).eval (joinAssignment (z rx) s)
    exact h.nonnegative (z rx) s
  · intro rx
    rw [current_grouping_nary_gate_value]
    simpa only [z,Fin.cases_zero,Fin.cases_succ] using h.zero_iff (z rx)

theorem current_table2_OR_original_false_zero (n : Nat)
    :
    (∃ t : Assignment n.log2, (rangeBitsQubo n 0 n).eval
      (joinAssignment (fun _ => false) t) = 0) ∧ disjunction n (fun _ => false) = false := by
  have h := (rangeBitsQubo_correct n 0 n).zero_iff (fun _ => false)
  refine ⟨h.mpr ?_,?_⟩
  · simp [population_all_false]
  · clear h
    induction n with
    | zero => rfl
    | succ n ih => simpa [disjunction] using ih

theorem current_table2_OR_corrected (n : Nat) (hn : 0<n) :
    Encodes (fun x s => (rangeBitsQubo n 1 (n-1)).eval (joinAssignment x s))
      (fun x => disjunction n x = true) := by
  have h := rangeBitsQubo_correct n 1 (n-1)
  refine ⟨h.nonnegative,?_⟩
  intro x
  rw [h.zero_iff,← population_positive_iff]
  have hp := population_bound n x
  constructor <;> intro hs <;> omega

theorem current_table2_NAND_population (n : Nat) (hn : 0<n) (x : Assignment n) :
    0 ≤ (population n x : Int) ∧ (population n x : Int) ≤ (n-1 : Nat) ↔
      conjunction n x = false := by
  have hp := population_bound n x
  have ha := population_full_iff n x
  cases hc : conjunction n x <;> simp_all <;> omega

theorem current_table2_NAND_correct (n : Nat) (hn : 0<n) :
    Encodes (fun x s => (rangeBitsQubo n 0 (n-1)).eval (joinAssignment x s))
      (fun x => conjunction n x = false) := by
  have h := rangeBitsQubo_correct n 0 (n-1)
  refine ⟨h.nonnegative,?_⟩
  intro x
  rw [h.zero_iff]
  simpa using current_table2_NAND_population n hn x

theorem current_table2_NAND_empty_constant :
    Encodes (fun (_ : Assignment 0) (_ : Assignment 0) => (1 : Int))
      (fun x => conjunction 0 x = false) := by
  refine ⟨by intro x s; change 0 ≤ (1 : Int); omega,?_⟩
  intro x
  simp [conjunction]

end CryptoQUBO
