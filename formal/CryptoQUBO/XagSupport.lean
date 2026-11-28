module
public import CryptoQUBO.CircuitCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem xag_boolean_xor_associative (a b c : Bool) :
    Bool.xor (Bool.xor a b) c = Bool.xor a (Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> rfl

def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  match support with
  | [] => false
  | i::is => Bool.xor (z i) (xagSupportParity is z)

def xagSupportFold {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  support.foldl (fun acc i => Bool.xor acc (z i)) false

theorem xag_support_accumulation {n : Nat} (support : List (Fin n))
    (z : Assignment n) (b : Bool) :
    support.foldl (fun acc i => Bool.xor acc (z i)) b =
      Bool.xor b (xagSupportParity support z) := by
  induction support generalizing b with
  | nil => simp [xagSupportParity]
  | cons i is ih =>
    rw [List.foldl_cons,ih,xagSupportParity,xag_boolean_xor_associative]

theorem xag_support_fold_correct {n : Nat} (support : List (Fin n)) (z : Assignment n) :
    xagSupportFold support z = xagSupportParity support z := by
  rw [xagSupportFold,xag_support_accumulation]
  simp

theorem xag_support_fin_parity {n : Nat} (support : List (Fin n)) (z : Assignment n) :
    xagSupportParity support z =
      parity support.length (fun i => z (support.get i)) := by
  induction support with
  | nil => rfl
  | cons i is ih =>
    rw [xagSupportParity,ih]
    rfl

theorem xag_support_append {n : Nat} (a b : List (Fin n)) (z : Assignment n) :
    xagSupportParity (a++b) z = Bool.xor (xagSupportParity a z) (xagSupportParity b z) := by
  induction a with
  | nil => simp [xagSupportParity]
  | cons i is ih =>
    rw [List.cons_append,xagSupportParity,ih,xagSupportParity]
    exact (xag_boolean_xor_associative _ _ _).symm

theorem xag_support_adjacent_duplicate {n : Nat} (i : Fin n)
    (support : List (Fin n)) (z : Assignment n) :
    xagSupportParity (i::i::support) z = xagSupportParity support z := by
  simp only [xagSupportParity]
  cases z i <;> cases xagSupportParity support z <;> rfl

theorem xag_support_reindex {n t : Nat} (w : Fin t → Fin n)
    (support : List (Fin t)) (z : Assignment n) :
    xagSupportParity (support.map w) z =
      xagSupportParity support (fun i => z (w i)) := by
  induction support with
  | nil => rfl
  | cons i is ih =>
    simp only [List.map_cons,xagSupportParity,ih]

structure XagSupportGate (n : Nat) where
  leftSupport : List (Fin n)
  rightSupport : List (Fin n)

def xagSupportGateValue {n : Nat} (g : XagSupportGate n) (z : Assignment n) : Bool :=
  xagSupportParity g.leftSupport z && xagSupportParity g.rightSupport z

inductive XagSupportCircuit (n : Nat) : Nat → Type where
  | empty : XagSupportCircuit n 0
  | append {k : Nat} (prior : XagSupportCircuit n k) (gate : XagSupportGate (n+k)) :
      XagSupportCircuit n (k+1)

def xagEvaluation {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (xagEvaluation prior x)
      (xagSupportGateValue g (xagEvaluation prior x))

theorem xag_evaluation_initial {n k : Nat} (c : XagSupportCircuit n k) (x : Assignment n) :
    circuitInitialAssignment n k (xagEvaluation c x) = x := by
  induction c with
  | empty => exact circuit_initial_zero n x
  | @append k prior g ih =>
    rw [← circuit_initial_prefix,xagEvaluation,circuit_prefix_append]
    exact ih

def XagCircuitRelation {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → Assignment (n+k) → Prop
  | _,.empty,_ => True
  | _,.append prior g,z =>
    XagCircuitRelation prior (circuitPrefixAssignment z) ∧
      z (Fin.last _) = xagSupportGateValue g (circuitPrefixAssignment z)

theorem xag_evaluation_relation {n k : Nat} (c : XagSupportCircuit n k) (x : Assignment n) :
    XagCircuitRelation c (xagEvaluation c x) := by
  induction c with
  | empty => trivial
  | @append k prior g ih =>
    simp only [XagCircuitRelation,xagEvaluation,circuit_prefix_append,circuit_last_append]
    exact ⟨ih,True.intro⟩

theorem xag_relation_iff_evaluation {n k : Nat} (c : XagSupportCircuit n k)
    (z : Assignment (n+k)) :
    XagCircuitRelation c z ↔ z = xagEvaluation c (circuitInitialAssignment n k z) := by
  induction c with
  | empty => simp [XagCircuitRelation,xagEvaluation,circuit_initial_zero]
  | @append k prior g ih =>
    constructor
    · rintro ⟨hp,hl⟩
      have he := (ih (circuitPrefixAssignment z)).mp hp
      rw [circuit_initial_prefix] at he
      rw [xagEvaluation,← he,← hl]
      exact (circuit_append_prefix_last z).symm
    · intro hz
      rw [hz]
      exact xag_evaluation_relation (.append prior g) _

end CryptoQUBO
