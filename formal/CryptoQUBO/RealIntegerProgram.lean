module
public import CryptoQUBO.RealQuadraticMatrix
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

noncomputable def realIntegerDot {n : Nat} (c : Fin n → ℝ) (x : Fin n → Int) : ℝ :=
  ∑ i, c i * (x i : ℝ)

structure RealIntegerProgram (n inequalities equalities : Nat) where
  objective : Fin n → ℝ
  inequalityMatrix : Fin inequalities → Fin n → ℝ
  inequalityBound : Fin inequalities → ℝ
  equalityMatrix : Fin equalities → Fin n → ℝ
  equalityBound : Fin equalities → ℝ
  lower : Fin n → ℝ
  upper : Fin n → ℝ

def RealIntegerProgram.feasible {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) (x : Fin n → Int) : Prop :=
  (∀ r, realIntegerDot (p.inequalityMatrix r) x ≤ p.inequalityBound r) ∧
  (∀ r, realIntegerDot (p.equalityMatrix r) x=p.equalityBound r) ∧
  (∀ i, p.lower i ≤ (x i : ℝ)) ∧ (∀ i, (x i : ℝ) ≤ p.upper i)

def RealIntegerProgram.minimizes {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) (x : Fin n → Int) : Prop :=
  p.feasible x ∧ ∀ y, p.feasible y →
    realIntegerDot p.objective x ≤ realIntegerDot p.objective y

theorem real_integer_dot_components {n : Nat}
    (c : Fin n → ℝ) (x : Fin n → Int) :
    realIntegerDot c x=∑ i, c i * (x i : ℝ) := rfl

theorem real_integer_dot_zero_dimension (c : Fin 0 → ℝ) (x : Fin 0 → Int) :
    realIntegerDot c x=0 := by simp [realIntegerDot]

theorem real_integer_dot_neg {n : Nat} (c : Fin n → ℝ) (x : Fin n → Int) :
    realIntegerDot (fun i => -c i) x= -realIntegerDot c x := by
  simp [realIntegerDot]

theorem real_integer_dot_add {n : Nat}
    (c d : Fin n → ℝ) (x : Fin n → Int) :
    realIntegerDot (fun i => c i+d i) x=realIntegerDot c x+realIntegerDot d x := by
  simp only [realIntegerDot,add_mul,Finset.sum_add_distrib]

theorem real_equality_signed_inequalities (a b : ℝ) :
    a=b ↔ a≤b ∧ -a≤ -b := by
  constructor
  · intro h
    subst b
    exact ⟨le_rfl,le_rfl⟩
  · intro h
    exact le_antisymm h.1 (neg_le_neg_iff.mp h.2)

theorem real_integer_program_feasible_components {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) (x : Fin n → Int) :
    p.feasible x ↔
      (∀ r, (∑ i, p.inequalityMatrix r i * (x i : ℝ)) ≤ p.inequalityBound r) ∧
      (∀ r, (∑ i, p.equalityMatrix r i * (x i : ℝ))=p.equalityBound r) ∧
      (∀ i, p.lower i ≤ (x i : ℝ)) ∧ (∀ i, (x i : ℝ) ≤ p.upper i) := Iff.rfl

theorem real_integer_program_feasible_signed_rows {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) (x : Fin n → Int) :
    p.feasible x ↔
      (∀ r, realIntegerDot (p.inequalityMatrix r) x ≤ p.inequalityBound r) ∧
      (∀ r, realIntegerDot (p.equalityMatrix r) x ≤ p.equalityBound r ∧
        realIntegerDot (fun i => -p.equalityMatrix r i) x ≤ -p.equalityBound r) ∧
      (∀ i, p.lower i ≤ (x i : ℝ)) ∧ (∀ i, (x i : ℝ) ≤ p.upper i) := by
  simp only [RealIntegerProgram.feasible,real_integer_dot_neg,
    ← real_equality_signed_inequalities]

theorem real_integer_program_minimizes_components {n inequalities equalities : Nat}
    (p : RealIntegerProgram n inequalities equalities) (x : Fin n → Int) :
    p.minimizes x ↔ p.feasible x ∧ ∀ y, p.feasible y →
      (∑ i, p.objective i * (x i : ℝ)) ≤ ∑ i, p.objective i * (y i : ℝ) := Iff.rfl

end CryptoQUBO
