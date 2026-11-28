module
public import CryptoQUBO.Registers
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def olderIntegerDot {n : Nat} (coefficients x : Fin n → Int) : Int :=
  ((List.finRange n).map (fun i => coefficients i*x i)).sum

structure OlderIntegerProgram (n mUb mEq : Nat) where
  objective : Fin n → Int
  lower : Fin n → Int
  upper : Fin n → Int
  ubMatrix : Fin mUb → Fin n → Int
  ubRhs : Fin mUb → Int
  eqMatrix : Fin mEq → Fin n → Int
  eqRhs : Fin mEq → Int

def olderIntegerVectorLe {m : Nat} (a b : Fin m → Int) : Prop :=
  ∀ i, a i≤b i

def olderIntegerProgramFeasible {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) : Prop :=
  olderIntegerVectorLe (fun i => olderIntegerDot (p.ubMatrix i) x) p.ubRhs ∧
  (fun i => olderIntegerDot (p.eqMatrix i) x)=p.eqRhs ∧
  olderIntegerVectorLe p.lower x ∧ olderIntegerVectorLe x p.upper

def olderIntegerProgramObjective {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) : Int :=
  olderIntegerDot p.objective x

def olderIntegerProgramMinimizes {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) : Prop :=
  olderIntegerProgramFeasible p x ∧
  ∀ y, olderIntegerProgramFeasible p y →
    olderIntegerProgramObjective p x≤olderIntegerProgramObjective p y

theorem older_integer_vector_eq_components {m : Nat} (a b : Fin m → Int) :
    a=b ↔ ∀ i, a i=b i := by
  constructor
  · intro h i
    exact congrFun h i
  · intro h
    exact funext h

theorem older_integer_program_feasible_components {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) :
    olderIntegerProgramFeasible p x ↔
      (∀ i, olderIntegerDot (p.ubMatrix i) x≤p.ubRhs i) ∧
      (∀ i, olderIntegerDot (p.eqMatrix i) x=p.eqRhs i) ∧
      (∀ i, p.lower i≤x i) ∧ (∀ i, x i≤p.upper i) := by
  simp only [olderIntegerProgramFeasible,olderIntegerVectorLe,
    older_integer_vector_eq_components]

theorem older_integer_equality_signed_inequalities (a b : Int) :
    a=b ↔ a-b≤0 ∧ b-a≤0 := by
  omega

theorem older_integer_program_feasible_signed_rows {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) :
    olderIntegerProgramFeasible p x ↔
      (∀ i, olderIntegerDot (p.ubMatrix i) x≤p.ubRhs i) ∧
      (∀ i, olderIntegerDot (p.eqMatrix i) x-p.eqRhs i≤0 ∧
        p.eqRhs i-olderIntegerDot (p.eqMatrix i) x≤0) ∧
      (∀ i, p.lower i≤x i) ∧ (∀ i, x i≤p.upper i) := by
  rw [older_integer_program_feasible_components]
  constructor
  · rintro ⟨hu,he,hl,hh⟩
    exact ⟨hu,fun i => (older_integer_equality_signed_inequalities _ _).mp (he i),hl,hh⟩
  · rintro ⟨hu,he,hl,hh⟩
    exact ⟨hu,fun i => (older_integer_equality_signed_inequalities _ _).mpr (he i),hl,hh⟩

theorem older_integer_dot_zero_dimension (coefficients x : Fin 0 → Int) :
    olderIntegerDot coefficients x=0 := by
  simp [olderIntegerDot]

theorem older_integer_program_minimizes_components {n mUb mEq : Nat}
    (p : OlderIntegerProgram n mUb mEq) (x : Fin n → Int) :
    olderIntegerProgramMinimizes p x ↔
      ((∀ i, olderIntegerDot (p.ubMatrix i) x≤p.ubRhs i) ∧
      (∀ i, olderIntegerDot (p.eqMatrix i) x=p.eqRhs i) ∧
      (∀ i, p.lower i≤x i) ∧ (∀ i, x i≤p.upper i)) ∧
      ∀ y, olderIntegerProgramFeasible p y →
        olderIntegerDot p.objective x≤olderIntegerDot p.objective y := by
  simp only [olderIntegerProgramMinimizes,olderIntegerProgramObjective,
    older_integer_program_feasible_components]

end CryptoQUBO
