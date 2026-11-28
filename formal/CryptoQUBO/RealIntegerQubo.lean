module
public import CryptoQUBO.Basic
public import CryptoQUBO.RealQuadraticMatrix
public import Mathlib.Algebra.BigOperators.Fin
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

def realEnergyOfInt {X A : Type} (energy : X → A → Int) (x : X) (a : A) : ℝ :=
  (energy x a : ℝ)

def RealNonnegative {X A : Type} (energy : X → A → ℝ) : Prop :=
  ∀ x a, 0≤energy x a

structure RealEncodes {X A : Type} (energy : X → A → ℝ) (relation : X → Prop) : Prop where
  nonnegative : RealNonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a=0) ↔ relation x

def RealUniqueZeroWitness {X A : Type} (energy : X → A → ℝ)
    (relation : X → Prop) (witness : X → A) : Prop :=
  ∀ x a, energy x a=0 ↔ relation x ∧ a=witness x

def RealStrongSubstitution {X A : Type} (energy : X → A → ℝ) (witness : X → A) : Prop :=
  ∀ x a, a≠witness x → energy x (witness x)<energy x a

structure RealRealizesCost {X A : Type} (energy : X → A → ℝ) (cost : X → ℝ) : Prop where
  lower_bound : ∀ x a, cost x≤energy x a
  attained : ∀ x, ∃ a, energy x a=cost x

theorem real_cast_int_zero_iff (z : Int) : (z : ℝ)=0 ↔ z=0 :=
  Int.cast_eq_zero

theorem real_cast_int_equal_iff (z w : Int) : (z : ℝ)=(w : ℝ) ↔ z=w :=
  Int.cast_inj

theorem real_cast_int_le_iff (z w : Int) : (z : ℝ)≤(w : ℝ) ↔ z≤w :=
  Int.cast_le

theorem real_cast_int_lt_iff (z w : Int) : (z : ℝ)<(w : ℝ) ↔ z<w :=
  Int.cast_lt

theorem real_cast_int_nonnegative_iff (z : Int) : 0≤(z : ℝ) ↔ 0≤z := by
  simpa only [Int.cast_zero] using (Int.cast_le (R:=ℝ) (m:=0) (n:=z))

theorem real_cast_int_bit (b : Bool) : (bit b : ℝ)=realBit b := by
  cases b <;> simp [bit,realBit]

theorem real_cast_int_sum_fn (n : Nat) (f : Fin n → Int) :
    ((List.ofFn f).sum : ℝ)=∑ i, (f i : ℝ) := by
  rw [List.sum_ofFn,Int.cast_sum]

noncomputable def realIntegerQuadraticEnergy {n : Nat} (q : Quadratic n)
    (x : Assignment n) : ℝ :=
  (q.constant : ℝ)+(∑ i, (q.linear i : ℝ)*realBit (x i))+
    ∑ i, ∑ j, if i.val<j.val then (q.pair i j : ℝ)*realBit (x i)*realBit (x j) else 0

theorem real_integer_quadratic_energy {n : Nat} (q : Quadratic n) (x : Assignment n) :
    realIntegerQuadraticEnergy q x=(q.eval x : ℝ) := by
  simp only [realIntegerQuadraticEnergy,Quadratic.eval,Int.cast_add,
    real_cast_int_sum_fn,Int.cast_mul,real_cast_int_bit,apply_ite,Int.cast_zero]

theorem real_nonnegative_int_iff {X A : Type} (energy : X → A → Int) :
    RealNonnegative (realEnergyOfInt energy) ↔ Nonnegative energy := by
  simp only [RealNonnegative,Nonnegative,realEnergyOfInt,real_cast_int_nonnegative_iff]

theorem real_encodes_int_iff {X A : Type} (energy : X → A → Int) (relation : X → Prop) :
    RealEncodes (realEnergyOfInt energy) relation ↔ Encodes energy relation := by
  constructor
  · intro h
    refine ⟨(real_nonnegative_int_iff energy).mp h.nonnegative,?_⟩
    intro x
    simpa only [realEnergyOfInt,real_cast_int_zero_iff] using h.zero_iff x
  · intro h
    refine ⟨(real_nonnegative_int_iff energy).mpr h.nonnegative,?_⟩
    intro x
    simpa only [realEnergyOfInt,real_cast_int_zero_iff] using h.zero_iff x

theorem real_unique_zero_int_iff {X A : Type} (energy : X → A → Int)
    (relation : X → Prop) (witness : X → A) :
    RealUniqueZeroWitness (realEnergyOfInt energy) relation witness ↔
      UniqueZeroWitness energy relation witness := by
  simp only [RealUniqueZeroWitness,UniqueZeroWitness,realEnergyOfInt,real_cast_int_zero_iff]

theorem real_strong_substitution_int_iff {X A : Type} (energy : X → A → Int)
    (witness : X → A) :
    RealStrongSubstitution (realEnergyOfInt energy) witness ↔
      StrongSubstitution energy witness := by
  simp only [RealStrongSubstitution,StrongSubstitution,realEnergyOfInt,real_cast_int_lt_iff]

theorem real_realizes_cost_int_iff {X A : Type} (energy : X → A → Int) (cost : X → Int) :
    RealRealizesCost (realEnergyOfInt energy) (fun x => (cost x : ℝ)) ↔
      RealizesCost energy cost := by
  constructor
  · intro h
    refine ⟨fun x a => (real_cast_int_le_iff _ _).mp (h.lower_bound x a),?_⟩
    intro x
    obtain ⟨a,ha⟩ := h.attained x
    exact ⟨a,(real_cast_int_equal_iff _ _).mp ha⟩
  · intro h
    refine ⟨fun x a => (real_cast_int_le_iff _ _).mpr (h.lower_bound x a),?_⟩
    intro x
    obtain ⟨a,ha⟩ := h.attained x
    exact ⟨a,(real_cast_int_equal_iff _ _).mpr ha⟩

theorem real_projected_minimizer_int_iff {X A : Type} (energy : X → A → Int)
    (x : X) (a : A) :
    (∀ b, realEnergyOfInt energy x a≤realEnergyOfInt energy x b) ↔
      ∀ b, energy x a≤energy x b := by
  simp only [realEnergyOfInt,real_cast_int_le_iff]

noncomputable def realIntegerQuadraticMatrix {n : Nat} (q : Quadratic n) :
    Fin n → Fin n → ℝ :=
  fun i j => if i=j then (q.linear i : ℝ) else if i<j then (q.pair i j : ℝ) else 0

theorem real_integer_quadratic_matrix_diagonal {n : Nat} (q : Quadratic n) (i : Fin n) :
    realIntegerQuadraticMatrix q i i=(q.linear i : ℝ) := by
  simp [realIntegerQuadraticMatrix]

theorem real_integer_quadratic_matrix_pair {n : Nat} (q : Quadratic n)
    (i j : Fin n) (h : i<j) :
    realIntegerQuadraticMatrix q i j=(q.pair i j : ℝ) := by
  have hij : i≠j := ne_of_lt h
  simp [realIntegerQuadraticMatrix,h,hij]

theorem real_integer_quadratic_matrix_lower_zero {n : Nat} (q : Quadratic n)
    (i j : Fin n) (h : j<i) :
    realIntegerQuadraticMatrix q i j=0 := by
  have hij : i≠j := Ne.symm (ne_of_lt h)
  have hnot : ¬i<j := not_lt_of_ge (le_of_lt h)
  simp [realIntegerQuadraticMatrix,hij,hnot]

theorem real_integer_quadratic_matrix_energy {n : Nat} (q : Quadratic n)
    (x : Assignment n) :
    realIntegerQuadraticEnergy q x=
      (q.constant : ℝ)+realBoolMatrixEnergy (realIntegerQuadraticMatrix q) x := by
  rw [real_bool_matrix_diagonal_and_pairs]
  have hp : ∀ i j : Fin n,
      (if i<j then realBit (x i)*
        (realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)*realBit (x j)
        else 0)=
      (if i.val<j.val then (q.pair i j : ℝ)*realBit (x i)*realBit (x j) else 0) := by
    intro i j
    by_cases h : i<j
    · have hval : i.val<j.val := h
      have hij : i≠j := ne_of_lt h
      have hji : j≠i := Ne.symm hij
      have hnot : ¬j<i := not_lt_of_ge (le_of_lt h)
      simp only [h,hval,hij,hji,hnot,realIntegerQuadraticMatrix,ite_true,ite_false,add_zero]
      ring
    · have hval : ¬i.val<j.val := h
      simp only [h,hval,ite_false]
  simp only [realIntegerQuadraticEnergy,real_integer_quadratic_matrix_diagonal,hp]
  ring

theorem real_integer_quadratic_symmetric_matrix_energy {n : Nat}
    (q : Quadratic n) (x : Assignment n) :
    realIntegerQuadraticEnergy q x=(q.constant : ℝ)+
      realBoolMatrixEnergy
        (fun i j => (1/2 : ℝ)*
          (realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)) x := by
  change realIntegerQuadraticEnergy q x=(q.constant : ℝ)+
    realQuadraticMatrix
      (fun i j => (1/2 : ℝ)*
        (realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)) (realBoolVector x)
  rw [real_quadratic_matrix_symmetric_average]
  exact real_integer_quadratic_matrix_energy q x

theorem real_integer_quadratic_zero_dimension (q : Quadratic 0) (x : Assignment 0) :
    realIntegerQuadraticEnergy q x=(q.constant : ℝ) := by
  simp [realIntegerQuadraticEnergy]

end CryptoQUBO
