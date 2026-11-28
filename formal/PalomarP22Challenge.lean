module
public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Lattice
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Tactic.Ring
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Tactic.Linarith
/-! P22: both signed real cubic formulas, exact matrix energies, objective witnesses,
zero case, unrestricted real finite-auxiliary minimum and prescribed-AND metric
optima. Optimized witnesses may tie. Competitor restrictions and sign hypotheses
remain explicit. No arbitrary-substitution/global optimum or paper completion.
Complete ordinary proofs; no project imports, proof holes or new axioms. -/
@[expose] public section
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators
open Finset

def realBit (b : Bool) : ℝ := if b then 1 else 0

def realBoolVector {n : Nat} (x : Fin n → Bool) : Fin n → ℝ :=
  fun i => realBit (x i)

noncomputable def realQuadraticMatrix {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : ℝ :=
  ∑ i, ∑ j, x i * Q i j * x j

noncomputable def realBoolMatrixEnergy {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : ℝ :=
  realQuadraticMatrix Q (realBoolVector x)

structure RealRealizesCost {X A : Type} (energy : X → A → ℝ) (cost : X → ℝ) : Prop where
  lower_bound : ∀ x a, cost x≤energy x a
  attained : ∀ x, ∃ a, energy x a=cost x

abbrev RealCubicInput := Bool × Bool × Bool

def realCubicAssignment (a b c s : Bool) : Fin 4 → Bool :=
  fun i => if i.val=0 then a else if i.val=1 then b else if i.val=2 then c else s

def realCubicPrimaryAssignment (a b c : Bool) : Fin 3 → Bool :=
  fun i => if i.val=0 then a else if i.val=1 then b else c

noncomputable def realCubicCost (C : ℝ) (a b c : Bool) : ℝ :=
  C * realBit a * realBit b * realBit c

noncomputable def realTraditionalCubicLiteral (C : ℝ) (a b c s : Bool) : ℝ :=
  C * realBit c * realBit s + (1+|C|) *
    (3*realBit s+realBit a*realBit b-2*realBit a*realBit s-2*realBit b*realBit s)

noncomputable def realPositiveCubicLiteral (C : ℝ) (a b c s : Bool) : ℝ :=
  C * (realBit c*realBit s+realBit a*realBit b-realBit a*realBit s-realBit b*realBit s+realBit s)

noncomputable def realNegativeCubicLiteral (C : ℝ) (a b c s : Bool) : ℝ :=
  C * (realBit a*realBit s+realBit b*realBit s+realBit c*realBit s-2*realBit s)

noncomputable def realCubicSparseMatrix (d ab as_ bs cs : ℝ) : Fin 4 → Fin 4 → ℝ :=
  fun i j =>
    if i.val=3 ∧ j.val=3 then d
    else if i.val=0 ∧ j.val=1 then ab
    else if i.val=0 ∧ j.val=3 then as_
    else if i.val=1 ∧ j.val=3 then bs
    else if i.val=2 ∧ j.val=3 then cs
    else 0

noncomputable def realTraditionalCubicMatrix (C : ℝ) : Fin 4 → Fin 4 → ℝ :=
  realCubicSparseMatrix (3*(1+|C|)) (1+|C|) (-2*(1+|C|)) (-2*(1+|C|)) C

noncomputable def realPositiveCubicMatrix (C : ℝ) : Fin 4 → Fin 4 → ℝ :=
  realCubicSparseMatrix C C (-C) (-C) C

noncomputable def realNegativeCubicMatrix (C : ℝ) : Fin 4 → Fin 4 → ℝ :=
  realCubicSparseMatrix (-2*C) 0 C C C

theorem real_cubic_matrix_polynomial (Q : Fin 4 → Fin 4 → ℝ)
    (a b c s : Bool) :
    realBoolMatrixEnergy Q (realCubicAssignment a b c s) =
      Q 0 0*realBit a+Q 1 1*realBit b+Q 2 2*realBit c+Q 3 3*realBit s+
      (Q 0 1+Q 1 0)*realBit a*realBit b+
      (Q 0 2+Q 2 0)*realBit a*realBit c+
      (Q 0 3+Q 3 0)*realBit a*realBit s+
      (Q 1 2+Q 2 1)*realBit b*realBit c+
      (Q 1 3+Q 3 1)*realBit b*realBit s+
      (Q 2 3+Q 3 2)*realBit c*realBit s := by
  cases a <;> cases b <;> cases c <;> cases s <;>
    simp [realBoolMatrixEnergy,realQuadraticMatrix,realBoolVector,realBit,
      realCubicAssignment,Fin.sum_univ_succ] <;> ring

theorem real_traditional_cubic_matrix_eval (C : ℝ) (a b c s : Bool) :
    realBoolMatrixEnergy (realTraditionalCubicMatrix C) (realCubicAssignment a b c s) =
      realTraditionalCubicLiteral C a b c s := by
  rw [real_cubic_matrix_polynomial]
  simp [realTraditionalCubicMatrix,realCubicSparseMatrix,realTraditionalCubicLiteral]
  ring

theorem real_positive_cubic_matrix_eval (C : ℝ) (a b c s : Bool) :
    realBoolMatrixEnergy (realPositiveCubicMatrix C) (realCubicAssignment a b c s) =
      realPositiveCubicLiteral C a b c s := by
  rw [real_cubic_matrix_polynomial]
  simp [realPositiveCubicMatrix,realCubicSparseMatrix,realPositiveCubicLiteral]
  ring

theorem real_negative_cubic_matrix_eval (C : ℝ) (a b c s : Bool) :
    realBoolMatrixEnergy (realNegativeCubicMatrix C) (realCubicAssignment a b c s) =
      realNegativeCubicLiteral C a b c s := by
  rw [real_cubic_matrix_polynomial]
  simp [realNegativeCubicMatrix,realCubicSparseMatrix,realNegativeCubicLiteral]
  ring

theorem real_traditional_cubic_certificate (C : ℝ) (a b c s : Bool) :
    realCubicCost C a b c ≤ realTraditionalCubicLiteral C a b c s ∧
    realTraditionalCubicLiteral C a b c (a && b) = realCubicCost C a b c ∧
    (s≠(a && b) → realCubicCost C a b c < realTraditionalCubicLiteral C a b c s) := by
  have hpos := abs_nonneg C
  have hp := le_abs_self C
  have hn := neg_le_abs C
  cases a <;> cases b <;> cases c <;> cases s <;>
    norm_num [realCubicCost,realTraditionalCubicLiteral,realBit] <;> constructor <;> linarith

theorem real_positive_cubic_certificate (C : ℝ) (hC : 0<C) (a b c s : Bool) :
    realCubicCost C a b c ≤ realPositiveCubicLiteral C a b c s ∧
    realPositiveCubicLiteral C a b c (a && b) = realCubicCost C a b c := by
  cases a <;> cases b <;> cases c <;> cases s <;>
    norm_num [realCubicCost,realPositiveCubicLiteral,realBit] <;> linarith

theorem real_negative_cubic_certificate (C : ℝ) (hC : C<0) (a b c s : Bool) :
    realCubicCost C a b c ≤ realNegativeCubicLiteral C a b c s ∧
    realNegativeCubicLiteral C a b c (a && b) = realCubicCost C a b c := by
  cases a <;> cases b <;> cases c <;> cases s <;>
    norm_num [realCubicCost,realNegativeCubicLiteral,realBit] <;> linarith

theorem real_traditional_cubic_realizes_cost (C : ℝ) :
    RealRealizesCost
      (fun (x : RealCubicInput) (s : Bool) =>
        realBoolMatrixEnergy (realTraditionalCubicMatrix C)
          (realCubicAssignment x.1 x.2.1 x.2.2 s))
      (fun x => realCubicCost C x.1 x.2.1 x.2.2) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [real_traditional_cubic_matrix_eval]
    exact (real_traditional_cubic_certificate C _ _ _ _).1
  · intro x
    refine ⟨x.1 && x.2.1,?_⟩
    rw [real_traditional_cubic_matrix_eval]
    exact (real_traditional_cubic_certificate C _ _ _ false).2.1

theorem real_positive_cubic_realizes_cost (C : ℝ) (hC : 0<C) :
    RealRealizesCost
      (fun (x : RealCubicInput) (s : Bool) =>
        realBoolMatrixEnergy (realPositiveCubicMatrix C)
          (realCubicAssignment x.1 x.2.1 x.2.2 s))
      (fun x => realCubicCost C x.1 x.2.1 x.2.2) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [real_positive_cubic_matrix_eval]
    exact (real_positive_cubic_certificate C hC _ _ _ _).1
  · intro x
    refine ⟨x.1 && x.2.1,?_⟩
    rw [real_positive_cubic_matrix_eval]
    exact (real_positive_cubic_certificate C hC _ _ _ false).2

theorem real_negative_cubic_realizes_cost (C : ℝ) (hC : C<0) :
    RealRealizesCost
      (fun (x : RealCubicInput) (s : Bool) =>
        realBoolMatrixEnergy (realNegativeCubicMatrix C)
          (realCubicAssignment x.1 x.2.1 x.2.2 s))
      (fun x => realCubicCost C x.1 x.2.1 x.2.2) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [real_negative_cubic_matrix_eval]
    exact (real_negative_cubic_certificate C hC _ _ _ _).1
  · intro x
    refine ⟨x.1 && x.2.1,?_⟩
    rw [real_negative_cubic_matrix_eval]
    exact (real_negative_cubic_certificate C hC _ _ _ false).2

theorem real_traditional_cubic_unique_minimizer (C : ℝ) (a b c s : Bool) :
    realTraditionalCubicLiteral C a b c s=realCubicCost C a b c ↔ s=(a && b) := by
  constructor
  · intro he
    by_contra h
    have ht := (real_traditional_cubic_certificate C a b c s).2.2 h
    rw [he] at ht
    exact (lt_irrefl _ ht)
  · intro he
    rw [he]
    exact (real_traditional_cubic_certificate C a b c false).2.1

theorem real_optimized_cubic_weak_witnesses (C : ℝ) :
    realPositiveCubicLiteral C true false false false =
      realPositiveCubicLiteral C true false false true ∧
    realNegativeCubicLiteral C true true false false =
      realNegativeCubicLiteral C true true false true := by
  norm_num [realPositiveCubicLiteral,realNegativeCubicLiteral,realBit]

theorem real_cubic_zero_coefficient (a b c s : Bool) :
    realTraditionalCubicLiteral 0 a b c s =
      3*realBit s+realBit a*realBit b-2*realBit a*realBit s-2*realBit b*realBit s ∧
    realPositiveCubicLiteral 0 a b c s=0 ∧
    realNegativeCubicLiteral 0 a b c s=0 := by
  simp [realTraditionalCubicLiteral,realPositiveCubicLiteral,realNegativeCubicLiteral]

theorem real_quadratic_three_cube_identity (c0 : ℝ) (Q : Fin 3 → Fin 3 → ℝ) :
    (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment true true true))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment true false false))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment false true false))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment false false true)) =
    (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment true true false))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment true false true))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment false true true))+
      (c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment false false false)) := by
  simp [realBoolMatrixEnergy,realQuadraticMatrix,realBoolVector,realBit,
    realCubicPrimaryAssignment,Fin.sum_univ_succ]
  ring

theorem real_cubic_nonzero_no_auxiliary (C : ℝ) (hC : C≠0)
    (c0 : ℝ) (Q : Fin 3 → Fin 3 → ℝ) :
    ¬(∀ a b c, c0+realBoolMatrixEnergy Q (realCubicPrimaryAssignment a b c) =
      realCubicCost C a b c) := by
  intro h
  have hc := real_quadratic_three_cube_identity c0 Q
  simp only [h] at hc
  simp [realCubicCost,realBit] at hc
  exact hC hc

def realCubicJoin {m : Nat} (x : Fin 3 → Bool) (s : Fin m → Bool) : Fin (3+m) → Bool :=
  fun i => if h : i.val<3 then x ⟨i.val,h⟩ else s ⟨i.val-3,by omega⟩

theorem real_cubic_join_zero (x : Fin 3 → Bool) (s : Fin 0 → Bool) :
    realCubicJoin x s=x := by
  funext i
  simp [realCubicJoin,i.isLt]

theorem real_cubic_join_one (x : Fin 3 → Bool) (s : Fin 1 → Bool) :
    realCubicJoin x s=realCubicAssignment (x 0) (x 1) (x 2) (s 0) := by
  funext i
  have hi : i.val=0 ∨ i.val=1 ∨ i.val=2 ∨ i.val=3 := by omega
  rcases hi with h|h|h|h
  · have he : i=(0 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i=(1 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i=(2 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i=(3 : Fin 4) := Fin.ext h
    subst i
    rfl

theorem real_cubic_arbitrary_auxiliary_lower_bound {m : Nat} (C : ℝ) (hC : C≠0)
    (c0 : ℝ) (Q : Fin (3+m) → Fin (3+m) → ℝ)
    (hcost : RealRealizesCost
      (fun (x : Fin 3 → Bool) (s : Fin m → Bool) =>
        c0+realBoolMatrixEnergy Q (realCubicJoin x s))
      (fun x => realCubicCost C (x 0) (x 1) (x 2))) : 1≤m := by
  by_contra hn
  have hm : m=0 := by omega
  subst m
  apply (real_cubic_nonzero_no_auxiliary C hC c0 Q)
  intro a b c
  obtain ⟨s,hs⟩ := hcost.attained (realCubicPrimaryAssignment a b c)
  rw [real_cubic_join_zero] at hs
  simpa [realCubicPrimaryAssignment] using hs

theorem real_cubic_one_auxiliary_real_matrix_cost (C : ℝ) :
    RealRealizesCost
      (fun (x : Fin 3 → Bool) (s : Fin 1 → Bool) =>
        realBoolMatrixEnergy (realTraditionalCubicMatrix C) (realCubicJoin x s))
      (fun x => realCubicCost C (x 0) (x 1) (x 2)) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [real_cubic_join_one,real_traditional_cubic_matrix_eval]
    exact (real_traditional_cubic_certificate C _ _ _ _).1
  · intro x
    refine ⟨fun _ => (x 0) && (x 1),?_⟩
    rw [real_cubic_join_one,real_traditional_cubic_matrix_eval]
    exact (real_traditional_cubic_certificate C _ _ _ false).2.1

theorem real_cubic_exact_minimum_one_auxiliary (C : ℝ) (hC : C≠0) :
    (∃ Q : Fin 4 → Fin 4 → ℝ,
      RealRealizesCost
        (fun (x : Fin 3 → Bool) (s : Fin 1 → Bool) =>
          realBoolMatrixEnergy Q (realCubicJoin x s))
        (fun x => realCubicCost C (x 0) (x 1) (x 2))) ∧
    (∀ (m : Nat) (c0 : ℝ) (Q : Fin (3+m) → Fin (3+m) → ℝ),
      RealRealizesCost
        (fun (x : Fin 3 → Bool) (s : Fin m → Bool) =>
          c0+realBoolMatrixEnergy Q (realCubicJoin x s))
        (fun x => realCubicCost C (x 0) (x 1) (x 2)) → 1≤m) := by
  exact ⟨⟨realTraditionalCubicMatrix C,real_cubic_one_auxiliary_real_matrix_cost C⟩,
    fun _ c0 Q h => real_cubic_arbitrary_auxiliary_lower_bound C hC c0 Q h⟩

noncomputable def RealFixedAndCubic (c0 : ℝ) (Q : Fin 4 → Fin 4 → ℝ) (C : ℝ) : Prop :=
  (∀ a b c s, realCubicCost C a b c ≤ c0+realBoolMatrixEnergy Q (realCubicAssignment a b c s)) ∧
  (∀ a b c, c0+realBoolMatrixEnergy Q (realCubicAssignment a b c (a && b))=realCubicCost C a b c)

theorem real_fixed_and_cubic_coefficient_constraints
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ) (h : RealFixedAndCubic c0 Q C) :
    c0=0 ∧ Q 0 0=0 ∧ Q 1 1=0 ∧ Q 2 2=0 ∧
    Q 0 2+Q 2 0=0 ∧ Q 1 2+Q 2 1=0 ∧ Q 2 3+Q 3 2=C ∧
    (Q 0 1+Q 1 0)+Q 3 3+(Q 0 3+Q 3 0)+(Q 1 3+Q 3 1)=0 ∧
    0≤Q 0 1+Q 1 0 ∧ C≤Q 0 1+Q 1 0 ∧
    0≤Q 3 3+(Q 0 3+Q 3 0) ∧ 0≤Q 3 3+(Q 1 3+Q 3 1) ∧
    0≤Q 3 3+(Q 0 3+Q 3 0)+C ∧ 0≤Q 3 3+(Q 1 3+Q 3 1)+C := by
  have h000 := h.2 false false false
  have h001 := h.2 false false true
  have h010 := h.2 false true false
  have h011 := h.2 false true true
  have h100 := h.2 true false false
  have h101 := h.2 true false true
  have h110 := h.2 true true false
  have h111 := h.2 true true true
  have n110 := h.1 true true false false
  have n111 := h.1 true true true false
  have n100 := h.1 true false false true
  have n010 := h.1 false true false true
  have n101 := h.1 true false true true
  have n011 := h.1 false true true true
  simp only [real_cubic_matrix_polynomial] at *
  norm_num [realCubicCost,realBit] at *
  refine ⟨?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> linarith

theorem real_fixed_and_positive_cubic_required_coefficients
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ) (h : RealFixedAndCubic c0 Q C) :
    C≤Q 0 1+Q 1 0 ∧ C≤Q 3 3 ∧ Q 0 3+Q 3 0≤ -C ∧
    Q 1 3+Q 3 1≤ -C ∧ Q 2 3+Q 3 2=C := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  refine ⟨hcab,?_,?_,?_,hcs⟩ <;> linarith

theorem real_fixed_and_negative_cubic_required_coefficients
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ) (h : RealFixedAndCubic c0 Q C) :
    -2*C≤Q 3 3 ∧ Q 0 3+Q 3 0≤C ∧ Q 1 3+Q 3 1≤C ∧ Q 2 3+Q 3 2=C := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  refine ⟨?_,?_,?_,hcs⟩ <;> linarith

noncomputable def realCubicCoefficients (Q : Fin 4 → Fin 4 → ℝ) : List ℝ :=
  [Q 0 0,Q 1 1,Q 2 2,Q 3 3,Q 0 1+Q 1 0,Q 0 2+Q 2 0,
    Q 0 3+Q 3 0,Q 1 2+Q 2 1,Q 1 3+Q 3 1,Q 2 3+Q 3 2]

noncomputable def realCubicSupport (Q : Fin 4 → Fin 4 → ℝ) : Nat :=
  (realCubicCoefficients Q).countP (fun v => decide (v≠0))

noncomputable def realCubicCoefficientBound (Q : Fin 4 → Fin 4 → ℝ) : ℝ :=
  (realCubicCoefficients Q).foldl (fun bound v => max bound |v|) 0

noncomputable def realCubicL1 (Q : Fin 4 → Fin 4 → ℝ) : ℝ :=
  ((realCubicCoefficients Q).map abs).sum

theorem real_fixed_and_positive_cubic_support
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : 0<C) (h : RealFixedAndCubic c0 Q C) : realCubicSupport Q=5 := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  rcases real_fixed_and_positive_cubic_required_coefficients c0 C Q h with
    ⟨hp,hs,has,hbs,_⟩
  have ns : Q 3 3≠0 := by linarith
  have np : Q 0 1+Q 1 0≠0 := by linarith
  have nas : Q 0 3+Q 3 0≠0 := by linarith
  have nbs : Q 1 3+Q 3 1≠0 := by linarith
  have nC : C≠0 := by linarith
  simp [realCubicSupport,realCubicCoefficients,ha,hb,hc,hac,hbc,hcs,ns,np,nas,nbs,nC]

theorem real_fixed_and_negative_cubic_support
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : C<0) (h : RealFixedAndCubic c0 Q C) : 4≤realCubicSupport Q := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  rcases real_fixed_and_negative_cubic_required_coefficients c0 C Q h with
    ⟨hs,has,hbs,_⟩
  have ns : Q 3 3≠0 := by linarith
  have nas : Q 0 3+Q 3 0≠0 := by linarith
  have nbs : Q 1 3+Q 3 1≠0 := by linarith
  have nC : C≠0 := by linarith
  by_cases np : Q 0 1+Q 1 0=0 <;>
    simp [realCubicSupport,realCubicCoefficients,ha,hb,hc,hac,hbc,hcs,ns,np,nas,nbs,nC]

theorem real_cubic_fold_max_seed (ts : List ℝ) (seed : ℝ) :
    seed≤ts.foldl (fun bound v => max bound |v|) seed := by
  induction ts generalizing seed with
  | nil => exact le_rfl
  | cons v ts ih => exact (le_max_left seed |v|).trans (ih (max seed |v|))

theorem real_cubic_fold_max_member (ts : List ℝ) (seed v : ℝ) (hv : v∈ts) :
    |v|≤ts.foldl (fun bound v => max bound |v|) seed := by
  induction ts generalizing seed with
  | nil => simp at hv
  | cons u ts ih =>
    rcases List.mem_cons.mp hv with he | ht
    · subst v
      exact (le_max_right seed |u|).trans (real_cubic_fold_max_seed ts (max seed |u|))
    · exact ih (max seed |u|) ht

theorem real_cubic_linear3_coefficient_bound (Q : Fin 4 → Fin 4 → ℝ) :
    |Q 3 3|≤realCubicCoefficientBound Q := by
  apply real_cubic_fold_max_member
  simp [realCubicCoefficients]

theorem real_fixed_and_positive_cubic_magnitude
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : 0<C) (h : RealFixedAndCubic c0 Q C) : C≤realCubicCoefficientBound Q := by
  have hs := (real_fixed_and_positive_cubic_required_coefficients c0 C Q h).2.1
  have hb := real_cubic_linear3_coefficient_bound Q
  have hn : 0≤Q 3 3 := by linarith
  rw [abs_of_nonneg hn] at hb
  exact hs.trans hb

theorem real_fixed_and_negative_cubic_magnitude
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : C<0) (h : RealFixedAndCubic c0 Q C) : -2*C≤realCubicCoefficientBound Q := by
  have hs := (real_fixed_and_negative_cubic_required_coefficients c0 C Q h).1
  have hb := real_cubic_linear3_coefficient_bound Q
  have hn : 0≤Q 3 3 := by linarith
  rw [abs_of_nonneg hn] at hb
  exact hs.trans hb

theorem real_fixed_and_positive_cubic_l1
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : 0<C) (h : RealFixedAndCubic c0 Q C) : 5*C≤realCubicL1 Q := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  rcases real_fixed_and_positive_cubic_required_coefficients c0 C Q h with
    ⟨hp,hs,has,hbs,_⟩
  have ns : 0≤Q 3 3 := by linarith
  have nas : Q 0 3+Q 3 0≤0 := by linarith
  have nbs : Q 1 3+Q 3 1≤0 := by linarith
  simp [realCubicL1,realCubicCoefficients,ha,hb,hc,hac,hbc,hcs,
    abs_of_nonneg ns,abs_of_nonneg hab,abs_of_nonpos nas,abs_of_nonpos nbs,
    abs_of_pos hC]
  linarith

theorem real_fixed_and_negative_cubic_l1
    (c0 C : ℝ) (Q : Fin 4 → Fin 4 → ℝ)
    (hC : C<0) (h : RealFixedAndCubic c0 Q C) : -5*C≤realCubicL1 Q := by
  rcases real_fixed_and_cubic_coefficient_constraints c0 C Q h with
    ⟨h0,ha,hb,hc,hac,hbc,hcs,hrel,hab,hcab,hsa,hsb,hsac,hsbc⟩
  rcases real_fixed_and_negative_cubic_required_coefficients c0 C Q h with
    ⟨hs,has,hbs,_⟩
  have ns : 0≤Q 3 3 := by linarith
  have nas : Q 0 3+Q 3 0≤0 := by linarith
  have nbs : Q 1 3+Q 3 1≤0 := by linarith
  simp [realCubicL1,realCubicCoefficients,ha,hb,hc,hac,hbc,hcs,
    abs_of_nonneg ns,abs_of_nonneg hab,abs_of_nonpos nas,abs_of_nonpos nbs,
    abs_of_neg hC]
  linarith

theorem real_positive_cubic_coefficients (C : ℝ) :
    realCubicCoefficients (realPositiveCubicMatrix C)=[0,0,0,C,C,0,-C,0,-C,C] := by
  simp [realCubicCoefficients,realPositiveCubicMatrix,realCubicSparseMatrix]

theorem real_negative_cubic_coefficients (C : ℝ) :
    realCubicCoefficients (realNegativeCubicMatrix C)=[0,0,0,-2*C,0,0,C,0,C,C] := by
  simp [realCubicCoefficients,realNegativeCubicMatrix,realCubicSparseMatrix]

theorem real_traditional_cubic_coefficients (C : ℝ) :
    realCubicCoefficients (realTraditionalCubicMatrix C)=
      [0,0,0,3*(1+|C|),1+|C|,0,-2*(1+|C|),0,-2*(1+|C|),C] := by
  simp [realCubicCoefficients,realTraditionalCubicMatrix,realCubicSparseMatrix]

theorem real_positive_cubic_metrics (C : ℝ) (hC : C≠0) :
    realCubicSupport (realPositiveCubicMatrix C)=5 ∧
    realCubicCoefficientBound (realPositiveCubicMatrix C)=|C| ∧
    realCubicL1 (realPositiveCubicMatrix C)=5*|C| := by
  have hn : -C≠0 := neg_ne_zero.mpr hC
  have hnonneg := abs_nonneg C
  refine ⟨?_,?_,?_⟩
  · simp [realCubicSupport,real_positive_cubic_coefficients,hC,hn]
  · simp [realCubicCoefficientBound,real_positive_cubic_coefficients,abs_neg]
  · simp [realCubicL1,real_positive_cubic_coefficients,abs_neg]
    ring

theorem real_negative_cubic_metrics (C : ℝ) (hC : C≠0) :
    realCubicSupport (realNegativeCubicMatrix C)=4 ∧
    realCubicCoefficientBound (realNegativeCubicMatrix C)=2*|C| ∧
    realCubicL1 (realNegativeCubicMatrix C)=5*|C| := by
  have hn : -2*C≠0 := mul_ne_zero (by norm_num) hC
  have hnonneg := abs_nonneg C
  have hz : 0≤2*|C| := by linarith
  have ht : |C|≤2*|C| := by linarith
  have ha : |(-2 : ℝ)*C|=2*|C| := by rw [abs_mul]; norm_num
  refine ⟨?_,?_,?_⟩
  · simp [realCubicSupport,real_negative_cubic_coefficients,hC]
  · simp [realCubicCoefficientBound,real_negative_cubic_coefficients,
      max_eq_left ht]
  · simp [realCubicL1,real_negative_cubic_coefficients]
    ring

theorem real_traditional_cubic_metrics (C : ℝ) :
    realCubicSupport (realTraditionalCubicMatrix C)=(if C=0 then 4 else 5) ∧
    realCubicCoefficientBound (realTraditionalCubicMatrix C)=3*(1+|C|) ∧
    realCubicL1 (realTraditionalCubicMatrix C)=8+9*|C| := by
  have hn := abs_nonneg C
  have hpos : 0<1+|C| := by linarith
  have h3pos : 0<3*(1+|C|) := by linarith
  have h2neg : -2*(1+|C|)<0 := by linarith
  have ha3 : |3*(1+|C|)|=3*(1+|C|) := abs_of_pos h3pos
  have ha1 : |(1+|C|)|=1+|C| := abs_of_pos hpos
  have ha2 : |-2*(1+|C|)|=2*(1+|C|) := by
    rw [abs_of_neg h2neg]
    ring
  have h13 : 1+|C|≤3*(1+|C|) := by linarith
  have h23 : 2*(1+|C|)≤3*(1+|C|) := by linarith
  have hC3 : |C|≤3*(1+|C|) := by linarith
  have hz3 : 0≤3*(1+|C|) := le_of_lt h3pos
  have n1 : 1+|C|≠0 := ne_of_gt hpos
  have n3 : 3*(1+|C|)≠0 := ne_of_gt h3pos
  have n2 : -2*(1+|C|)≠0 := ne_of_lt h2neg
  refine ⟨?_,?_,?_⟩
  · by_cases hC : C=0 <;>
      simp [realCubicSupport,real_traditional_cubic_coefficients,hC,n1,n3]
  · simp [realCubicCoefficientBound,real_traditional_cubic_coefficients,ha3,ha1,
      max_eq_right hz3,max_eq_left hz3,max_eq_left h13,max_eq_left h23,max_eq_left hC3]
  · simp [realCubicL1,real_traditional_cubic_coefficients,ha3,ha1]
    ring

theorem real_positive_cubic_fixed_and (C : ℝ) (hC : 0<C) :
    RealFixedAndCubic 0 (realPositiveCubicMatrix C) C := by
  constructor
  · intro a b c s
    rw [zero_add,real_positive_cubic_matrix_eval]
    exact (real_positive_cubic_certificate C hC a b c s).1
  · intro a b c
    rw [zero_add,real_positive_cubic_matrix_eval]
    exact (real_positive_cubic_certificate C hC a b c false).2

theorem real_negative_cubic_fixed_and (C : ℝ) (hC : C<0) :
    RealFixedAndCubic 0 (realNegativeCubicMatrix C) C := by
  constructor
  · intro a b c s
    rw [zero_add,real_negative_cubic_matrix_eval]
    exact (real_negative_cubic_certificate C hC a b c s).1
  · intro a b c
    rw [zero_add,real_negative_cubic_matrix_eval]
    exact (real_negative_cubic_certificate C hC a b c false).2

theorem real_positive_cubic_fixed_and_optimal (C : ℝ) (hC : 0<C) :
    RealFixedAndCubic 0 (realPositiveCubicMatrix C) C ∧
    realCubicCoefficientBound (realPositiveCubicMatrix C)=C ∧
    realCubicSupport (realPositiveCubicMatrix C)=5 ∧
    realCubicL1 (realPositiveCubicMatrix C)=5*C ∧
    (∀ (c0 : ℝ) (Q : Fin 4 → Fin 4 → ℝ),
      RealFixedAndCubic c0 Q C →
      C≤realCubicCoefficientBound Q ∧ 5≤realCubicSupport Q ∧ 5*C≤realCubicL1 Q) := by
  have hm := real_positive_cubic_metrics C (ne_of_gt hC)
  rw [abs_of_pos hC] at hm
  refine ⟨real_positive_cubic_fixed_and C hC,hm.2.1,hm.1,hm.2.2,?_⟩
  intro c0 Q h
  exact ⟨real_fixed_and_positive_cubic_magnitude c0 C Q hC h,
    (real_fixed_and_positive_cubic_support c0 C Q hC h).ge,
    real_fixed_and_positive_cubic_l1 c0 C Q hC h⟩

theorem real_negative_cubic_fixed_and_optimal (C : ℝ) (hC : C<0) :
    RealFixedAndCubic 0 (realNegativeCubicMatrix C) C ∧
    realCubicCoefficientBound (realNegativeCubicMatrix C)= -2*C ∧
    realCubicSupport (realNegativeCubicMatrix C)=4 ∧
    realCubicL1 (realNegativeCubicMatrix C)= -5*C ∧
    (∀ (c0 : ℝ) (Q : Fin 4 → Fin 4 → ℝ),
      RealFixedAndCubic c0 Q C →
      -2*C≤realCubicCoefficientBound Q ∧ 4≤realCubicSupport Q ∧ -5*C≤realCubicL1 Q) := by
  have hm := real_negative_cubic_metrics C (ne_of_lt hC)
  rw [abs_of_neg hC] at hm
  have hmax : 2*(-C)= -2*C := by ring
  have hl1 : 5*(-C)= -5*C := by ring
  rw [hmax,hl1] at hm
  refine ⟨real_negative_cubic_fixed_and C hC,hm.2.1,hm.1,hm.2.2,?_⟩
  intro c0 Q h
  exact ⟨real_fixed_and_negative_cubic_magnitude c0 C Q hC h,
    real_fixed_and_negative_cubic_support c0 C Q hC h,
    real_fixed_and_negative_cubic_l1 c0 C Q hC h⟩

theorem real_positive_cubic_compared_to_traditional (C : ℝ) (hC : 0<C) :
    realCubicCoefficientBound (realPositiveCubicMatrix C)<
      realCubicCoefficientBound (realTraditionalCubicMatrix C) ∧
    realCubicSupport (realPositiveCubicMatrix C)=
      realCubicSupport (realTraditionalCubicMatrix C) ∧
    realCubicL1 (realPositiveCubicMatrix C)<realCubicL1 (realTraditionalCubicMatrix C) := by
  have hn := ne_of_gt hC
  have hp := real_positive_cubic_metrics C hn
  have ht := real_traditional_cubic_metrics C
  simp only [hn,ite_false] at ht
  rw [hp.2.1,ht.2.1,hp.1,ht.1,hp.2.2,ht.2.2]
  have ha := abs_nonneg C
  refine ⟨?_,rfl,?_⟩ <;> linarith

theorem real_negative_cubic_compared_to_traditional (C : ℝ) (hC : C<0) :
    realCubicCoefficientBound (realNegativeCubicMatrix C)<
      realCubicCoefficientBound (realTraditionalCubicMatrix C) ∧
    realCubicSupport (realNegativeCubicMatrix C)<
      realCubicSupport (realTraditionalCubicMatrix C) ∧
    realCubicL1 (realNegativeCubicMatrix C)<realCubicL1 (realTraditionalCubicMatrix C) := by
  have hn := ne_of_lt hC
  have hp := real_negative_cubic_metrics C hn
  have ht := real_traditional_cubic_metrics C
  simp only [hn,ite_false] at ht
  rw [hp.2.1,ht.2.1,hp.1,ht.1,hp.2.2,ht.2.2]
  have ha := abs_nonneg C
  refine ⟨?_,by decide,?_⟩ <;> linarith

theorem real_cubic_zero_coefficient_no_auxiliary :
    RealRealizesCost
      (fun (x : Fin 3 → Bool) (s : Fin 0 → Bool) =>
        realBoolMatrixEnergy (fun _ _ : Fin 3 => (0 : ℝ)) (realCubicJoin x s))
      (fun x => realCubicCost 0 (x 0) (x 1) (x 2)) := by
  refine ⟨?_,?_⟩
  · intro x s
    simp [realCubicCost,realBoolMatrixEnergy,realQuadraticMatrix]
  · intro x
    exact ⟨fun i => Fin.elim0 i,by
      simp [realCubicCost,realBoolMatrixEnergy,realQuadraticMatrix]⟩

theorem real_cubic_zero_auxiliary_iff (C : ℝ) :
    (∃ (c0 : ℝ) (Q : Fin 3 → Fin 3 → ℝ),
      RealRealizesCost
        (fun (x : Fin 3 → Bool) (s : Fin 0 → Bool) =>
          c0+realBoolMatrixEnergy Q (realCubicJoin x s))
        (fun x => realCubicCost C (x 0) (x 1) (x 2))) ↔ C=0 := by
  constructor
  · rintro ⟨c0,Q,h⟩
    by_contra hn
    have hc := real_cubic_arbitrary_auxiliary_lower_bound (m:=0) C hn c0 Q h
    omega
  · intro hc
    subst C
    refine ⟨0,fun _ _ => 0,?_⟩
    simpa only [zero_add] using real_cubic_zero_coefficient_no_auxiliary

end CryptoQUBO
