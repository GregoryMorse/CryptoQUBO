module
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Algebra.Order.Group.Abs
public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Fintype.EquivFin
public import Mathlib.Data.Fintype.Sum
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Order.Int.LeastGreatest

/-! A bounded nonempty feasible set attains its lexicographic objective.
For QUBOs the coefficient slots consist of linear entries and unordered
distinct pairs. The feasibility box also retains the offset constraint. -/

@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO
open scoped BigOperators

def olderSynthesisSupportBit (x : Int) : Int := if x = 0 then 0 else 1

def olderSynthesisSupport {r : Nat} (x : Fin r → Int) : Int :=
  ∑ i, olderSynthesisSupportBit (x i)

def olderSynthesisL1 {r : Nat} (x : Fin r → Int) : Int := ∑ i, |x i|

def olderSynthesisWeightedObjective {r : Nat} (C : Int) (x : Fin r → Int) : Int :=
  C * (r : Int) * olderSynthesisSupport x + olderSynthesisL1 x

def OlderSynthesisLinearization {r : Nat} (C : Int) (x y z : Fin r → Int) : Prop :=
  ∀ i, -C ≤ x i ∧ x i ≤ C ∧ -y i ≤ x i ∧ x i ≤ y i ∧
    y i ≤ C * z i ∧ (z i = 0 ∨ z i = 1)

def olderSynthesisLinearizedObjective {r : Nat} (C : Int)
    (y z : Fin r → Int) : Int := ∑ i, (y i + C * (r : Int) * z i)

def OlderSynthesisLinearizedMinimizes {X : Type} {r : Nat} (C : Int)
    (coeff : X → Fin r → Int) (valid : X → Prop) (x : X) (y z : Fin r → Int) : Prop :=
  valid x ∧ OlderSynthesisLinearization C (coeff x) y z ∧
    ∀ x' y' z', valid x' → OlderSynthesisLinearization C (coeff x') y' z' →
      olderSynthesisLinearizedObjective C y z ≤ olderSynthesisLinearizedObjective C y' z'

private theorem canonicalRows {r : Nat} (C : Int) (x : Fin r → Int)
    (cap : ∀ i, -C ≤ x i ∧ x i ≤ C) :
    OlderSynthesisLinearization C x (fun i => |x i|)
      (fun i => olderSynthesisSupportBit (x i)) := by
  intro i
  have ⟨low, high⟩ := abs_le.mp (le_refl |x i|)
  refine ⟨(cap i).1, (cap i).2, low, high, ?_, ?_⟩
  · by_cases hz : x i = 0
    · simp [olderSynthesisSupportBit, hz]
    · simpa [olderSynthesisSupportBit, hz] using abs_le.mpr (cap i)
  · by_cases hz : x i = 0 <;> simp [olderSynthesisSupportBit, hz]

private theorem canonicalObjective {r : Nat} (C : Int) (x : Fin r → Int) :
    olderSynthesisLinearizedObjective C (fun i => |x i|)
      (fun i => olderSynthesisSupportBit (x i)) = olderSynthesisWeightedObjective C x := by
  simp only [olderSynthesisLinearizedObjective, olderSynthesisWeightedObjective,
    olderSynthesisSupport, olderSynthesisL1, Finset.sum_add_distrib, Finset.mul_sum]
  exact add_comm _ _

private theorem leastLinearization {r : Nat} (C : Int) (hC : 0 ≤ C)
    (x y z : Fin r → Int) (rows : OlderSynthesisLinearization C x y z) :
    olderSynthesisWeightedObjective C x ≤ olderSynthesisLinearizedObjective C y z := by
  rw [← canonicalObjective C x]
  apply Finset.sum_le_sum
  intro i _
  obtain ⟨_, _, ylow, yhigh, yup, zbit⟩ := rows i
  have habs := abs_le.mpr ⟨ylow,yhigh⟩
  have hz : olderSynthesisSupportBit (x i) ≤ z i := by
    rcases zbit with hzero | hone
    · have hy : y i ≤ 0 := by simpa [hzero] using yup
      have hx : x i = 0 := by omega
      simp [olderSynthesisSupportBit, hx, hzero]
    · by_cases hx : x i = 0 <;> simp [olderSynthesisSupportBit, hx, hone]
  have hr : 0 ≤ (r : Int) := Int.natCast_nonneg r
  exact add_le_add habs (mul_le_mul_of_nonneg_left hz (mul_nonneg hC hr))

private theorem supportAtMost {r : Nat} (x : Fin r → Int) :
    olderSynthesisSupport x ≤ (r : Int) := by
  have one (i : Fin r) : olderSynthesisSupportBit (x i) ≤ 1 := by
    by_cases hz : x i = 0 <;> simp [olderSynthesisSupportBit, hz]
  simpa [olderSynthesisSupport] using
    (Finset.sum_le_sum (s := Finset.univ) fun i _ => one i)

private theorem l1AtMost {r : Nat} (C : Int) (x : Fin r → Int)
    (cap : ∀ i, -C ≤ x i ∧ x i ≤ C) :
    olderSynthesisL1 x ≤ C * olderSynthesisSupport x := by
  rw [olderSynthesisL1, olderSynthesisSupport, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  by_cases hz : x i = 0
  · simp [olderSynthesisSupportBit, hz]
  · simpa [olderSynthesisSupportBit, hz] using abs_le.mpr (cap i)

private theorem supportDominates {r : Nat} (C : Int) (hC : 0 < C) (x y : Fin r → Int)
    (cap : ∀ i, -C ≤ x i ∧ x i ≤ C)
    (hs : olderSynthesisSupport x < olderSynthesisSupport y) :
    olderSynthesisWeightedObjective C x < olderSynthesisWeightedObjective C y := by
  let w := C * (r : Int)
  have xBelow : olderSynthesisSupport x < (r : Int) := lt_of_lt_of_le hs (supportAtMost y)
  have hxL1 : olderSynthesisL1 x < w :=
    lt_of_le_of_lt (l1AtMost C x cap) (mul_lt_mul_of_pos_left xBelow hC)
  have hyL1 : 0 ≤ olderSynthesisL1 y := Finset.sum_nonneg (fun _ _ => abs_nonneg _)
  have wNonneg : 0 ≤ w := mul_nonneg hC.le (Int.natCast_nonneg r)
  have step : olderSynthesisSupport x + 1 ≤ olderSynthesisSupport y := by omega
  have paid := mul_le_mul_of_nonneg_left step wNonneg
  rw [mul_add, mul_one] at paid
  change w * olderSynthesisSupport x + olderSynthesisL1 x <
    w * olderSynthesisSupport y + olderSynthesisL1 y
  omega

private theorem weightedLex {r : Nat} (C : Int) (hC : 0 < C) (x y : Fin r → Int)
    (cx : ∀ i, -C ≤ x i ∧ x i ≤ C) (cy : ∀ i, -C ≤ y i ∧ y i ≤ C) :
    olderSynthesisWeightedObjective C x ≤ olderSynthesisWeightedObjective C y ↔
      olderSynthesisSupport x < olderSynthesisSupport y ∨
      (olderSynthesisSupport x = olderSynthesisSupport y ∧
        olderSynthesisL1 x ≤ olderSynthesisL1 y) := by
  constructor
  · intro h
    rcases lt_trichotomy (olderSynthesisSupport x) (olderSynthesisSupport y) with hs | he | hs
    · exact Or.inl hs
    · exact Or.inr ⟨he, by simpa [olderSynthesisWeightedObjective, he] using h⟩
    · exact False.elim ((not_lt_of_ge h) (supportDominates C hC y x cy hs))
  · rintro (hs | ⟨he, hl⟩)
    · exact (supportDominates C hC x y cx hs).le
    · simpa [olderSynthesisWeightedObjective, he] using hl

theorem older_synthesis_bounded_lex_minimizer_iff {X : Type} {r : Nat}
    (C : Int) (hC : 0 < C) (coeff : X → Fin r → Int) (valid : X → Prop)
    (hbound : ∀ x, valid x → ∀ i, -C ≤ coeff x i ∧ coeff x i ≤ C)
    (x : X) :
    OlderSynthesisLinearizedMinimizes C coeff valid x (fun i => |coeff x i|)
        (fun i => olderSynthesisSupportBit (coeff x i)) ↔
    valid x ∧ ∀ x', valid x' →
      olderSynthesisSupport (coeff x) < olderSynthesisSupport (coeff x') ∨
      (olderSynthesisSupport (coeff x) = olderSynthesisSupport (coeff x') ∧
        olderSynthesisL1 (coeff x) ≤ olderSynthesisL1 (coeff x')) := by
  constructor
  · rintro ⟨hx, _, minimum⟩
    refine ⟨hx, ?_⟩
    intro y hy
    have h := minimum y _ _ hy (canonicalRows C (coeff y) (hbound y hy))
    rw [canonicalObjective, canonicalObjective] at h
    exact (weightedLex C hC _ _ (hbound x hx) (hbound y hy)).mp h
  · rintro ⟨hx, hlex⟩
    refine ⟨hx, canonicalRows C (coeff x) (hbound x hx), ?_⟩
    intro y u v hy rows
    rw [canonicalObjective]
    have h := (weightedLex C hC _ _ (hbound x hx) (hbound y hy)).mpr (hlex y hy)
    exact h.trans (leastLinearization C hC.le _ u v rows)

theorem older_synthesis_bounded_minimum_exists {X : Type} {r : Nat}
    (C : Int) (hC : 0 < C) (coeff : X → Fin r → Int) (valid : X → Prop)
    (hbound : ∀ x, valid x → ∀ i, -C ≤ coeff x i ∧ coeff x i ≤ C)
    (hne : ∃ x, valid x) :
    ∃ x, OlderSynthesisLinearizedMinimizes C coeff valid x (fun i => |coeff x i|)
      (fun i => olderSynthesisSupportBit (coeff x i)) := by
  classical
  let P : Int → Prop := fun k => ∃ x, valid x ∧ olderSynthesisWeightedObjective C (coeff x) = k
  have hlow : ∀ k, P k → 0 ≤ k := by
    rintro k ⟨x, _, rfl⟩
    have hs : 0 ≤ olderSynthesisSupport (coeff x) := Finset.sum_nonneg (fun i _ => by
      unfold olderSynthesisSupportBit
      split <;> omega)
    have hl : 0 ≤ olderSynthesisL1 (coeff x) := Finset.sum_nonneg (fun _ _ => abs_nonneg _)
    exact add_nonneg (mul_nonneg (mul_nonneg hC.le (Int.natCast_nonneg r)) hs) hl
  have hsome : ∃ k, P k := by
    obtain ⟨x, hv⟩ := hne
    exact ⟨_, x, hv, rfl⟩
  let least := Int.leastOfBdd 0 hlow hsome
  obtain ⟨x, hv, he⟩ := least.property.1
  refine ⟨x, hv, canonicalRows C (coeff x) (hbound x hv), ?_⟩
  intro x' y' z' hv' hl'
  rw [canonicalObjective]
  have hleast := least.property.2 _ ⟨x', hv', rfl⟩
  rw [← he] at hleast
  exact hleast.trans (leastLinearization C hC.le (coeff x') y' z' hl')

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

abbrev OlderSynthesisNonconstantSlot (t : Nat) :=
  Fin t ⊕ {p : Fin t × Fin t // p.1 < p.2}

def olderSynthesisSlotCount (t : Nat) : Nat := t + t.choose 2

def olderSynthesisCoefficient {t : Nat} (q : Quadratic t) :
    OlderSynthesisNonconstantSlot t → Int
  | .inl i => q.linear i
  | .inr p => q.pair p.1.1 p.1.2

def olderSynthesisLower (t : Nat) (C : Int) : OlderSynthesisNonconstantSlot t → Int :=
  fun _ => -C

def olderSynthesisUpper (t : Nat) (C : Int) : OlderSynthesisNonconstantSlot t → Int :=
  fun _ => C

def OlderSynthesisCoefficientBox {t : Nat} (C : Int) (q : Quadratic t) : Prop :=
  (∀ slot, olderSynthesisLower t C slot ≤ olderSynthesisCoefficient q slot ∧
    olderSynthesisCoefficient q slot ≤ olderSynthesisUpper t C slot) ∧
  0 ≤ q.constant ∧ q.constant ≤ 2 * C

theorem older_synthesis_distinct_pair_card (t : Nat) :
    Fintype.card {p : Fin t × Fin t // p.1 < p.2} = t.choose 2 := by
  simpa [Fintype.card_subtype, Finset.univ_product_univ] using
    (Finset.card_product_filter_lt (s := (Finset.univ : Finset (Fin t))))

theorem older_synthesis_nonconstant_slot_card (t : Nat) :
    Fintype.card (OlderSynthesisNonconstantSlot t) = olderSynthesisSlotCount t := by
  simp [OlderSynthesisNonconstantSlot, olderSynthesisSlotCount,
    older_synthesis_distinct_pair_card]

noncomputable def olderSynthesisSlotEquiv (t : Nat) :
    OlderSynthesisNonconstantSlot t ≃ Fin (olderSynthesisSlotCount t) :=
  Fintype.equivFinOfCardEq (older_synthesis_nonconstant_slot_card t)

noncomputable def olderSynthesisQuboCoefficientVector {t : Nat} (q : Quadratic t) :
    Fin (olderSynthesisSlotCount t) → Int :=
  fun i => olderSynthesisCoefficient q ((olderSynthesisSlotEquiv t).symm i)

theorem older_synthesis_qubo_vector_box {t : Nat} (C : Int) (q : Quadratic t)
    (h : OlderSynthesisCoefficientBox C q) :
    ∀ i, -C ≤ olderSynthesisQuboCoefficientVector q i ∧
      olderSynthesisQuboCoefficientVector q i ≤ C := by
  intro i
  exact h.1 ((olderSynthesisSlotEquiv t).symm i)

theorem older_synthesis_qubo_bounded_lex_optimum {t : Nat} (C : Int) (hC : 0 < C)
    (valid : Quadratic t → Prop)
    (hvalid : ∀ q, valid q → OlderSynthesisCoefficientBox C q) (q : Quadratic t) :
    OlderSynthesisLinearizedMinimizes C olderSynthesisQuboCoefficientVector valid q
        (fun i => |olderSynthesisQuboCoefficientVector q i|)
        (fun i => olderSynthesisSupportBit (olderSynthesisQuboCoefficientVector q i)) ↔
    valid q ∧ ∀ q', valid q' →
      olderSynthesisSupport (olderSynthesisQuboCoefficientVector q) <
        olderSynthesisSupport (olderSynthesisQuboCoefficientVector q') ∨
      (olderSynthesisSupport (olderSynthesisQuboCoefficientVector q) =
        olderSynthesisSupport (olderSynthesisQuboCoefficientVector q') ∧
        olderSynthesisL1 (olderSynthesisQuboCoefficientVector q) ≤
          olderSynthesisL1 (olderSynthesisQuboCoefficientVector q')) := by
  exact older_synthesis_bounded_lex_minimizer_iff C hC olderSynthesisQuboCoefficientVector
    valid (fun q h => older_synthesis_qubo_vector_box C q (hvalid q h)) q

end CryptoQUBO
