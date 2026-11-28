module
public import CryptoQUBO.OlderSynthesisBounds
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Data.Fintype.EquivFin
public import Mathlib.Order.Int.LeastGreatest
public import Mathlib.Data.List.FinRange
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Tactic.Linarith
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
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

theorem older_synthesis_absolute_rows (x y : Int) :
    (-y ≤ x ∧ x ≤ y) ↔ |x| ≤ y := abs_le.symm

theorem older_synthesis_absolute_rows_not_equality :
    ∃ x y : Int, -y ≤ x ∧ x ≤ y ∧ y ≠ |x| := by
  exact ⟨0, 1, by decide⟩

theorem older_synthesis_indicator_rows (C x y z : Int)
    (habs : |x| ≤ y) (hupper : y ≤ C * z) (hz : z = 0 ∨ z = 1) :
    (z = 0 → x = 0 ∧ y = 0) ∧ (x ≠ 0 → z = 1) := by
  have hn := abs_nonneg x
  constructor
  · intro he
    subst z
    simp only [mul_zero] at hupper
    have hy : y = 0 := by omega
    exact ⟨abs_eq_zero.mp (by omega), hy⟩
  · intro hx
    rcases hz with he | he
    · subst z
      simp only [mul_zero] at hupper
      exact False.elim (hx (abs_eq_zero.mp (by omega)))
    · exact he

theorem older_synthesis_indicator_rows_not_equivalence :
    ∃ C x y z : Int, 0 < C ∧ |x| ≤ y ∧ y ≤ C * z ∧
      (z = 0 ∨ z = 1) ∧ ¬ (z = 0 ↔ y = 0) := by
  exact ⟨1, 0, 0, 1, by decide⟩

theorem older_synthesis_canonical_linearization {r : Nat} (C : Int)
    (x : Fin r → Int) (hx : ∀ i, -C ≤ x i ∧ x i ≤ C) :
    OlderSynthesisLinearization C x (fun i => |x i|)
      (fun i => olderSynthesisSupportBit (x i)) := by
  intro i
  have ha := abs_le.mpr (hx i)
  refine ⟨(hx i).1, (hx i).2, (abs_le.mp (le_refl |x i|)).1,
    (abs_le.mp (le_refl |x i|)).2, ?_, ?_⟩
  · dsimp only [olderSynthesisSupportBit]
    split
    · rename_i he
      simp [he]
    · simpa using ha
  · dsimp only [olderSynthesisSupportBit]
    split <;> simp

theorem older_synthesis_support_bit_bounds (x : Int) :
    0 ≤ olderSynthesisSupportBit x ∧ olderSynthesisSupportBit x ≤ 1 ∧
      olderSynthesisSupportBit x ≤ |x| := by
  by_cases hx : x = 0
  · simp [olderSynthesisSupportBit, hx]
  · have hp := abs_pos.mpr hx
    simp [olderSynthesisSupportBit, hx]
    omega

theorem older_synthesis_support_bounds {r : Nat} (x : Fin r → Int) :
    0 ≤ olderSynthesisSupport x ∧ olderSynthesisSupport x ≤ (r : Int) ∧
      olderSynthesisSupport x ≤ olderSynthesisL1 x := by
  refine ⟨Finset.sum_nonneg (fun i _ => (older_synthesis_support_bit_bounds (x i)).1), ?_, ?_⟩
  · have h := Finset.sum_le_sum (s := Finset.univ)
      (fun i _ => (older_synthesis_support_bit_bounds (x i)).2.1)
    simpa [olderSynthesisSupport] using h
  · exact Finset.sum_le_sum (fun i _ => (older_synthesis_support_bit_bounds (x i)).2.2)

theorem older_synthesis_L1_support_bound {r : Nat} (C : Int) (x : Fin r → Int)
    (hx : ∀ i, -C ≤ x i ∧ x i ≤ C) :
    olderSynthesisL1 x ≤ C * olderSynthesisSupport x := by
  have h : ∀ i, |x i| ≤ C * olderSynthesisSupportBit (x i) := by
    intro i
    by_cases he : x i = 0
    · simp [olderSynthesisSupportBit, he]
    · simpa [olderSynthesisSupportBit, he] using abs_le.mpr (hx i)
  simpa [olderSynthesisL1, olderSynthesisSupport, Finset.mul_sum] using
    (Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i))

theorem older_synthesis_L1_total_bound {r : Nat} (C : Int) (x : Fin r → Int)
    (hx : ∀ i, -C ≤ x i ∧ x i ≤ C) :
    0 ≤ olderSynthesisL1 x ∧ olderSynthesisL1 x ≤ C * (r : Int) := by
  refine ⟨Finset.sum_nonneg (fun _ _ => abs_nonneg _), ?_⟩
  simpa [olderSynthesisL1, mul_comm] using
    (Finset.sum_le_sum (s := Finset.univ) (fun i _ => abs_le.mpr (hx i)))

theorem older_synthesis_printed_weight_dominates {r : Nat} (C : Int)
    (hC : 0 < C) (x x' : Fin r → Int)
    (hx : ∀ i, -C ≤ x i ∧ x i ≤ C)
    (hx' : ∀ i, -C ≤ x' i ∧ x' i ≤ C)
    (hs : olderSynthesisSupport x < olderSynthesisSupport x') :
    olderSynthesisWeightedObjective C x < olderSynthesisWeightedObjective C x' := by
  have hb := older_synthesis_support_bounds x
  have hb' := older_synthesis_support_bounds x'
  have hl := older_synthesis_L1_support_bound C x hx
  have hn := (older_synthesis_L1_total_bound C x' hx').1
  have hr : 0 < (r : Int) := by omega
  have hgap : olderSynthesisSupport x + 1 ≤ olderSynthesisSupport x' := by omega
  have hslot : olderSynthesisSupport x + 1 ≤ (r : Int) := by omega
  have hmul := mul_le_mul_of_nonneg_left hslot (le_of_lt hC)
  have hstep := mul_le_mul_of_nonneg_left hgap (le_of_lt (mul_pos hC hr))
  dsimp [olderSynthesisWeightedObjective]
  nlinarith

theorem older_synthesis_printed_weight_lex_iff {r : Nat} (C : Int)
    (hC : 0 < C) (x x' : Fin r → Int)
    (hx : ∀ i, -C ≤ x i ∧ x i ≤ C)
    (hx' : ∀ i, -C ≤ x' i ∧ x' i ≤ C) :
    olderSynthesisWeightedObjective C x ≤ olderSynthesisWeightedObjective C x' ↔
      olderSynthesisSupport x < olderSynthesisSupport x' ∨
      (olderSynthesisSupport x = olderSynthesisSupport x' ∧ olderSynthesisL1 x ≤ olderSynthesisL1 x') := by
  constructor
  · intro h
    rcases lt_trichotomy (olderSynthesisSupport x) (olderSynthesisSupport x') with hl | he | hg
    · exact Or.inl hl
    · exact Or.inr ⟨he, by simpa [olderSynthesisWeightedObjective, he] using h⟩
    · exact False.elim (not_lt_of_ge h (older_synthesis_printed_weight_dominates C hC x' x hx' hx hg))
  · rintro (hl | ⟨he, hl⟩)
    · exact le_of_lt (older_synthesis_printed_weight_dominates C hC x x' hx hx' hl)
    · simpa [olderSynthesisWeightedObjective, he] using hl

theorem older_synthesis_linearization_coordinate_minimum (C x y z : Int)
    (_hC : 0 ≤ C) (h : -y ≤ x ∧ x ≤ y ∧ y ≤ C * z ∧ (z = 0 ∨ z = 1)) :
    |x| ≤ y ∧ olderSynthesisSupportBit x ≤ z := by
  have ha := (older_synthesis_absolute_rows x y).mp ⟨h.1, h.2.1⟩
  refine ⟨ha, ?_⟩
  by_cases he : x = 0
  · simp [olderSynthesisSupportBit, he]
    rcases h.2.2.2 with hz | hz <;> omega
  · have hz := (older_synthesis_indicator_rows C x y z ha h.2.2.1 h.2.2.2).2 he
    simp [olderSynthesisSupportBit, he, hz]

theorem older_synthesis_linearized_objective_lower {r : Nat} (C : Int)
    (hC : 0 ≤ C) (x y z : Fin r → Int) (h : OlderSynthesisLinearization C x y z) :
    olderSynthesisWeightedObjective C x ≤ olderSynthesisLinearizedObjective C y z := by
  have hr : 0 ≤ (r : Int) := by omega
  have hcoords : ∀ i, |x i| + C * (r : Int) * olderSynthesisSupportBit (x i) ≤
      y i + C * (r : Int) * z i := by
    intro i
    have hi := h i
    have hm := older_synthesis_linearization_coordinate_minimum C (x i) (y i) (z i) hC
      ⟨hi.2.2.1, hi.2.2.2.1, hi.2.2.2.2.1, hi.2.2.2.2.2⟩
    exact add_le_add hm.1 (mul_le_mul_of_nonneg_left hm.2 (mul_nonneg hC hr))
  simpa [olderSynthesisWeightedObjective, olderSynthesisLinearizedObjective,
    olderSynthesisL1, olderSynthesisSupport, Finset.sum_add_distrib,
    Finset.mul_sum, add_comm] using
    (Finset.sum_le_sum (s := Finset.univ) (fun i _ => hcoords i))

theorem older_synthesis_linearized_objective_canonical {r : Nat} (C : Int)
    (x : Fin r → Int) :
    olderSynthesisLinearizedObjective C (fun i => |x i|)
      (fun i => olderSynthesisSupportBit (x i)) = olderSynthesisWeightedObjective C x := by
  simp only [olderSynthesisLinearizedObjective, olderSynthesisWeightedObjective,
    olderSynthesisL1, olderSynthesisSupport, Finset.sum_add_distrib, Finset.mul_sum]
  omega

theorem older_synthesis_augmented_variable_count (n n_s : Nat) :
    Fintype.card ((OlderSynthesisNonconstantSlot (n + n_s) ⊕ Unit) ⊕
      (OlderSynthesisNonconstantSlot (n + n_s) ⊕ OlderSynthesisNonconstantSlot (n + n_s))) =
      3 * olderSynthesisSlotCount (n + n_s) + 1 := by
  have hs := older_synthesis_nonconstant_slot_card (n + n_s)
  simp only [OlderSynthesisNonconstantSlot, Fintype.card_sum] at hs
  simp only [Fintype.card_sum, Fintype.card_unique]
  omega

theorem older_synthesis_linearization_tight_iff {r : Nat} (C : Int)
    (hC : 0 < C) (x y z : Fin r → Int) (h : OlderSynthesisLinearization C x y z) :
    olderSynthesisWeightedObjective C x = olderSynthesisLinearizedObjective C y z ↔
      ∀ i, y i = |x i| ∧ z i = olderSynthesisSupportBit (x i) := by
  have hr : 0 ≤ (r : Int) := by omega
  have hm : ∀ i, |x i| ≤ y i ∧ olderSynthesisSupportBit (x i) ≤ z i := by
    intro i
    have hi := h i
    exact older_synthesis_linearization_coordinate_minimum C (x i) (y i) (z i)
      (le_of_lt hC) ⟨hi.2.2.1, hi.2.2.2.1, hi.2.2.2.2.1, hi.2.2.2.2.2⟩
  have hle : ∀ i ∈ (Finset.univ : Finset (Fin r)),
      |x i| + C * (r : Int) * olderSynthesisSupportBit (x i) ≤
        y i + C * (r : Int) * z i := by
    intro i _
    exact add_le_add (hm i).1 (mul_le_mul_of_nonneg_left (hm i).2 (mul_nonneg (le_of_lt hC) hr))
  constructor
  · intro he i
    have hsum := (older_synthesis_linearized_objective_canonical C x).trans he
    have hi := (Finset.sum_eq_sum_iff_of_le hle).mp hsum i (Finset.mem_univ i)
    have hri : 0 < (r : Int) := by have := i.isLt; omega
    have hw := mul_pos hC hri
    have hmi := hm i
    constructor <;> nlinarith
  · intro ht
    have hy : y = fun i => |x i| := funext (fun i => (ht i).1)
    have hz : z = fun i => olderSynthesisSupportBit (x i) := funext (fun i => (ht i).2)
    rw [hy, hz, older_synthesis_linearized_objective_canonical]

def OlderSynthesisLinearizedMinimizes {X : Type} {r : Nat} (C : Int)
    (coeff : X → Fin r → Int) (valid : X → Prop) (x : X) (y z : Fin r → Int) : Prop :=
  valid x ∧ OlderSynthesisLinearization C (coeff x) y z ∧
    ∀ x' y' z', valid x' → OlderSynthesisLinearization C (coeff x') y' z' →
      olderSynthesisLinearizedObjective C y z ≤ olderSynthesisLinearizedObjective C y' z'

theorem older_synthesis_linearized_minimizer_exact {X : Type} {r : Nat}
    (C : Int) (hC : 0 < C) (coeff : X → Fin r → Int) (valid : X → Prop)
    (hbound : ∀ x, valid x → ∀ i, -C ≤ coeff x i ∧ coeff x i ≤ C)
    (x : X) (y z : Fin r → Int)
    (hopt : OlderSynthesisLinearizedMinimizes C coeff valid x y z) :
    (∀ i, y i = |coeff x i| ∧ z i = olderSynthesisSupportBit (coeff x i)) ∧
    (∀ x', valid x' → olderSynthesisWeightedObjective C (coeff x) ≤
      olderSynthesisWeightedObjective C (coeff x')) := by
  have hlow := older_synthesis_linearized_objective_lower C (le_of_lt hC) (coeff x) y z hopt.2.1
  have hhigh := hopt.2.2 x (fun i => |coeff x i|)
    (fun i => olderSynthesisSupportBit (coeff x i)) hopt.1
    (older_synthesis_canonical_linearization C (coeff x) (hbound x hopt.1))
  rw [older_synthesis_linearized_objective_canonical] at hhigh
  have he := le_antisymm hlow hhigh
  refine ⟨(older_synthesis_linearization_tight_iff C hC (coeff x) y z hopt.2.1).mp he, ?_⟩
  intro x' hv
  have hc := hopt.2.2 x' (fun i => |coeff x' i|)
    (fun i => olderSynthesisSupportBit (coeff x' i)) hv
    (older_synthesis_canonical_linearization C (coeff x') (hbound x' hv))
  rw [older_synthesis_linearized_objective_canonical] at hc
  omega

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
  · intro h
    refine ⟨h.1, ?_⟩
    intro x' hv
    exact (older_synthesis_printed_weight_lex_iff C hC (coeff x) (coeff x')
      (hbound x h.1) (hbound x' hv)).mp
      ((older_synthesis_linearized_minimizer_exact C hC coeff valid hbound x _ _ h).2 x' hv)
  · rintro ⟨hv, hlex⟩
    refine ⟨hv, older_synthesis_canonical_linearization C (coeff x) (hbound x hv), ?_⟩
    intro x' y' z' hv' hl'
    rw [older_synthesis_linearized_objective_canonical]
    exact le_trans ((older_synthesis_printed_weight_lex_iff C hC (coeff x) (coeff x')
      (hbound x hv) (hbound x' hv')).mpr (hlex x' hv'))
      (older_synthesis_linearized_objective_lower C (le_of_lt hC) (coeff x') y' z' hl')

theorem older_synthesis_support_counts_nonzero {r : Nat} (x : Fin r → Int) :
    olderSynthesisSupport x = ((Finset.univ.filter (fun i => x i ≠ 0)).card : Int) := by
  classical
  have h : ∀ i, olderSynthesisSupportBit (x i) = if x i ≠ 0 then (1 : Int) else 0 := by
    intro i
    by_cases he : x i = 0 <;> simp [olderSynthesisSupportBit, he]
  simp only [olderSynthesisSupport, h]
  exact Finset.sum_boole _ _

abbrev OlderSynthesisAugmentedIndex (r : Nat) := (Fin r ⊕ Unit) ⊕ (Fin r ⊕ Fin r)

def olderSynthesisPaddedWeights (C : Int) (r : Nat) : OlderSynthesisAugmentedIndex r → Int
  | .inl _ => 0
  | .inr (.inl _) => 1
  | .inr (.inr _) => C * (r : Int)

def olderSynthesisAugmentedValue {r : Nat} (x : Fin r → Int) (offset : Int)
    (y z : Fin r → Int) : OlderSynthesisAugmentedIndex r → Int
  | .inl (.inl i) => x i
  | .inl (.inr _) => offset
  | .inr (.inl i) => y i
  | .inr (.inr i) => z i

theorem older_synthesis_padded_objective_dot {r : Nat} (C : Int)
    (x : Fin r → Int) (offset : Int) (y z : Fin r → Int) :
    (∑ i : OlderSynthesisAugmentedIndex r,
      olderSynthesisPaddedWeights C r i * olderSynthesisAugmentedValue x offset y z i) =
      olderSynthesisLinearizedObjective C y z := by
  simp [OlderSynthesisAugmentedIndex, Fintype.sum_sum_type, olderSynthesisPaddedWeights,
    olderSynthesisAugmentedValue, olderSynthesisLinearizedObjective, Finset.sum_add_distrib]

noncomputable def olderSynthesisSlotEquiv (t : Nat) :
    OlderSynthesisNonconstantSlot t ≃ Fin (olderSynthesisSlotCount t) :=
  Fintype.equivFinOfCardEq (older_synthesis_nonconstant_slot_card t)

noncomputable def olderSynthesisQuboCoefficientVector {t : Nat} (q : Quadratic t) :
    Fin (olderSynthesisSlotCount t) → Int :=
  fun i => olderSynthesisCoefficient q ((olderSynthesisSlotEquiv t).symm i)

theorem older_synthesis_qubo_vector_coordinate {t : Nat} (q : Quadratic t)
    (slot : OlderSynthesisNonconstantSlot t) :
    olderSynthesisQuboCoefficientVector q (olderSynthesisSlotEquiv t slot) =
      olderSynthesisCoefficient q slot := by
  simp [olderSynthesisQuboCoefficientVector]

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

theorem older_synthesis_bounded_minimum_exists {X : Type} {r : Nat}
    (C : Int) (hC : 0 < C) (coeff : X → Fin r → Int) (valid : X → Prop)
    (hbound : ∀ x, valid x → ∀ i, -C ≤ coeff x i ∧ coeff x i ≤ C)
    (hne : ∃ x, valid x) :
    ∃ x, OlderSynthesisLinearizedMinimizes C coeff valid x (fun i => |coeff x i|)
      (fun i => olderSynthesisSupportBit (coeff x i)) := by
  classical
  let P : Int → Prop := fun k => ∃ x, valid x ∧ olderSynthesisWeightedObjective C (coeff x) = k
  have hlow : ∀ k, P k → 0 ≤ k := by
    rintro k ⟨x,hv,rfl⟩
    exact add_nonneg (mul_nonneg (mul_nonneg (le_of_lt hC) (by omega))
      (older_synthesis_support_bounds (coeff x)).1)
      (older_synthesis_L1_total_bound C (coeff x) (hbound x hv)).1
  have hsome : ∃ k, P k := by
    obtain ⟨x,hv⟩ := hne
    exact ⟨_, x, hv, rfl⟩
  let least := Int.leastOfBdd 0 hlow hsome
  obtain ⟨x,hv,he⟩ := least.property.1
  refine ⟨x, hv, older_synthesis_canonical_linearization C (coeff x) (hbound x hv), ?_⟩
  intro x' y' z' hv' hl'
  rw [older_synthesis_linearized_objective_canonical]
  have hleast := least.property.2 _ ⟨x', hv', rfl⟩
  rw [← he] at hleast
  exact le_trans hleast (older_synthesis_linearized_objective_lower C (le_of_lt hC)
    (coeff x') y' z' hl')

theorem older_synthesis_zero_cap_boundary :
    OlderSynthesisLinearization 0 (fun _ : Fin 1 => 0) (fun _ => 0) (fun _ => 1) ∧
    olderSynthesisWeightedObjective 0 (fun _ : Fin 1 => 0) =
      olderSynthesisLinearizedObjective 0 (fun _ : Fin 1 => 0) (fun _ => 1) ∧
    ¬ (∀ _i : Fin 1, (1 : Int) = olderSynthesisSupportBit 0) := by
  simp [OlderSynthesisLinearization, olderSynthesisWeightedObjective,
    olderSynthesisLinearizedObjective, olderSynthesisSupport, olderSynthesisL1,
    olderSynthesisSupportBit]

theorem older_synthesis_padded_integer_dot {r : Nat} (C : Int)
    (x : Fin r → Int) (offset : Int) (y z : Fin r → Int) :
    olderIntegerDot
      (fun i => olderSynthesisPaddedWeights C r
        ((Fintype.equivFin (OlderSynthesisAugmentedIndex r)).symm i))
      (fun i => olderSynthesisAugmentedValue x offset y z
        ((Fintype.equivFin (OlderSynthesisAugmentedIndex r)).symm i)) =
      olderSynthesisLinearizedObjective C y z := by
  unfold olderIntegerDot
  rw [← List.ofFn_eq_map, List.sum_ofFn]
  have he := (Fintype.equivFin (OlderSynthesisAugmentedIndex r)).symm.sum_comp
    (fun i => olderSynthesisPaddedWeights C r i * olderSynthesisAugmentedValue x offset y z i)
  exact he.trans (older_synthesis_padded_objective_dot C x offset y z)

end CryptoQUBO
