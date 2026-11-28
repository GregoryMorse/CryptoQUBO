module
public import CryptoQUBO.OlderIntegerProgram
public import Mathlib.Data.Finset.Prod
public import Mathlib.Data.Fintype.Sum
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.List.OfFn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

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

theorem older_synthesis_auxiliary_assignment_card (n_s : Nat) :
    Fintype.card (Assignment n_s) = 2 ^ n_s := by
  simp [Assignment]

theorem older_synthesis_joint_variable_card (n n_s : Nat) :
    Fintype.card (Fin n ⊕ Fin n_s) = n + n_s := by
  simp

theorem older_synthesis_distinct_pair_card (t : Nat) :
    Fintype.card {p : Fin t × Fin t // p.1 < p.2} = t.choose 2 := by
  simpa [Fintype.card_subtype, Finset.univ_product_univ] using
    (Finset.card_product_filter_lt (s := (Finset.univ : Finset (Fin t))))

theorem older_synthesis_nonconstant_slot_card (t : Nat) :
    Fintype.card (OlderSynthesisNonconstantSlot t) = olderSynthesisSlotCount t := by
  simp [OlderSynthesisNonconstantSlot, olderSynthesisSlotCount,
    older_synthesis_distinct_pair_card]

theorem older_synthesis_slot_count_choose (t : Nat) :
    olderSynthesisSlotCount t = (t + 1).choose 2 := by
  simpa [olderSynthesisSlotCount] using (Nat.choose_succ_succ t 1).symm

theorem older_synthesis_slot_count_formula (t : Nat) :
    olderSynthesisSlotCount t = t * (t + 1) / 2 := by
  rw [older_synthesis_slot_count_choose, Nat.choose_two_right]
  simp [Nat.mul_comm]

theorem older_synthesis_twice_slot_count (t : Nat) :
    2 * olderSynthesisSlotCount t = t * (t + 1) := by
  rw [older_synthesis_slot_count_choose]
  simpa [Nat.mul_comm] using (Nat.add_one_mul_choose_eq t 1).symm

theorem older_synthesis_box_dimensions (n n_s : Nat) :
    Fintype.card (OlderSynthesisNonconstantSlot (n + n_s)) =
      (n + n_s) * (n + n_s + 1) / 2 := by
  rw [older_synthesis_nonconstant_slot_card, older_synthesis_slot_count_formula]

theorem older_synthesis_box_components {t : Nat} (C : Int) (q : Quadratic t) :
    OlderSynthesisCoefficientBox C q ↔
      (∀ i, -C ≤ q.linear i ∧ q.linear i ≤ C) ∧
      (∀ i j, i < j → -C ≤ q.pair i j ∧ q.pair i j ≤ C) ∧
      0 ≤ q.constant ∧ q.constant ≤ 2 * C := by
  constructor
  · rintro ⟨h, hc⟩
    exact ⟨fun i => h (.inl i), fun i j hij => h (.inr ⟨(i,j), hij⟩), hc⟩
  · rintro ⟨hl, hp, hc⟩
    refine ⟨?_, hc⟩
    intro slot
    cases slot with
    | inl i => exact hl i
    | inr p => exact hp p.1.1 p.1.2 p.2

theorem older_synthesis_box_mono {t : Nat} (C D : Int) (hCD : C ≤ D)
    (q : Quadratic t) (hq : OlderSynthesisCoefficientBox C q) :
    OlderSynthesisCoefficientBox D q := by
  rcases hq with ⟨h, hzero, hconstant⟩
  refine ⟨?_, hzero, by omega⟩
  intro slot
  have hs := h slot
  dsimp [olderSynthesisLower, olderSynthesisUpper] at hs ⊢
  omega

theorem older_synthesis_all_false_energy {t : Nat} (q : Quadratic t) :
    q.eval (fun _ => false) = q.constant := by
  simp [Quadratic.eval, bit, List.ofFn_const]

theorem older_synthesis_nonnegative_offset {t : Nat} (q : Quadratic t)
    (hq : ∀ x, 0 ≤ q.eval x) : 0 ≤ q.constant := by
  simpa only [older_synthesis_all_false_energy] using hq (fun _ => false)

theorem older_synthesis_constant_search_interval {t : Nat} (C : Int)
    (q : Quadratic t) (hq : OlderSynthesisCoefficientBox C q) :
    0 ≤ q.constant ∧ q.constant ≤ 2 * C := hq.2

theorem older_synthesis_primary_cap_twice_slots (n : Nat) :
    n * (n + 1) = 2 * olderSynthesisSlotCount n :=
  (older_synthesis_twice_slot_count n).symm

theorem older_synthesis_power_cap_assignment_count (n n_s : Nat) :
    2 ^ (n + n_s) = Fintype.card (Assignment (n + n_s)) :=
  (older_synthesis_auxiliary_assignment_card (n + n_s)).symm

theorem older_synthesis_power_cap_not_always_larger :
    2 ^ (3 + 0) < 3 * (3 + 1) := by decide

theorem older_synthesis_power_cap_box_counterexample :
    ∃ q : Quadratic 3,
      OlderSynthesisCoefficientBox (3 * (3 + 1)) q ∧
      ¬ OlderSynthesisCoefficientBox (2 ^ (3 + 0)) q := by
  let q : Quadratic 3 := ⟨24, fun _ => 0, fun _ _ => 0⟩
  refine ⟨q, ?_, ?_⟩
  · rw [older_synthesis_box_components]
    simp [q]
  · intro h
    have hc := h.2.2
    change (24 : Int) ≤ 2 * 2 ^ (3 + 0) at hc
    exact (by decide : ¬ (24 : Int) ≤ 2 * 2 ^ (3 + 0)) hc

theorem older_synthesis_box_alone_not_semantics :
    ∃ q : Quadratic 1, OlderSynthesisCoefficientBox 1 q ∧
      q.eval (fun _ => true) < 0 := by
  let q : Quadratic 1 := ⟨0, fun _ => -1, fun _ _ => 0⟩
  refine ⟨q, ?_, ?_⟩
  · rw [older_synthesis_box_components]
    simp [q]
  · decide

end CryptoQUBO
