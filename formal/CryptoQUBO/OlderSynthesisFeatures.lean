module
public import CryptoQUBO.OlderSynthesisBounds
public import CryptoQUBO.OlderSynthesisErrata
public import Mathlib.Algebra.BigOperators.Fin
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def olderSynthesisJoin {n m : Nat} (x : Assignment n) (s : Assignment m) :
    Assignment (n + m) := Fin.append x s

def olderSynthesisFeatureDot {n m : Nat} (q : Quadratic (n + m))
    (x : Assignment n) (s : Assignment m) : Int :=
  (∑ i : Fin n, q.linear (i.castAdd m) * bit (x i)) +
  (∑ i : Fin n, ∑ j : Fin n,
    if i < j then q.pair (i.castAdd m) (j.castAdd m) * bit (x i) * bit (x j) else 0) +
  (∑ i : Fin n, ∑ j : Fin m,
    q.pair (i.castAdd m) (j.natAdd n) * bit (x i) * bit (s j)) +
  (∑ i : Fin m, q.linear (i.natAdd n) * bit (s i)) +
  (∑ i : Fin m, ∑ j : Fin m,
    if i < j then q.pair (i.natAdd n) (j.natAdd n) * bit (s i) * bit (s j) else 0) +
  q.constant

theorem older_synthesis_feature_dot_eval {n m : Nat} (q : Quadratic (n + m))
    (x : Assignment n) (s : Assignment m) :
    olderSynthesisFeatureDot q x s = q.eval (olderSynthesisJoin x s) := by
  unfold Quadratic.eval
  simp only [List.sum_ofFn]
  rw [Fin.sum_univ_add, Fin.sum_univ_add]
  simp_rw [Fin.sum_univ_add]
  simp only [olderSynthesisJoin, Fin.append_left, Fin.append_right,
    Fin.val_castAdd, Fin.val_natAdd]
  have cross : ∀ i : Fin n, ∀ j : Fin m, i.val < n + j.val := by
    intro i j
    omega
  have reverse : ∀ i : Fin m, ∀ j : Fin n, ¬ n + i.val < j.val := by
    intro i j
    omega
  simp only [cross, reverse, ↓reduceIte, Nat.add_lt_add_iff_left,
    Finset.sum_add_distrib, Finset.sum_const_zero]
  unfold olderSynthesisFeatureDot
  simp only [Fin.lt_def]
  omega

theorem older_synthesis_auxiliary_pair_diagonal (b : Bool) : bit b * bit b = bit b :=
  bit_idempotent b

theorem older_synthesis_auxiliary_pair_reverse (a b : Bool) :
    bit a * bit b = bit b * bit a := Int.mul_comm _ _

theorem older_synthesis_auxiliary_pair_duplicate_example :
    ((∑ _i : Fin 2, ∑ _j : Fin 2, bit true * bit true) : Int) = 4 ∧
    ((∑ i : Fin 2, ∑ j : Fin 2,
      if i < j then bit true * bit true else 0) : Int) = 1 := by decide

def olderSynthesisViolation {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    Int := 1 - bit (f x)

def olderSynthesisChosen {n m : Nat} (g : Fin m → Assignment n → Bool)
    (x : Assignment n) : Assignment m := fun k => g k x

def olderSynthesisPrescribedRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  (∀ x, olderSynthesisViolation f x = 0 →
    olderSynthesisFeatureDot q x (olderSynthesisChosen g x) = olderSynthesisViolation f x) ∧
  (∀ x, olderSynthesisViolation f x ≠ 0 →
    -olderSynthesisFeatureDot q x (olderSynthesisChosen g x) ≤ -olderSynthesisViolation f x)

theorem older_synthesis_chosen_coordinate {n m : Nat}
    (g : Fin m → Assignment n → Bool) (x : Assignment n) (k : Fin m) :
    olderSynthesisChosen g x k = g k x := rfl

theorem older_synthesis_violation_zero_iff {n : Nat}
    (f : Assignment n → Bool) (x : Assignment n) :
    olderSynthesisViolation f x = 0 ↔ f x = true := by
  cases h : f x <;> simp [olderSynthesisViolation, bit, h]

theorem older_synthesis_violation_nonzero_iff {n : Nat}
    (f : Assignment n → Bool) (x : Assignment n) :
    olderSynthesisViolation f x ≠ 0 ↔ f x = false := by
  cases h : f x <;> simp [olderSynthesisViolation, bit, h]

theorem older_synthesis_violation_values {n : Nat}
    (f : Assignment n → Bool) (x : Assignment n) :
    olderSynthesisViolation f x = 0 ∨ olderSynthesisViolation f x = 1 := by
  cases h : f x <;> simp [olderSynthesisViolation, bit, h]

theorem older_synthesis_signed_feature_row {n m : Nat} (q : Quadratic (n + m))
    (x : Assignment n) (s : Assignment m) (v : Int) :
    -olderSynthesisFeatureDot q x s ≤ -v ↔ v ≤ q.eval (olderSynthesisJoin x s) := by
  rw [older_synthesis_feature_dot_eval]
  omega

theorem older_synthesis_prescribed_rows_components {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) :
    olderSynthesisPrescribedRows q f g ↔
      (∀ x, f x = true → q.eval (olderSynthesisJoin x (olderSynthesisChosen g x)) = 0) ∧
      (∀ x, f x = false → 1 ≤ q.eval (olderSynthesisJoin x (olderSynthesisChosen g x))) := by
  unfold olderSynthesisPrescribedRows
  simp_rw [older_synthesis_violation_zero_iff, older_synthesis_violation_nonzero_iff,
    older_synthesis_signed_feature_row, older_synthesis_feature_dot_eval]
  constructor
  · rintro ⟨he, hu⟩
    constructor
    · intro x hx
      simpa [olderSynthesisViolation, bit, hx] using he x hx
    · intro x hx
      simpa [olderSynthesisViolation, bit, hx] using hu x hx
  · rintro ⟨he, hu⟩
    constructor
    · intro x hx
      simpa [olderSynthesisViolation, bit, hx] using he x hx
    · intro x hx
      simpa [olderSynthesisViolation, bit, hx] using hu x hx

theorem older_synthesis_prescribed_zero_iff {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool)
    (h : olderSynthesisPrescribedRows q f g) (x : Assignment n) :
    q.eval (olderSynthesisJoin x (olderSynthesisChosen g x)) = 0 ↔ f x = true := by
  obtain ⟨he, hu⟩ := (older_synthesis_prescribed_rows_components q f g).mp h
  constructor
  · intro hz
    cases hx : f x
    · have hbad := hu x hx
      omega
    · rfl
  · exact he x

theorem older_synthesis_truth_table_index (n : Nat) :
    (∀ x y : Assignment n, binaryEncode n x = binaryEncode n y → x = y) ∧
    (∀ i : Fin (2 ^ n), ∃ x, binaryEncode n x = i) := binaryEncode_bijective n

theorem older_synthesis_binary_place_values (n : Nat) (x : Assignment n) :
    (∑ j : Fin n, 2 ^ j.val * natBit (x j)) = binaryValue n x := by
  induction n with
  | zero => simp [binaryValue]
  | succ n ih =>
    rw [Fin.sum_univ_succ]
    simp only [Fin.val_zero, Nat.pow_zero, Nat.one_mul, Fin.val_succ, Nat.pow_succ]
    simp_rw [Nat.mul_right_comm (2 ^ _) 2]
    rw [← Finset.sum_mul]
    rw [ih (fun j => x j.succ)]
    simp [binaryValue, Nat.mul_comm]

def olderSynthesisTruthIndex {n : Nat} (x : Assignment n) : Nat :=
  binaryValue n x + 1

theorem older_synthesis_one_based_index {n : Nat} (x : Assignment n) :
    1 ≤ olderSynthesisTruthIndex x ∧ olderSynthesisTruthIndex x ≤ 2 ^ n ∧
    olderSynthesisTruthIndex x - 1 = ∑ j : Fin n, 2 ^ j.val * natBit (x j) := by
  have hb := binaryValue_bound n x
  rw [older_synthesis_binary_place_values]
  unfold olderSynthesisTruthIndex
  omega

theorem older_synthesis_one_based_index_bijective (n : Nat) :
    (∀ x y : Assignment n, olderSynthesisTruthIndex x = olderSynthesisTruthIndex y → x = y) ∧
    (∀ i : Nat, 1 ≤ i → i ≤ 2 ^ n → ∃ x : Assignment n, olderSynthesisTruthIndex x = i) := by
  constructor
  · intro x y h
    apply binaryValue_injective n x y
    unfold olderSynthesisTruthIndex at h
    omega
  · intro i hlo hhi
    have hb : i - 1 < 2 ^ n := by omega
    obtain ⟨x, hx⟩ := binaryValue_covers n (i - 1) hb
    refine ⟨x, ?_⟩
    unfold olderSynthesisTruthIndex
    omega

end CryptoQUBO
