module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.List.OfFn
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO
open scoped BigOperators

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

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

def olderSynthesisMaskFlip {m : Nat} (mask chosen : Assignment m) : Assignment m :=
  fun i => Bool.xor (mask i) (chosen i)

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

def olderSynthesisAlternativeRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  ∀ x mask, mask ≠ (fun _ => false) →
    -olderSynthesisFeatureDot q x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x)) ≤
      -olderSynthesisViolation f x

def olderSynthesisCompleteRows {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) : Prop :=
  olderSynthesisPrescribedRows q f g ∧ olderSynthesisAlternativeRows q f g

private theorem evalFeatures {n m : Nat} (q : Quadratic (n + m))
    (x : Assignment n) (s : Assignment m) :
    q.eval (olderSynthesisJoin x s) = olderSynthesisFeatureDot q x s := by
  have forward (i : Fin n) (j : Fin m) : i.val < n + j.val :=
    Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right n j.val)
  have backward (i : Fin m) (j : Fin n) : ¬ n + i.val < j.val :=
    Nat.not_lt_of_ge (Nat.le_trans (Nat.le_of_lt j.isLt) (Nat.le_add_right n i.val))
  simp only [Quadratic.eval, List.sum_ofFn]
  rw [Fin.sum_univ_add, Fin.sum_univ_add]
  simp_rw [Fin.sum_univ_add]
  simp only [olderSynthesisJoin, Fin.append_left, Fin.append_right, Fin.val_castAdd,
    Fin.val_natAdd, forward, backward, ↓reduceIte, Nat.add_lt_add_iff_left,
    Finset.sum_add_distrib, Finset.sum_const_zero, olderSynthesisFeatureDot, Fin.lt_def]
  omega

private theorem signedRow {n m : Nat} (q : Quadratic (n + m))
    (x : Assignment n) (s : Assignment m) (v : Int) :
    -olderSynthesisFeatureDot q x s ≤ -v ↔ v ≤ q.eval (olderSynthesisJoin x s) := by
  rw [evalFeatures]
  exact Int.neg_le_neg_iff

private theorem maskFor {m : Nat} (target chosen : Assignment m) (hd : target ≠ chosen) :
    ∃ mask, mask ≠ (fun _ => false) ∧ olderSynthesisMaskFlip mask chosen = target := by
  let mask : Assignment m := fun i => Bool.xor (target i) (chosen i)
  have reaches : olderSynthesisMaskFlip mask chosen = target := by
    funext i
    change Bool.xor (Bool.xor (target i) (chosen i)) (chosen i) = target i
    cases target i <;> cases chosen i <;> rfl
  refine ⟨mask, ?_, reaches⟩
  intro hm
  rw [hm] at reaches
  apply hd
  calc
    target = olderSynthesisMaskFlip (fun _ => false) chosen := reaches.symm
    _ = chosen := by
      funext i
      change Bool.xor false (chosen i) = chosen i
      cases chosen i <;> rfl

private theorem violationZero {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    olderSynthesisViolation f x = 0 ↔ f x = true := by
  cases h : f x <;> simp [olderSynthesisViolation, bit, h]

private theorem rowsIff {n m : Nat} (q : Quadratic (n + m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) :
    olderSynthesisCompleteRows q f g ↔
      (∀ x, f x = true → q.eval (olderSynthesisJoin x (olderSynthesisChosen g x)) = 0) ∧
      (∀ x s, olderSynthesisViolation f x ≤ q.eval (olderSynthesisJoin x s)) := by
  classical
  constructor
  · rintro ⟨⟨hz, hr⟩, ha⟩
    constructor
    · intro x hx
      have hv := (violationZero f x).mpr hx
      rw [evalFeatures, hz x hv, hv]
    · intro x s
      by_cases hs : s = olderSynthesisChosen g x
      · rw [hs]
        by_cases hv : olderSynthesisViolation f x = 0
        · rw [evalFeatures, hz x hv]
        · exact (signedRow q x _ _).mp (hr x hv)
      · obtain ⟨mask, hn, he⟩ := maskFor s _ hs
        have hb := (signedRow q x _ _).mp (ha x mask hn)
        simpa only [he] using hb
  · rintro ⟨hz, hb⟩
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · intro x hv
      rw [← evalFeatures, hz x ((violationZero f x).mp hv), hv]
    · intro x _
      exact (signedRow q x _ _).mpr (hb x _)
    · intro x mask _
      exact (signedRow q x _ _).mpr (hb x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x)))

theorem older_synthesis_complete_rows_exist_iff {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool) :
    (∃ g : Fin m → Assignment n → Bool, olderSynthesisCompleteRows q f g) ↔
      Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x = true) := by
  classical
  constructor
  · rintro ⟨g, hg⟩
    obtain ⟨zero, bound⟩ := (rowsIff q f g).mp hg
    refine ⟨?_, ?_⟩
    · intro x s
      have hv : 0 ≤ olderSynthesisViolation f x := by
        cases h : f x <;> simp [olderSynthesisViolation, bit, h]
      exact Int.le_trans hv (bound x s)
    · intro x
      constructor
      · rintro ⟨s, hs⟩
        cases h : f x
        · have hb := bound x s
          simp [olderSynthesisViolation, bit, h, hs] at hb
        · rfl
      · intro h
        exact ⟨olderSynthesisChosen g x, zero x h⟩
  · intro encoding
    let witness (x : Assignment n) : Assignment m :=
      if hx : f x = true then Classical.choose ((encoding.zero_iff x).mpr hx) else fun _ => false
    refine ⟨fun i x => witness x i, (rowsIff q f _).mpr ⟨?_, ?_⟩⟩
    · intro x hx
      change q.eval (olderSynthesisJoin x
        (if hp : f x = true then Classical.choose ((encoding.zero_iff x).mpr hp)
          else fun _ => false)) = 0
      rw [dif_pos hx]
      exact Classical.choose_spec ((encoding.zero_iff x).mpr hx)
    · intro x s
      have hn := encoding.nonnegative x s
      cases h : f x
      · have hz : q.eval (olderSynthesisJoin x s) ≠ 0 := by
          intro he
          have yes := (encoding.zero_iff x).mp ⟨s, he⟩
          simp [h] at yes
        have hp : 1 ≤ q.eval (olderSynthesisJoin x s) := by omega
        simpa [olderSynthesisViolation, bit, h] using hp
      · simpa [olderSynthesisViolation, bit, h] using hn

theorem older_synthesis_bounded_rows_feasible_iff {n m : Nat}
    (within : Quadratic (n + m) → Prop) (f : Assignment n → Bool) :
    (∃ q, within q ∧ ∃ g : Fin m → Assignment n → Bool,
      olderSynthesisCompleteRows q f g) ↔
    ∃ q, within q ∧ Encodes (fun x s => q.eval (olderSynthesisJoin x s))
      (fun x => f x = true) := by
  simp only [older_synthesis_complete_rows_exist_iff]

end CryptoQUBO
