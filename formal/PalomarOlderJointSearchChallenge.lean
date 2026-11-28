module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.List.OfFn
public import Mathlib.Tactic.Ring

/-! Fortet rows fix the conjunction bits, and the bounded McCormick rows then
fix the coefficient products. The resulting energy is the quadratic
evaluation on the selected substitution with every Boolean mask.
The zero mask provides a satisfying witness. Conversely, an encoding
provides a substitution table by choosing one zero witness per true input. -/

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
  q.constant + @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int)
    (List.ofFn fun i => q.linear i * bit (x i)) +
    @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int) (List.ofFn fun i =>
      @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int) (List.ofFn fun j =>
        if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0))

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

theorem older_synthesis_complete_rows_components {n m : Nat} (q : Quadratic (n + m))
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
    obtain ⟨zero, bound⟩ := (older_synthesis_complete_rows_components q f g).mp hg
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
    refine ⟨fun i x => witness x i, (older_synthesis_complete_rows_components q f _).mpr ⟨?_, ?_⟩⟩
    · intro x hx
      change q.eval (olderSynthesisJoin x
        (if hp : f x = true then Classical.choose ((encoding.zero_iff x).mpr hp)
          else fun _ => false)) = 0
      rw [dite_eq_left hx]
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

theorem older_synthesis_complete_rows_encode {n m : Nat}
    (q : Quadratic (n + m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) (h : olderSynthesisCompleteRows q f g) :
    Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x = true) :=
  (older_synthesis_complete_rows_exist_iff q f).mp ⟨g, h⟩

abbrev OlderSynthesisNonconstantSlot (t : Nat) :=
  Fin t ⊕ {p : Fin t × Fin t // p.1 < p.2}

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

abbrev OlderSubstitutionTableIndex (n m : Nat) := Assignment n × Fin m

def olderSubstitutionTable {n m : Nat} (g : Fin m → Assignment n → Bool) :
    OlderSubstitutionTableIndex n m → Bool := fun p => g p.2 p.1

def olderSubstitutionFunctions {n m : Nat} (table : OlderSubstitutionTableIndex n m → Bool) :
    Fin m → Assignment n → Bool := fun k x => table (x,k)

theorem older_substitution_table_functions_inverse {n m : Nat}
    (g : Fin m → Assignment n → Bool) :
    olderSubstitutionFunctions (olderSubstitutionTable g) = g := rfl

theorem older_synthesis_fortet_exact (a b s : Bool) :
    (bit s≤bit a ∧ bit s≤bit b ∧ bit a+bit b-1≤bit s) ↔ s=(a&&b) := by
  cases a <;> cases b <;> cases s <;> decide

theorem older_synthesis_mccormick_exact (s : Bool) (c w C : Int)
    (hl : -C≤c) (hu : c≤C) :
    (-w-C*bit s≤0 ∧ -w+C*bit s+c≤C ∧
      w-C*bit s≤0 ∧ w+C*bit s-c≤C) ↔ w=c*bit s := by
  cases s <;> simp [bit] <;> omega

theorem older_synthesis_mask_surjective {m : Nat} (chosen target : Assignment m) :
    ∃ mask, olderSynthesisMaskFlip mask chosen=target := by
  refine ⟨olderSynthesisMaskFlip target chosen,?_⟩
  funext i
  change Bool.xor (Bool.xor (target i) (chosen i)) (chosen i)=target i
  cases target i <;> cases chosen i <;> rfl

abbrev OlderJointPair (m : Nat) := {p : Fin m × Fin m // p.1 < p.2}

def olderJointBits {n m : Nat} (table : OlderSubstitutionTableIndex n m → Bool)
    (x : Assignment n) (mask : Assignment m) : Assignment m :=
  olderSynthesisMaskFlip mask (fun j => table (x,j))

structure OlderJointProducts (n m : Nat) where
  conjunction : Assignment n → Assignment m → OlderJointPair m → Bool
  cross : Assignment n → Assignment m → Fin n → Fin m → Int
  linear : Assignment n → Assignment m → Fin m → Int
  pair : Assignment n → Assignment m → OlderJointPair m → Int

def OlderJointMcCormick (C c w : Int) (s : Bool) : Prop :=
  -w-C*bit s ≤ 0 ∧ -w+C*bit s+c ≤ C ∧
    w-C*bit s ≤ 0 ∧ w+C*bit s-c ≤ C

def olderJointProductRows {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (table : OlderSubstitutionTableIndex n m → Bool) (v : OlderJointProducts n m) : Prop :=
  (∀ x mask p,
    bit (v.conjunction x mask p) ≤ bit (olderJointBits table x mask p.1.1) ∧
    bit (v.conjunction x mask p) ≤ bit (olderJointBits table x mask p.1.2) ∧
    bit (olderJointBits table x mask p.1.1) + bit (olderJointBits table x mask p.1.2)-1 ≤
      bit (v.conjunction x mask p)) ∧
  (∀ x mask i j, OlderJointMcCormick C (q.pair (i.castAdd m) (j.natAdd n))
    (v.cross x mask i j) (olderJointBits table x mask j)) ∧
  (∀ x mask j, OlderJointMcCormick C (q.linear (j.natAdd n))
    (v.linear x mask j) (olderJointBits table x mask j)) ∧
  (∀ x mask p, OlderJointMcCormick C (q.pair (p.1.1.natAdd n) (p.1.2.natAdd n))
    (v.pair x mask p) (v.conjunction x mask p))

def olderJointCanonicalProducts {n m : Nat} (q : Quadratic (n+m))
    (table : OlderSubstitutionTableIndex n m → Bool) : OlderJointProducts n m where
  conjunction x mask p := olderJointBits table x mask p.1.1 && olderJointBits table x mask p.1.2
  cross x mask i j := q.pair (i.castAdd m) (j.natAdd n) * bit (olderJointBits table x mask j)
  linear x mask j := q.linear (j.natAdd n) * bit (olderJointBits table x mask j)
  pair x mask p := q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) *
    bit (olderJointBits table x mask p.1.1 && olderJointBits table x mask p.1.2)

def olderJointExactProducts {n m : Nat} (q : Quadratic (n+m))
    (table : OlderSubstitutionTableIndex n m → Bool) (v : OlderJointProducts n m) : Prop :=
  (∀ x mask p, v.conjunction x mask p =
    (olderJointBits table x mask p.1.1 && olderJointBits table x mask p.1.2)) ∧
  (∀ x mask i j, v.cross x mask i j =
    q.pair (i.castAdd m) (j.natAdd n) * bit (olderJointBits table x mask j)) ∧
  (∀ x mask j, v.linear x mask j =
    q.linear (j.natAdd n) * bit (olderJointBits table x mask j)) ∧
  (∀ x mask p, v.pair x mask p =
    q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) *
      bit (olderJointBits table x mask p.1.1) * bit (olderJointBits table x mask p.1.2))

theorem older_joint_bit_and (a b : Bool) : bit (a && b) = bit a * bit b := by
  cases a <;> cases b <;> rfl

theorem older_joint_mccormick_exact (C c w : Int) (s : Bool)
    (hl : -C ≤ c) (hu : c ≤ C) : OlderJointMcCormick C c w s ↔ w=c*bit s :=
  older_synthesis_mccormick_exact s c w C hl hu

theorem older_joint_product_rows_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q)
    (table : OlderSubstitutionTableIndex n m → Bool) (v : OlderJointProducts n m) :
    olderJointProductRows C q table v ↔ olderJointExactProducts q table v := by
  obtain ⟨hl,hp,_⟩ := (older_synthesis_box_components C q).mp hq
  have crossBound : ∀ i : Fin n, ∀ j : Fin m,
      -C ≤ q.pair (i.castAdd m) (j.natAdd n) ∧ q.pair (i.castAdd m) (j.natAdd n) ≤ C := by
    intro i j
    exact hp _ _ (by simp only [Fin.lt_def,Fin.val_castAdd,Fin.val_natAdd]; omega)
  have pairBound : ∀ p : OlderJointPair m,
      -C ≤ q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) ∧
        q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) ≤ C := by
    intro p
    exact hp _ _ (by simpa only [Fin.lt_def,Fin.val_natAdd,Nat.add_lt_add_iff_left] using p.2)
  constructor
  · rintro ⟨ha,hc,hs,hp'⟩
    have ha' : ∀ x mask p, v.conjunction x mask p =
        (olderJointBits table x mask p.1.1 && olderJointBits table x mask p.1.2) :=
      fun x mask p => (older_synthesis_fortet_exact _ _ _).mp (ha x mask p)
    refine ⟨ha',?_,?_,?_⟩
    · intro x mask i j
      exact (older_joint_mccormick_exact _ _ _ _ (crossBound i j).1 (crossBound i j).2).mp (hc x mask i j)
    · intro x mask j
      exact (older_joint_mccormick_exact _ _ _ _ (hl _).1 (hl _).2).mp (hs x mask j)
    · intro x mask p
      have h := (older_joint_mccormick_exact _ _ _ _ (pairBound p).1 (pairBound p).2).mp (hp' x mask p)
      simpa only [ha' x mask p,older_joint_bit_and,mul_assoc] using h
  · rintro ⟨ha,hc,hs,hp'⟩
    refine ⟨?_,?_,?_,?_⟩
    · intro x mask p
      exact (older_synthesis_fortet_exact _ _ _).mpr (ha x mask p)
    · intro x mask i j
      exact (older_joint_mccormick_exact _ _ _ _ (crossBound i j).1 (crossBound i j).2).mpr (hc x mask i j)
    · intro x mask j
      exact (older_joint_mccormick_exact _ _ _ _ (hl _).1 (hl _).2).mpr (hs x mask j)
    · intro x mask p
      apply (older_joint_mccormick_exact _ _ _ _ (pairBound p).1 (pairBound p).2).mpr
      simpa only [ha x mask p,older_joint_bit_and,mul_assoc] using hp' x mask p

theorem older_joint_canonical_exact {n m : Nat} (q : Quadratic (n+m))
    (table : OlderSubstitutionTableIndex n m → Bool) :
    olderJointExactProducts q table (olderJointCanonicalProducts q table) := by
  refine ⟨fun _ _ _ => rfl,fun _ _ _ _ => rfl,fun _ _ _ => rfl,?_⟩
  intro x mask p
  simp only [olderJointCanonicalProducts,older_joint_bit_and,mul_assoc]

theorem older_joint_canonical_rows {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (table : OlderSubstitutionTableIndex n m → Bool) :
    olderJointProductRows C q table (olderJointCanonicalProducts q table) :=
  (older_joint_product_rows_exact C q hq table _).mpr (older_joint_canonical_exact q table)

def olderJointLinearEnergy {n m : Nat} (q : Quadratic (n+m))
    (v : OlderJointProducts n m) (x : Assignment n) (mask : Assignment m) : Int :=
  (∑ i : Fin n, q.linear (i.castAdd m) * bit (x i)) +
  (∑ i : Fin n, ∑ j : Fin n,
    if i < j then q.pair (i.castAdd m) (j.castAdd m) * bit (x i) * bit (x j) else 0) +
  (∑ i : Fin n, ∑ j : Fin m, bit (x i) * v.cross x mask i j) +
  (∑ j : Fin m, v.linear x mask j) +
  (∑ i : Fin m, ∑ j : Fin m, if h : i < j then v.pair x mask ⟨(i,j),h⟩ else 0) +
  q.constant

theorem older_joint_linear_energy_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (table : OlderSubstitutionTableIndex n m → Bool)
    (v : OlderJointProducts n m) (hv : olderJointProductRows C q table v)
    (x : Assignment n) (mask : Assignment m) :
    olderJointLinearEnergy q v x mask =
      q.eval (olderSynthesisJoin x (olderJointBits table x mask)) := by
  obtain ⟨_,hc,hs,hp⟩ := (older_joint_product_rows_exact C q hq table v).mp hv
  rw [evalFeatures]
  unfold olderJointLinearEnergy olderSynthesisFeatureDot
  simp only [hc,hs,hp]
  have cross : ∀ i : Fin n, ∀ j : Fin m,
      bit (x i) * (q.pair (i.castAdd m) (j.natAdd n) * bit (olderJointBits table x mask j)) =
        q.pair (i.castAdd m) (j.natAdd n) * bit (x i) * bit (olderJointBits table x mask j) := by
    intro i j
    ring
  simp only [cross,dite_eq_ite]

def olderJointSemanticRows {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (v : OlderJointProducts n m) : Prop :=
  (∀ x, f x=true → olderJointLinearEnergy q v x (fun _ => false)=0) ∧
  (∀ x mask, olderSynthesisViolation f x ≤ olderJointLinearEnergy q v x mask)

def olderJointLinearModel {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (f : Assignment n → Bool) (table : OlderSubstitutionTableIndex n m → Bool)
    (v : OlderJointProducts n m) : Prop :=
  OlderSynthesisCoefficientBox C q ∧ olderJointProductRows C q table v ∧
    olderJointSemanticRows q f v

theorem older_joint_zero_mask {n m : Nat} (table : OlderSubstitutionTableIndex n m → Bool)
    (x : Assignment n) :
    olderJointBits table x (fun _ => false) = olderSynthesisChosen (olderSubstitutionFunctions table) x := by
  funext j
  simp [olderJointBits,olderSynthesisMaskFlip,olderSynthesisChosen,olderSubstitutionFunctions]

theorem older_joint_masks_surjective {n m : Nat} (table : OlderSubstitutionTableIndex n m → Bool)
    (x : Assignment n) (s : Assignment m) : ∃ mask, olderJointBits table x mask=s :=
  older_synthesis_mask_surjective (fun j => table (x,j)) s

theorem older_joint_semantic_rows_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (f : Assignment n → Bool)
    (table : OlderSubstitutionTableIndex n m → Bool) (v : OlderJointProducts n m)
    (hv : olderJointProductRows C q table v) :
    olderJointSemanticRows q f v ↔
      olderSynthesisCompleteRows q f (olderSubstitutionFunctions table) := by
  rw [older_synthesis_complete_rows_components]
  constructor
  · rintro ⟨hg,hl⟩
    constructor
    · intro x hx
      have h := hg x hx
      rwa [older_joint_linear_energy_exact C q hq table v hv,older_joint_zero_mask] at h
    · intro x s
      obtain ⟨mask,hm⟩ := older_joint_masks_surjective table x s
      have h := hl x mask
      rwa [older_joint_linear_energy_exact C q hq table v hv,hm] at h
  · rintro ⟨hg,hl⟩
    constructor
    · intro x hx
      rw [older_joint_linear_energy_exact C q hq table v hv,older_joint_zero_mask]
      exact hg x hx
    · intro x mask
      rw [older_joint_linear_energy_exact C q hq table v hv]
      exact hl x _

theorem older_joint_model_reconstruction {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (f : Assignment n → Bool) (table : OlderSubstitutionTableIndex n m → Bool)
    (v : OlderJointProducts n m) (h : olderJointLinearModel C q f table v) :
    OlderSynthesisCoefficientBox C q ∧ olderSynthesisCompleteRows q f (olderSubstitutionFunctions table) :=
  ⟨h.1,(older_joint_semantic_rows_exact C q h.1 f table v h.2.1).mp h.2.2⟩

theorem older_joint_model_construction {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool)
    (hq : OlderSynthesisCoefficientBox C q) (hg : olderSynthesisCompleteRows q f g) :
    olderJointLinearModel C q f (olderSubstitutionTable g)
      (olderJointCanonicalProducts q (olderSubstitutionTable g)) := by
  have hp := older_joint_canonical_rows C q hq (olderSubstitutionTable g)
  refine ⟨hq,hp,(older_joint_semantic_rows_exact C q hq f _ _ hp).mpr ?_⟩
  simpa only [older_substitution_table_functions_inverse] using hg

theorem older_joint_bounded_search_complete {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ q : Quadratic (n+m), ∃ table : OlderSubstitutionTableIndex n m → Bool,
      ∃ v : OlderJointProducts n m, olderJointLinearModel C q f table v) ↔
    (∃ q : Quadratic (n+m), ∃ g : Fin m → Assignment n → Bool,
      OlderSynthesisCoefficientBox C q ∧ olderSynthesisCompleteRows q f g) := by
  constructor
  · rintro ⟨q,table,v,h⟩
    exact ⟨q,olderSubstitutionFunctions table,older_joint_model_reconstruction C q f table v h⟩
  · rintro ⟨q,g,hq,hg⟩
    exact ⟨q,olderSubstitutionTable g,olderJointCanonicalProducts q (olderSubstitutionTable g),
      older_joint_model_construction C q f g hq hg⟩

theorem older_joint_model_encodes {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (f : Assignment n → Bool) (table : OlderSubstitutionTableIndex n m → Bool)
    (v : OlderJointProducts n m) (h : olderJointLinearModel C q f table v) :
    Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x=true) :=
  older_synthesis_complete_rows_encode q f _ (older_joint_model_reconstruction C q f table v h).2

theorem older_joint_encoding_has_chosen_rows {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool)
    (h : Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x=true)) :
    ∃ g : Fin m → Assignment n → Bool, olderSynthesisCompleteRows q f g := by
  classical
  let chosen : Assignment n → Assignment m := fun x =>
    if hx : f x=true then Classical.choose ((h.zero_iff x).mpr hx) else fun _ => false
  let g : Fin m → Assignment n → Bool := fun j x => chosen x j
  refine ⟨g,(older_synthesis_complete_rows_components q f g).mpr ⟨?_,?_⟩⟩
  · intro x hx
    have he : olderSynthesisChosen g x = chosen x := rfl
    rw [he]
    simpa only [chosen,dite_eq_left hx] using Classical.choose_spec ((h.zero_iff x).mpr hx)
  · intro x s
    have hn := h.nonnegative x s
    cases hx : f x with
    | true => simpa [olderSynthesisViolation,bit,hx] using hn
    | false =>
      have hz : q.eval (olderSynthesisJoin x s) ≠ 0 := by
        intro he
        have hf := (h.zero_iff x).mp ⟨s,he⟩
        simp [hx] at hf
      simp only [olderSynthesisViolation,bit,hx,Bool.false_eq_true,↓reduceIte,sub_zero]
      omega

theorem older_joint_bounded_encoding_complete {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ q : Quadratic (n+m), ∃ table : OlderSubstitutionTableIndex n m → Bool,
      ∃ v : OlderJointProducts n m, olderJointLinearModel C q f table v) ↔
    (∃ q : Quadratic (n+m), OlderSynthesisCoefficientBox C q ∧
      Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x=true)) := by
  rw [older_joint_bounded_search_complete]
  constructor
  · rintro ⟨q,g,hq,hg⟩
    exact ⟨q,hq,older_synthesis_complete_rows_encode q f g hg⟩
  · rintro ⟨q,hq,he⟩
    obtain ⟨g,hg⟩ := older_joint_encoding_has_chosen_rows q f he
    exact ⟨q,g,hq,hg⟩

end CryptoQUBO
