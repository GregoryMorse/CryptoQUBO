module
public import CryptoQUBO.OlderSubstitutionUse
public import CryptoQUBO.OlderSynthesisAlternatives
public import Mathlib.Tactic.Ring
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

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

theorem older_joint_signed_flip (c : Int) (s mask : Bool) :
    c * bit (Bool.xor mask s) =
      (if mask then c else 0) + (if mask then -1 else 1) * (c * bit s) := by
  cases mask <;> cases s <;> simp [bit]

theorem older_joint_cubic_flip (c : Int) (s t a b : Bool) :
    c * bit (Bool.xor a s) * bit (Bool.xor b t) =
      (if a && b then c else 0) +
      (if a then -1 else 1) * (if b then -1 else 1) * (c * bit s * bit t) +
      (if b then (if a then -1 else 1) * (c * bit s) else 0) +
      (if a then (if b then -1 else 1) * (c * bit t) else 0) := by
  cases a <;> cases b <;> cases s <;> cases t <;> simp [bit]

theorem older_joint_products_preserve_cubic_flip (C c st cs ct cst : Int)
    (s t both a b : Bool) (hl : -C ≤ c) (hu : c ≤ C)
    (hf : bit both ≤ bit s ∧ bit both ≤ bit t ∧ bit s+bit t-1 ≤ bit both)
    (hs : OlderJointMcCormick C c cs s) (ht : OlderJointMcCormick C c ct t)
    (hp : OlderJointMcCormick C c cst both) (hst : st = bit s * bit t) :
    c * bit (Bool.xor a s) * bit (Bool.xor b t) =
      (if a && b then c else 0) +
      (if a then -1 else 1) * (if b then -1 else 1) * cst +
      (if b then (if a then -1 else 1) * cs else 0) +
      (if a then (if b then -1 else 1) * ct else 0) ∧ c*st=cst := by
  have he : both = (s && t) := (older_synthesis_fortet_exact s t both).mp hf
  have hcs := (older_synthesis_mccormick_exact s c cs C hl hu).mp hs
  have hct := (older_synthesis_mccormick_exact t c ct C hl hu).mp ht
  have hcst := (older_synthesis_mccormick_exact both c cst C hl hu).mp hp
  rw [he,older_joint_bit_and] at hcst
  rw [hcs,hct,hcst,hst]
  constructor
  · simpa only [mul_assoc] using older_joint_cubic_flip c s t a b
  · ring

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

theorem older_joint_products_unique {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (table : OlderSubstitutionTableIndex n m → Bool)
    (v : OlderJointProducts n m) (hv : olderJointProductRows C q table v) :
    v = olderJointCanonicalProducts q table := by
  obtain ⟨ha,hc,hs,hp⟩ := (older_joint_product_rows_exact C q hq table v).mp hv
  have he := older_joint_canonical_exact q table
  cases v
  congr 1
  · funext x mask p
    exact ha x mask p
  · funext x mask i j
    exact hc x mask i j
  · funext x mask j
    exact hs x mask j
  · funext x mask p
    exact (hp x mask p).trans (he.2.2.2 x mask p).symm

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
  rw [← older_synthesis_feature_dot_eval]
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

theorem older_joint_no_solution_iff {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (¬ ∃ q : Quadratic (n+m), ∃ table : OlderSubstitutionTableIndex n m → Bool,
      ∃ v : OlderJointProducts n m, olderJointLinearModel C q f table v) ↔
    (¬ ∃ q : Quadratic (n+m), OlderSynthesisCoefficientBox C q ∧
      Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x => f x=true)) :=
  not_congr (older_joint_bounded_encoding_complete C f)

end CryptoQUBO
