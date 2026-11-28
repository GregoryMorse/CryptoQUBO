module
public import CryptoQUBO.OlderJointSubstitutionSearch
public import Mathlib.Logic.Equiv.Fin.Basic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def olderPackedBundleOriginal (n m : Nat) : Nat := (2^n/2)*m*(2+n)
def olderPackedBundleCorrected (n m : Nat) : Nat := (2^n/2)*m*n+2^n*m

theorem older_packed_bundle_positive_arity (n m : Nat) (hn : 0<n) :
    olderPackedBundleOriginal n m=olderPackedBundleCorrected n m := by
  obtain ⟨k,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : n≠0)
  simp only [olderPackedBundleOriginal,olderPackedBundleCorrected,Nat.pow_succ]
  rw [Nat.mul_div_cancel _ (by decide : 0<2)]
  ring

theorem older_packed_bundle_zero_arity (m : Nat) :
    olderPackedBundleOriginal 0 m=0 ∧ olderPackedBundleCorrected 0 m=m := by
  simp [olderPackedBundleOriginal,olderPackedBundleCorrected]

theorem older_packed_original_bundle_missing (m : Nat) (hm : 0<m) :
    olderPackedBundleOriginal 0 m<olderPackedBundleCorrected 0 m := by
  simpa [olderPackedBundleOriginal,olderPackedBundleCorrected] using hm

theorem older_packed_table_flat_index {r m : Nat} (row : Fin r) (j : Fin m) :
    (finProdFinEquiv (row,j)).val=row.val*m+j.val := by
  simp [finProdFinEquiv,Nat.mul_comm,Nat.add_comm]

theorem older_packed_table_index_inverse {r m : Nat} (row : Fin r) (j : Fin m) :
    finProdFinEquiv.symm (finProdFinEquiv (row,j))=(row,j) := Equiv.symm_apply_apply _ _

theorem older_packed_table_index_onto (r m : Nat) (k : Fin (r*m)) :
    ∃ row : Fin r, ∃ j : Fin m, finProdFinEquiv (row,j)=k :=
  ⟨(finProdFinEquiv.symm k).1,(finProdFinEquiv.symm k).2,Equiv.apply_symm_apply _ _⟩

theorem older_packed_mixed_coefficient_index {n m : Nat} (j : Fin m) (i : Fin n) :
    (finProdFinEquiv (j,i)).val=n*j.val+i.val := by
  simp [finProdFinEquiv,Nat.add_comm]

abbrev OlderPackedActive (n : Nat) := {p : Assignment n × Fin n // p.1 p.2=true}

theorem older_packed_fixed_true_assignment_card (n : Nat) (i : Fin (n+1)) :
    Fintype.card {x : Assignment (n+1) // x i=true}=2^n := by
  let e : {x : Assignment (n+1) // x i=true} ≃ Assignment n := {
    toFun := fun x => i.removeNth x.1
    invFun := fun x => ⟨i.insertNth true x,by simp⟩
    left_inv := by
      intro x
      apply Subtype.ext
      change i.insertNth true (i.removeNth x.1)=x.1
      simpa only [x.2] using Fin.insertNth_self_removeNth i x.1
    right_inv := fun _ => Fin.removeNth_insertNth _ _ _ }
  simpa [Assignment] using Fintype.card_congr e

theorem older_packed_active_primary_card (n : Nat) :
    Fintype.card (OlderPackedActive (n+1))=(n+1)*2^n := by
  classical
  let e : OlderPackedActive (n+1) ≃ Σ i : Fin (n+1), {x : Assignment (n+1) // x i=true} := {
    toFun := fun p => ⟨p.1.2,⟨p.1.1,p.2⟩⟩
    invFun := fun p => ⟨(p.2.1,p.1),p.2.2⟩
    left_inv := fun _ => rfl
    right_inv := fun _ => rfl }
  rw [Fintype.card_congr e,Fintype.card_sigma]
  simp [older_packed_fixed_true_assignment_card]

theorem older_packed_active_primary_card_all (n : Nat) :
    Fintype.card (OlderPackedActive n)=(2^n/2)*n := by
  cases n with
  | zero => simp [OlderPackedActive]
  | succ n =>
    rw [older_packed_active_primary_card,Nat.pow_succ,Nat.mul_div_cancel _ (by decide : 0<2)]
    exact Nat.mul_comm _ _

theorem older_packed_cross_coordinate_card (n m : Nat) :
    Fintype.card (OlderPackedActive n × Fin m)=(2^n/2)*n*m := by
  simp [older_packed_active_primary_card_all]

theorem older_packed_corrected_bundle_card (n m : Nat) :
    olderPackedBundleCorrected n m =
      Fintype.card (OlderPackedActive n × Fin m)+Fintype.card (Assignment n × Fin m) := by
  simp only [olderPackedBundleCorrected,Fintype.card_prod,older_packed_active_primary_card_all,
    older_synthesis_auxiliary_assignment_card,Fintype.card_fin]
  ring

theorem older_packed_twice_pair_count (m : Nat) : 2*m.choose 2=m*(m-1) := by
  cases m with
  | zero => simp
  | succ m =>
    simpa [Nat.choose_one_right,Nat.mul_comm] using (Nat.add_one_mul_choose_eq m 1).symm

theorem older_packed_pair_coordinate_card (n m : Nat) :
    Fintype.card (Assignment n × OlderJointPair m)=2^n*m*(m-1)/2 := by
  rw [Fintype.card_prod,older_synthesis_auxiliary_assignment_card]
  have hc : Fintype.card (OlderJointPair m)=m.choose 2 := older_synthesis_distinct_pair_card m
  rw [hc]
  rw [Nat.mul_assoc,← older_packed_twice_pair_count]
  rw [← Nat.mul_assoc,Nat.mul_right_comm (2^n) 2]
  exact (Nat.mul_div_cancel _ (by decide : 0<2)).symm

structure OlderPackedProducts (n m : Nat) where
  conjunction : Assignment n → OlderJointPair m → Bool
  cross : OlderPackedActive n → Fin m → Int
  linear : Assignment n → Fin m → Int
  pair : Assignment n → OlderJointPair m → Int
  left : Assignment n → OlderJointPair m → Int
  right : Assignment n → OlderJointPair m → Int

def olderPackedRows {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) : Prop :=
  (∀ x p, bit (v.conjunction x p)≤bit (g p.1.1 x) ∧
    bit (v.conjunction x p)≤bit (g p.1.2 x) ∧
    bit (g p.1.1 x)+bit (g p.1.2 x)-1≤bit (v.conjunction x p)) ∧
  (∀ p j, OlderJointMcCormick C (q.pair (p.1.2.castAdd m) (j.natAdd n))
    (v.cross p j) (g j p.1.1)) ∧
  (∀ x j, OlderJointMcCormick C (q.linear (j.natAdd n)) (v.linear x j) (g j x)) ∧
  (∀ x p, OlderJointMcCormick C (q.pair (p.1.1.natAdd n) (p.1.2.natAdd n))
    (v.pair x p) (v.conjunction x p)) ∧
  (∀ x p, OlderJointMcCormick C (q.pair (p.1.1.natAdd n) (p.1.2.natAdd n))
    (v.left x p) (g p.1.1 x)) ∧
  (∀ x p, OlderJointMcCormick C (q.pair (p.1.1.natAdd n) (p.1.2.natAdd n))
    (v.right x p) (g p.1.2 x))

def olderPackedExact {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) : Prop :=
  (∀ x p, v.conjunction x p=(g p.1.1 x && g p.1.2 x)) ∧
  (∀ p j, v.cross p j=q.pair (p.1.2.castAdd m) (j.natAdd n)*bit (g j p.1.1)) ∧
  (∀ x j, v.linear x j=q.linear (j.natAdd n)*bit (g j x)) ∧
  (∀ x p, v.pair x p=q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.1 x)*bit (g p.1.2 x)) ∧
  (∀ x p, v.left x p=q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.1 x)) ∧
  (∀ x p, v.right x p=q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.2 x))

def olderPackedCanonical {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) : OlderPackedProducts n m where
  conjunction x p := g p.1.1 x && g p.1.2 x
  cross p j := q.pair (p.1.2.castAdd m) (j.natAdd n)*bit (g j p.1.1)
  linear x j := q.linear (j.natAdd n)*bit (g j x)
  pair x p := q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.1 x)*bit (g p.1.2 x)
  left x p := q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.1 x)
  right x p := q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)*bit (g p.1.2 x)

theorem older_packed_rows_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (g : Fin m → Assignment n → Bool)
    (v : OlderPackedProducts n m) : olderPackedRows C q g v ↔ olderPackedExact q g v := by
  obtain ⟨hl,hp,_⟩ := (older_synthesis_box_components C q).mp hq
  have hc : ∀ p : OlderPackedActive n, ∀ j : Fin m,
      -C≤q.pair (p.1.2.castAdd m) (j.natAdd n) ∧ q.pair (p.1.2.castAdd m) (j.natAdd n)≤C := by
    intro p j
    exact hp _ _ (by simp only [Fin.lt_def,Fin.val_castAdd,Fin.val_natAdd];omega)
  have hh : ∀ p : OlderJointPair m,
      -C≤q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) ∧ q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)≤C := by
    intro p
    exact hp _ _ (by simpa only [Fin.lt_def,Fin.val_natAdd,Nat.add_lt_add_iff_left] using p.2)
  constructor
  · rintro ⟨ha,hc',hl',hp',hs,ht⟩
    have ha' : ∀ x p, v.conjunction x p=(g p.1.1 x && g p.1.2 x) :=
      fun x p => (older_synthesis_fortet_exact _ _ _).mp (ha x p)
    refine ⟨ha',fun p j => (older_joint_mccormick_exact _ _ _ _ (hc p j).1 (hc p j).2).mp (hc' p j),
      fun x j => (older_joint_mccormick_exact _ _ _ _ (hl _).1 (hl _).2).mp (hl' x j),?_,
      fun x p => (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mp (hs x p),
      fun x p => (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mp (ht x p)⟩
    intro x p
    have h := (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mp (hp' x p)
    simpa only [ha' x p,older_joint_bit_and,mul_assoc] using h
  · rintro ⟨ha,hc',hl',hp',hs,ht⟩
    refine ⟨fun x p => (older_synthesis_fortet_exact _ _ _).mpr (ha x p),
      fun p j => (older_joint_mccormick_exact _ _ _ _ (hc p j).1 (hc p j).2).mpr (hc' p j),
      fun x j => (older_joint_mccormick_exact _ _ _ _ (hl _).1 (hl _).2).mpr (hl' x j),?_,
      fun x p => (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mpr (hs x p),
      fun x p => (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mpr (ht x p)⟩
    intro x p
    apply (older_joint_mccormick_exact _ _ _ _ (hh p).1 (hh p).2).mpr
    simpa only [ha x p,older_joint_bit_and,mul_assoc] using hp' x p

theorem older_packed_canonical_exact {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) : olderPackedExact q g (olderPackedCanonical q g) :=
  ⟨fun _ _=>rfl,fun _ _=>rfl,fun _ _=>rfl,fun _ _=>rfl,fun _ _=>rfl,fun _ _=>rfl⟩

theorem older_packed_canonical_rows {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (g : Fin m → Assignment n → Bool) :
    olderPackedRows C q g (olderPackedCanonical q g) :=
  (older_packed_rows_exact C q hq g _).mpr (older_packed_canonical_exact q g)

def olderPackedPairMask (c w u v : Int) (a b : Bool) : Int :=
  (if a && b then c else 0)+(if a != b then -1 else 1)*w+
    (if a && b || b then (if a != b then 1 else -1)*u else 0)+
    (if a && b || a then (if a != b then 1 else -1)*v else 0)

theorem older_packed_pair_mask_exact (c : Int) (s t a b : Bool) :
    olderPackedPairMask c (c*bit s*bit t) (c*bit s) (c*bit t) a b =
      c*bit (Bool.xor a s)*bit (Bool.xor b t) := by
  cases a <;> cases b <;> cases s <;> cases t <;> simp [olderPackedPairMask,bit]

def olderPackedEnergy {n m : Nat} (q : Quadratic (n+m)) (v : OlderPackedProducts n m)
    (x : Assignment n) (mask : Assignment m) : Int :=
  (∑ i : Fin n, q.linear (i.castAdd m)*bit (x i))+
  (∑ i : Fin n, ∑ j : Fin n, if i<j then q.pair (i.castAdd m) (j.castAdd m)*bit (x i)*bit (x j) else 0)+
  (∑ i : Fin n, ∑ j : Fin m, if h : x i=true then
    (if mask j then q.pair (i.castAdd m) (j.natAdd n) else 0)+
      (if mask j then -1 else 1)*v.cross ⟨(x,i),h⟩ j else 0)+
  (∑ j : Fin m, ((if mask j then q.linear (j.natAdd n) else 0)+
    (if mask j then -1 else 1)*v.linear x j))+
  (∑ i : Fin m, ∑ j : Fin m, if h : i<j then
    olderPackedPairMask (q.pair (i.natAdd n) (j.natAdd n))
      (v.pair x ⟨(i,j),h⟩) (v.left x ⟨(i,j),h⟩) (v.right x ⟨(i,j),h⟩) (mask i) (mask j) else 0)+
  q.constant

theorem older_packed_energy_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (g : Fin m → Assignment n → Bool)
    (v : OlderPackedProducts n m) (hv : olderPackedRows C q g v)
    (x : Assignment n) (mask : Assignment m) :
    olderPackedEnergy q v x mask=q.eval (olderSynthesisJoin x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x))) := by
  obtain ⟨_,hc,hl,hp,hs,ht⟩ := (older_packed_rows_exact C q hq g v).mp hv
  rw [← older_synthesis_feature_dot_eval]
  have cross : ∀ i : Fin n, ∀ j : Fin m,
      (if h : x i=true then (if mask j then q.pair (i.castAdd m) (j.natAdd n) else 0)+
        (if mask j then -1 else 1)*v.cross ⟨(x,i),h⟩ j else 0) =
      q.pair (i.castAdd m) (j.natAdd n)*bit (x i)*bit (Bool.xor (mask j) (g j x)) := by
    intro i j
    by_cases hx : x i=true
    · simp only [hc,bit,hx,↓reduceIte,mul_one]
      exact (older_joint_signed_flip _ _ _).symm
    · simp [hx,bit]
  unfold olderPackedEnergy olderSynthesisFeatureDot
  simp only [cross,hl,hp,hs,ht,older_packed_pair_mask_exact,← older_joint_signed_flip]
  simp only [olderSynthesisMaskFlip,olderSynthesisChosen,dite_eq_ite]

def olderPackedSemanticRows {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (v : OlderPackedProducts n m) : Prop :=
  (∀ x, f x=true → olderPackedEnergy q v x (fun _=>false)=0) ∧
  (∀ x mask, olderSynthesisViolation f x≤olderPackedEnergy q v x mask)

theorem older_packed_semantic_rows_exact {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m)
    (hv : olderPackedRows C q g v) :
    olderPackedSemanticRows q f v ↔ olderSynthesisCompleteRows q f g := by
  rw [older_synthesis_complete_rows_components]
  have he := older_packed_energy_exact C q hq g v hv
  have zeroMask : ∀ x, olderSynthesisMaskFlip (fun _=>false) (olderSynthesisChosen g x)=olderSynthesisChosen g x := by
    intro x
    funext j
    change Bool.xor false (g j x)=g j x
    cases g j x <;> rfl
  constructor
  · rintro ⟨hg,hl⟩
    refine ⟨?_,?_⟩
    · intro x hx
      have h := hg x hx
      rw [he] at h
      simpa only [zeroMask] using h
    · intro x s
      obtain ⟨mask,hm⟩ := older_synthesis_mask_surjective (olderSynthesisChosen g x) s
      have h := hl x mask
      rwa [he,hm] at h
  · rintro ⟨hg,hl⟩
    refine ⟨?_,?_⟩
    · intro x hx
      rw [he]
      simpa only [zeroMask] using hg x hx
    · intro x mask
      rw [he]
      exact hl x _

theorem older_packed_zero_unsatisfied_choice {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool)
    (h : olderSynthesisCompleteRows q f g) :
    ∃ g' : Fin m → Assignment n → Bool, olderSynthesisCompleteRows q f g' ∧
      ∀ x j, f x=false → g' j x=false := by
  let g' : Fin m → Assignment n → Bool := fun j x => if f x then g j x else false
  obtain ⟨hg,hl⟩ := (older_synthesis_complete_rows_components q f g).mp h
  refine ⟨g',(older_synthesis_complete_rows_components q f g').mpr ⟨?_,hl⟩,?_⟩
  · intro x hx
    have hc : olderSynthesisChosen g' x=olderSynthesisChosen g x := by
      funext j
      simp [g',olderSynthesisChosen,hx]
    rw [hc]
    exact hg x hx
  · intro x j hx
    simp [g',hx]

theorem older_packed_bounded_symmetry_complete {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ q : Quadratic (n+m), ∃ g : Fin m → Assignment n → Bool,
      ∃ v : OlderPackedProducts n m, OlderSynthesisCoefficientBox C q ∧
      olderPackedRows C q g v ∧ olderPackedSemanticRows q f v ∧
      ∀ x j, f x=false → g j x=false) ↔
    (∃ q : Quadratic (n+m), OlderSynthesisCoefficientBox C q ∧
      Encodes (fun x s => q.eval (olderSynthesisJoin x s)) (fun x=>f x=true)) := by
  constructor
  · rintro ⟨q,g,v,hq,hv,hs,_⟩
    exact ⟨q,hq,older_synthesis_complete_rows_encode q f g
      ((older_packed_semantic_rows_exact C q hq f g v hv).mp hs)⟩
  · rintro ⟨q,hq,he⟩
    obtain ⟨g,hg⟩ := older_joint_encoding_has_chosen_rows q f he
    obtain ⟨g',hg',hz⟩ := older_packed_zero_unsatisfied_choice q f g hg
    have hv := older_packed_canonical_rows C q hq g'
    exact ⟨q,g',olderPackedCanonical q g',hq,hv,
      (older_packed_semantic_rows_exact C q hq f g' _ hv).mpr hg',hz⟩

end CryptoQUBO
