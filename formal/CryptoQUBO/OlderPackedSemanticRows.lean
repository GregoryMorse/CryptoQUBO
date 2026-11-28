module
public import CryptoQUBO.OlderPackedActiveIntervals
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem older_packed_product_list_sum {α β : Type} [Fintype α] [Fintype β] [DecidableEq α] [DecidableEq β]
    (a : List α) (b : List β) (ha : a.Nodup) (hb : b.Nodup)
    (hc : ∀ x,x∈a) (hd : ∀ y,y∈b) (f : α × β → Int) :
    ((a.product b).map f).sum=∑ x : α,∑ y : β,f (x,y) := by
  have h := older_source_sum_map_univ (a.product b)
    (by simpa only [SProd.sprod,List.instSProd] using ha.product hb)
    (fun p=>List.mem_product.mpr ⟨hc p.1,hd p.2⟩) f
  rw [h,Fintype.sum_prod_type]

theorem older_source_active_column_sum {n : Nat} (x : Assignment n) (f : OlderSourceActiveColumn x → Int) :
    (∑ i,f i)=∑ i : Fin n,if h : x i=true then f ⟨i,h⟩ else 0 := by
  classical
  have h := Finset.sum_subtype (F:=inferInstanceAs (Fintype (OlderSourceActiveColumn x))) (p:=fun i : Fin n=>x i=true) (Finset.univ.filter (fun i : Fin n=>x i=true)) (by simp)
    (fun i : Fin n=>if h : x i=true then f ⟨i,h⟩ else 0)
  have hs : ∀ i : OlderSourceActiveColumn x,(if h : x i.val=true then f ⟨i.val,h⟩ else 0)=f i := by
    intro i
    simp [i.prop]
  have ht : ∀ i : Fin n,(if x i=true then (if h : x i=true then f ⟨i,h⟩ else 0) else 0)=
      (if h : x i=true then f ⟨i,h⟩ else 0) := by
    intro i
    by_cases hi : x i=true <;> simp [hi]
  rw [Finset.sum_filter] at h
  simpa only [hs,ht] using h.symm

theorem older_packed_list_dot_comm (a b : List Int) : olderPackedListDot a b=olderPackedListDot b a := by
  induction a generalizing b with
  | nil => cases b <;> rfl
  | cons a l ih =>
    cases b with
    | nil => rfl
    | cons b t =>
      have h := ih t
      unfold olderPackedListDot at h ⊢
      simpa only [List.zipWith_cons_cons,List.sum_cons,Int.mul_comm] using congrArg (a*b+·) h

theorem older_packed_list_dot_zero_map {α : Type} (l : List α) (v : α → Int) :
    olderPackedListDot (l.map (fun _=>0)) (l.map v)=0 := by
  rw [older_packed_list_dot_maps]
  simp

def olderSourceTableRows (n m : Nat) := (olderSourceAssignments n).product (List.finRange m)
def olderSourcePairTableRows (n m : Nat) := (olderSourceAssignments n).product (olderSourcePairRows m)
def olderSourceCrossRows (n m : Nat) := (olderSourceActiveRows n).product (List.finRange m)
def olderSourceExtraRows (n m : Nat) := (olderSourcePairTableRows n m).product (List.finRange 2)

def olderPackedMaskSign (b : Bool) : Int := if b then -1 else 1

def olderPackedExtraWeight (a b : Bool) (side : Fin 2) : Int :=
  if a && b || (a && decide (side.val=1)) || (b && decide (side.val=0)) then
    (if a != b then 1 else -1) else 0

def olderPackedSemanticRow {n m : Nat} (x : Assignment n) (mask : Assignment m) : List Int :=
  (olderPackedCoefficientSlots n m).map (olderPackedCoefficientFeature x mask) ++
  (olderSourceTableRows n m).map (fun _=>0) ++
  (olderSourcePairTableRows n m).map (fun _=>0) ++
  (olderSourceCrossRows n m).map (fun pj=>if pj.1.1.1=x then olderPackedMaskSign (mask pj.2) else 0) ++
  (olderSourceTableRows n m).map (fun xj=>if xj.1=x then olderPackedMaskSign (mask xj.2) else 0) ++
  (olderSourcePairTableRows n m).map (fun xp=>if xp.1=x then (if mask xp.2.1.1 != mask xp.2.1.2 then -1 else 1) else 0) ++
  (olderSourceExtraRows n m).map (fun ps=>if ps.1.1=x then olderPackedExtraWeight (mask ps.1.2.1.1) (mask ps.1.2.1.2) ps.2 else 0)

def olderPackedSemanticValues {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) : List Int :=
  olderPackedCoefficientList q ++
  (olderSourceTableRows n m).map (fun xj=>bit (g xj.2 xj.1)) ++
  (olderSourcePairTableRows n m).map (fun xp=>bit (v.conjunction xp.1 xp.2)) ++
  (olderSourceCrossRows n m).map (fun pj=>v.cross pj.1 pj.2) ++
  (olderSourceTableRows n m).map (fun xj=>v.linear xj.1 xj.2) ++
  (olderSourcePairTableRows n m).map (fun xp=>v.pair xp.1 xp.2) ++
  (olderSourceExtraRows n m).map (fun ps=>if ps.2.val=0 then v.left ps.1.1 ps.1.2 else v.right ps.1.1 ps.1.2)

theorem older_packed_cross_row_dot {n m : Nat} (x : Assignment n) (mask : Assignment m)
    (v : OlderPackedProducts n m) :
    olderPackedListDot ((olderSourceCrossRows n m).map (fun pj=>if pj.1.1.1=x then olderPackedMaskSign (mask pj.2) else 0))
      ((olderSourceCrossRows n m).map (fun pj=>v.cross pj.1 pj.2))=
      ∑ i : Fin n,∑ j : Fin m,if h : x i=true then olderPackedMaskSign (mask j)*v.cross ⟨(x,i),h⟩ j else 0 := by
  classical
  rw [older_packed_list_dot_maps]
  unfold olderSourceCrossRows
  rw [older_packed_product_list_sum _ _ (older_source_active_rows_nodup n) (List.nodup_finRange m)
    (older_source_active_rows_complete n) (by intro j;simp)]
  rw [older_source_active_sum_by_assignment]
  simp only [ite_mul,zero_mul,Finset.sum_ite_irrel]
  simp only [Finset.sum_const_zero,Finset.sum_ite_eq',Finset.mem_univ,↓reduceIte]
  rw [older_source_active_column_sum]
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : x i=true <;> simp [h]

theorem older_packed_linear_row_dot {n m : Nat} (x : Assignment n) (mask : Assignment m)
    (v : OlderPackedProducts n m) :
    olderPackedListDot ((olderSourceTableRows n m).map (fun xj=>if xj.1=x then olderPackedMaskSign (mask xj.2) else 0))
      ((olderSourceTableRows n m).map (fun xj=>v.linear xj.1 xj.2))=
      ∑ j : Fin m,olderPackedMaskSign (mask j)*v.linear x j := by
  classical
  rw [older_packed_list_dot_maps]
  unfold olderSourceTableRows
  rw [older_packed_product_list_sum _ _ (older_source_assignments_nodup n) (List.nodup_finRange m)
    (older_source_assignments_complete n) (by intro j;simp)]
  simp [ite_mul,Finset.sum_ite_irrel]

theorem older_packed_pair_row_dot {n m : Nat} (x : Assignment n) (mask : Assignment m)
    (v : OlderPackedProducts n m) :
    olderPackedListDot ((olderSourcePairTableRows n m).map (fun xp=>if xp.1=x then (if mask xp.2.1.1 != mask xp.2.1.2 then -1 else 1) else 0))
      ((olderSourcePairTableRows n m).map (fun xp=>v.pair xp.1 xp.2))=
      ∑ p : OlderJointPair m,(if mask p.1.1 != mask p.1.2 then -1 else 1)*v.pair x p := by
  classical
  rw [older_packed_list_dot_maps]
  unfold olderSourcePairTableRows
  rw [older_packed_product_list_sum _ _ (older_source_assignments_nodup n) (older_source_pair_rows_nodup m)
    (older_source_assignments_complete n) (older_source_pair_rows_complete m)]
  simp [ite_mul,Finset.sum_ite_irrel]

theorem older_packed_extra_weight_sum (a b : Bool) (u v : Int) :
    (∑ side : Fin 2,olderPackedExtraWeight a b side*(if side.val=0 then u else v))=
      (if a && b || b then (if a != b then 1 else -1)*u else 0)+
      (if a && b || a then (if a != b then 1 else -1)*v else 0) := by
  cases a <;> cases b <;> simp [olderPackedExtraWeight,Fin.sum_univ_two]

theorem older_packed_extra_row_dot {n m : Nat} (x : Assignment n) (mask : Assignment m)
    (v : OlderPackedProducts n m) :
    olderPackedListDot ((olderSourceExtraRows n m).map (fun ps=>if ps.1.1=x then olderPackedExtraWeight (mask ps.1.2.1.1) (mask ps.1.2.1.2) ps.2 else 0))
      ((olderSourceExtraRows n m).map (fun ps=>if ps.2.val=0 then v.left ps.1.1 ps.1.2 else v.right ps.1.1 ps.1.2))=
      ∑ p : OlderJointPair m,
        ((if mask p.1.1 && mask p.1.2 || mask p.1.2 then (if mask p.1.1 != mask p.1.2 then 1 else -1)*v.left x p else 0)+
        (if mask p.1.1 && mask p.1.2 || mask p.1.1 then (if mask p.1.1 != mask p.1.2 then 1 else -1)*v.right x p else 0)) := by
  classical
  rw [older_packed_list_dot_maps]
  unfold olderSourceExtraRows olderSourcePairTableRows
  rw [older_packed_product_list_sum ((olderSourceAssignments n).product (olderSourcePairRows m)) (List.finRange 2)
    (by simpa only [SProd.sprod,List.instSProd] using ((older_source_assignments_nodup n).product (older_source_pair_rows_nodup m))) (List.nodup_finRange 2)
    (fun p=>List.mem_product.mpr ⟨older_source_assignments_complete n p.1,older_source_pair_rows_complete m p.2⟩) (by intro i;simp)]
  rw [Fintype.sum_prod_type]
  simp only [ite_mul,zero_mul,Finset.sum_ite_irrel]
  simp only [Finset.sum_const_zero,Finset.sum_ite_eq',Finset.mem_univ,↓reduceIte]
  simp only [older_packed_extra_weight_sum]
  simp

theorem older_packed_pair_sum_dependent (m : Nat) (f : OlderJointPair m → Int) :
    (∑ p,f p)=∑ i : Fin m,∑ j : Fin m,if h : i<j then f ⟨(i,j),h⟩ else 0 := by
  classical
  have h := Finset.sum_subtype (F:=inferInstanceAs (Fintype (OlderJointPair m)))
    (p:=fun p : Fin m × Fin m=>p.1<p.2) (Finset.univ.filter (fun p : Fin m × Fin m=>p.1<p.2)) (by simp)
    (fun p : Fin m × Fin m=>if h : p.1<p.2 then f ⟨p,h⟩ else 0)
  have hs : ∀ p : OlderJointPair m,(if h : p.1.1<p.1.2 then f ⟨p.1,h⟩ else 0)=f p := by
    intro p
    simp [p.2]
  have ht : ∀ p : Fin m × Fin m,(if p.1<p.2 then (if h : p.1<p.2 then f ⟨p,h⟩ else 0) else 0)=
      (if h : p.1<p.2 then f ⟨p,h⟩ else 0) := by
    intro p
    by_cases hp : p.1<p.2 <;> simp [hp]
  rw [Finset.sum_filter] at h
  simpa only [hs,ht,Fintype.sum_prod_type] using h.symm

theorem older_packed_semantic_row_length {n m : Nat} (x : Assignment n) (mask : Assignment m) :
    (olderPackedSemanticRow x mask).length=(olderPackedPhysicalWidths n m).sum := by
  unfold olderPackedSemanticRow olderPackedPhysicalWidths olderSourceTableRows olderSourcePairTableRows
    olderSourceCrossRows olderSourceExtraRows
  have len {α β : Type} (a : List α) (b : List β) : (a.product b).length=a.length*b.length := by
    simpa only [SProd.sprod,List.instSProd] using List.length_product a b
  simp only [olderSourcePairTableRows,List.length_append,List.length_map,len,older_source_assignments_length,List.length_finRange,
    older_source_pair_rows_length,older_source_active_rows_length,older_packed_coefficient_slots_length,
    List.sum_cons,List.sum_nil]
  ring

theorem older_packed_semantic_values_length {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    (olderPackedSemanticValues q g v).length=(olderPackedPhysicalWidths n m).sum := by
  unfold olderPackedSemanticValues olderPackedPhysicalWidths olderSourceTableRows olderSourcePairTableRows
    olderSourceCrossRows olderSourceExtraRows olderPackedCoefficientList
  have len {α β : Type} (a : List α) (b : List β) : (a.product b).length=a.length*b.length := by
    simpa only [SProd.sprod,List.instSProd] using List.length_product a b
  simp only [olderSourcePairTableRows,List.length_append,List.length_map,len,older_source_assignments_length,List.length_finRange,
    older_source_pair_rows_length,older_source_active_rows_length,older_packed_coefficient_slots_length,
    List.sum_cons,List.sum_nil]
  ring

theorem older_packed_semantic_row_dot {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m)
    (x : Assignment n) (mask : Assignment m) :
    olderPackedListDot (olderPackedSemanticRow x mask) (olderPackedSemanticValues q g v)=
      olderPackedEnergy q v x mask := by
  classical
  unfold olderPackedSemanticRow olderPackedSemanticValues
  simp only [List.append_assoc]
  rw [older_packed_list_dot_append _ _ _ _ (by simp [olderPackedCoefficientList])]
  rw [older_packed_list_dot_append _ _ _ _ (by simp)]
  rw [older_packed_list_dot_append _ _ _ _ (by simp)]
  rw [older_packed_list_dot_append _ _ _ _ (by simp)]
  rw [older_packed_list_dot_append _ _ _ _ (by simp)]
  rw [older_packed_list_dot_append _ _ _ _ (by simp)]
  rw [older_packed_list_dot_comm ((olderPackedCoefficientSlots n m).map (olderPackedCoefficientFeature x mask)) (olderPackedCoefficientList q),
    older_packed_coefficient_feature_dot,older_packed_list_dot_zero_map,older_packed_list_dot_zero_map,
    older_packed_cross_row_dot,older_packed_linear_row_dot,older_packed_pair_row_dot,older_packed_extra_row_dot]
  rw [← older_synthesis_feature_dot_eval]
  rw [older_packed_pair_sum_dependent,older_packed_pair_sum_dependent]
  have cross : ∀ i : Fin n,∀ j : Fin m,
      (if h : x i=true then (if mask j then q.pair (i.castAdd m) (j.natAdd n) else 0)+
        (if mask j then -1 else 1)*v.cross ⟨(x,i),h⟩ j else 0)=
      q.pair (i.castAdd m) (j.natAdd n)*bit (x i)*bit (mask j)+
        (if h : x i=true then olderPackedMaskSign (mask j)*v.cross ⟨(x,i),h⟩ j else 0) := by
    intro i j
    by_cases hx : x i=true
    · cases mask j <;> simp [bit,hx,olderPackedMaskSign]
    · simp [bit,hx]
  have lin : ∀ j : Fin m,
      (if mask j then q.linear (j.natAdd n) else 0)+(if mask j then -1 else 1)*v.linear x j=
      q.linear (j.natAdd n)*bit (mask j)+olderPackedMaskSign (mask j)*v.linear x j := by
    intro j
    cases mask j <;> simp [bit,olderPackedMaskSign]
  have pairs : ∀ i j : Fin m,
      (if h : i<j then olderPackedPairMask (q.pair (i.natAdd n) (j.natAdd n))
        (v.pair x ⟨(i,j),h⟩) (v.left x ⟨(i,j),h⟩) (v.right x ⟨(i,j),h⟩) (mask i) (mask j) else 0)=
      (if i<j then q.pair (i.natAdd n) (j.natAdd n)*bit (mask i)*bit (mask j) else 0)+
      (if h : i<j then (if mask i != mask j then -1 else 1)*v.pair x ⟨(i,j),h⟩ else 0)+
      (if h : i<j then
        (if mask i && mask j || mask j then (if mask i != mask j then 1 else -1)*v.left x ⟨(i,j),h⟩ else 0)+
        (if mask i && mask j || mask i then (if mask i != mask j then 1 else -1)*v.right x ⟨(i,j),h⟩ else 0) else 0) := by
    intro i j
    by_cases h : i<j
    · cases mask i <;> cases mask j <;> simp [h,olderPackedPairMask,bit]
      all_goals ring
    · simp [h]
  unfold olderSynthesisFeatureDot olderPackedEnergy
  simp only [cross,lin,pairs,Finset.sum_add_distrib]
  ring

theorem older_packed_semantic_row_energy {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (g : Fin m → Assignment n → Bool)
    (v : OlderPackedProducts n m) (hv : olderPackedRows C q g v)
    (x : Assignment n) (mask : Assignment m) :
    olderPackedListDot (olderPackedSemanticRow x mask) (olderPackedSemanticValues q g v)=
      q.eval (olderSynthesisJoin x (olderSynthesisMaskFlip mask (olderSynthesisChosen g x))) := by
  rw [older_packed_semantic_row_dot]
  exact older_packed_energy_exact C q hq g v hv x mask

theorem older_packed_semantic_negative_row {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m)
    (x : Assignment n) (mask : Assignment m) (rhs : Int) :
    olderPackedListDot ((olderPackedSemanticRow x mask).map (-·)) (olderPackedSemanticValues q g v)≤-rhs ↔
      rhs≤olderPackedEnergy q v x mask := by
  have negDot : ∀ a b : List Int,olderPackedListDot (a.map (-·)) b= -olderPackedListDot a b := by
    intro a
    induction a with
    | nil => intro b;cases b <;> rfl
    | cons a l ih => intro b;cases b <;> simp_all [olderPackedListDot,List.zipWith,Int.add_comm]
  rw [negDot,older_packed_semantic_row_dot]
  omega

theorem older_source_assignment_rank_eq {n : Nat} (x y : Assignment n) :
    ((olderSourceAssignmentEquiv n).symm x).val=((olderSourceAssignmentEquiv n).symm y).val ↔ x=y := by
  constructor
  · intro h
    exact (olderSourceAssignmentEquiv n).symm.injective (Fin.ext h)
  · rintro rfl
    rfl

theorem older_source_assignment_row_indicator {n : Nat} (x y : Assignment n) (w : Int) :
    (if ((olderSourceAssignmentEquiv n).symm y).val=((olderSourceAssignmentEquiv n).symm x).val
      then w else 0)=(if y=x then w else 0) := by
  simp only [older_source_assignment_rank_eq]

def olderPackedArraySemanticRows {n m : Nat} (q : Quadratic (n+m)) (f : Assignment n → Bool)
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) : Prop :=
  (∀ x : Assignment n,f x=true → olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false))
    (olderPackedSemanticValues q g v)=0) ∧
  (∀ (x : Assignment n) (mask : Assignment m),olderSynthesisViolation f x≤olderPackedListDot (olderPackedSemanticRow x mask)
    (olderPackedSemanticValues q g v))

theorem older_packed_array_semantic_rows_exact {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedArraySemanticRows q f g v ↔ olderPackedSemanticRows q f v := by
  simp only [olderPackedArraySemanticRows,olderPackedSemanticRows,older_packed_semantic_row_dot]

theorem older_packed_array_bounded_encoding_complete {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,∃ v : OlderPackedProducts n m,
      OlderSynthesisCoefficientBox C q ∧ olderPackedRows C q g v ∧ olderPackedArraySemanticRows q f g v ∧
      ∀ x j,f x=false → g j x=false) ↔
    (∃ q : Quadratic (n+m),OlderSynthesisCoefficientBox C q ∧
      Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true)) := by
  simp only [older_packed_array_semantic_rows_exact]
  exact older_packed_bounded_symmetry_complete C f

end CryptoQUBO
