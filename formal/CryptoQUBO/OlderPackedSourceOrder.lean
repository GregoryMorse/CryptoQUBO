module
public import CryptoQUBO.OlderPackedSubstitutionRows
public import Mathlib.Data.List.Nodup
public import Mathlib.Data.List.FinRange
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def olderSourceAssignments : (n : Nat) → List (Assignment n)
  | 0 => [Fin.elim0]
  | n+1 => (olderSourceAssignments n).map (Fin.cons false) ++
    (olderSourceAssignments n).map (Fin.cons true)

theorem older_source_assignments_length (n : Nat) : (olderSourceAssignments n).length=2^n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [olderSourceAssignments,ih,Nat.pow_succ];omega

theorem older_source_assignments_complete (n : Nat) (x : Assignment n) :
    x ∈ olderSourceAssignments n := by
  induction n with
  | zero =>
    have h : x=Fin.elim0 := by funext i;exact Fin.elim0 i
    simp [olderSourceAssignments,h]
  | succ n ih =>
    have hx : x=Fin.cons (x 0) (fun i=>x i.succ) := by
      funext i
      refine Fin.cases ?_ ?_ i <;> simp
    have ht := ih (fun i=>x i.succ)
    rw [hx]
    cases x 0 <;> simp [olderSourceAssignments,ht]

theorem older_source_cons_injective {n : Nat} (b : Bool) :
    Function.Injective (fun x : Assignment n => (Fin.cons b x : Assignment (n+1))) := by
  intro x y h
  funext i
  simpa using congrFun h i.succ

theorem older_source_assignments_nodup (n : Nat) : (olderSourceAssignments n).Nodup := by
  induction n with
  | zero => simp [olderSourceAssignments]
  | succ n ih =>
    rw [olderSourceAssignments,List.nodup_append]
    refine ⟨ih.map (older_source_cons_injective false),ih.map (older_source_cons_injective true),?_⟩
    intro x hx y hy he
    obtain ⟨a,_,ha⟩ := List.mem_map.mp hx
    obtain ⟨b,_,hb⟩ := List.mem_map.mp hy
    have h := congrFun (ha.trans (he.trans hb.symm)) 0
    simp at h

theorem older_source_list_card {α : Type} [Fintype α] (l : List α)
    (hl : l.Nodup) (ha : ∀ a, a∈l) : l.length=Fintype.card α := by
  have h := Fintype.card_of_bijective (f:=l.get)
    ⟨List.nodup_iff_injective_get.mp hl,fun a=>List.get_of_mem (ha a)⟩
  simpa using h

def olderSourceUpperRow {m : Nat} (i : Fin m) : List (Fin m) :=
  List.ofFn (fun j : Fin (m-(i.val+1)) => ⟨i.val+1+j.val,by omega⟩)

theorem older_source_upper_row_mem {m : Nat} (i j : Fin m) :
    j∈olderSourceUpperRow i ↔ i<j := by
  unfold olderSourceUpperRow
  rw [List.mem_ofFn]
  constructor
  · rintro ⟨k,hk⟩
    have hv := congrArg Fin.val hk
    change i.val+1+k.val=j.val at hv
    change i.val<j.val
    omega
  · intro hj
    have hv : i.val<j.val := hj
    refine ⟨⟨j.val-i.val-1,by omega⟩,?_⟩
    apply Fin.ext
    simp only
    omega

theorem older_source_upper_row_nodup {m : Nat} (i : Fin m) :
    (olderSourceUpperRow i).Nodup := by
  apply List.nodup_ofFn_ofInjective
  intro j k h
  apply Fin.ext
  have hv := congrArg Fin.val h
  change i.val+1+j.val=i.val+1+k.val at hv
  omega

theorem older_source_upper_row_length {m : Nat} (i : Fin m) :
    (olderSourceUpperRow i).length=m-(i.val+1) := List.length_ofFn

def olderSourcePairRows (m : Nat) : List (OlderJointPair m) :=
  (List.finRange m).flatMap (fun i=>(olderSourceUpperRow i).attach.map
    (fun j=>⟨(i,j.val),(older_source_upper_row_mem i j.val).mp j.prop⟩))

theorem older_source_pair_rows_complete (m : Nat) (p : OlderJointPair m) :
    p ∈ olderSourcePairRows m := by
  unfold olderSourcePairRows
  apply List.mem_flatMap.mpr
  refine ⟨p.1.1,by simp,List.mem_map.mpr ?_⟩
  refine ⟨⟨p.1.2,(older_source_upper_row_mem _ _).mpr p.2⟩,by simp,?_⟩
  apply Subtype.ext
  rfl

theorem older_source_pair_rows_nodup (m : Nat) : (olderSourcePairRows m).Nodup := by
  apply List.nodup_flatMap.mpr
  constructor
  · intro i _
    apply (older_source_upper_row_nodup i).attach.map
    intro j k h
    apply Subtype.ext
    exact congrArg (fun p : OlderJointPair m=>p.1.2) h
  · apply (List.nodup_finRange m).imp
    intro i j hij p hp hp'
    obtain ⟨a,_,ha⟩ := List.mem_map.mp hp
    obtain ⟨b,_,hb⟩ := List.mem_map.mp hp'
    exact hij ((congrArg (fun p : OlderJointPair m=>p.1.1) ha).trans
      (congrArg (fun p : OlderJointPair m=>p.1.1) hb).symm)

theorem older_source_pair_rows_length (m : Nat) : (olderSourcePairRows m).length=m.choose 2 := by
  rw [older_source_list_card _ (older_source_pair_rows_nodup m) (older_source_pair_rows_complete m)]
  exact older_synthesis_distinct_pair_card m

def olderSourceActiveRows (n : Nat) : List (OlderPackedActive n) :=
  ((olderSourceAssignments n).product (List.finRange n)).filterMap
    (fun p=>if h : p.1 p.2=true then some ⟨p,h⟩ else none)

theorem older_source_active_rows_complete (n : Nat) (p : OlderPackedActive n) :
    p ∈ olderSourceActiveRows n := by
  apply List.mem_filterMap.mpr
  refine ⟨p.1,?_,?_⟩
  · exact List.mem_product.mpr ⟨older_source_assignments_complete n p.1.1,by simp⟩
  · simp [p.2]

theorem older_source_active_rows_nodup (n : Nat) : (olderSourceActiveRows n).Nodup := by
  apply List.Nodup.filterMap ?_ ((older_source_assignments_nodup n).product (List.nodup_finRange n))
  intro a a' b h h'
  simp only [Option.mem_def] at h h'
  split at h
  · simp only [Option.some.injEq] at h
    have ha := congrArg Subtype.val h
    split at h'
    · simp only [Option.some.injEq] at h'
      exact ha.trans (congrArg Subtype.val h').symm
    · simp at h'
  · simp at h

theorem older_source_active_rows_length (n : Nat) : (olderSourceActiveRows n).length=(2^n/2)*n := by
  rw [older_source_list_card _ (older_source_active_rows_nodup n) (older_source_active_rows_complete n)]
  exact older_packed_active_primary_card_all n

def olderSourceListEquiv {α : Type} [DecidableEq α] (l : List α)
    (hl : l.Nodup) (ha : ∀ a,a∈l) : Fin l.length ≃ α where
  toFun := l.get
  invFun := fun a=>⟨l.idxOf a,List.idxOf_lt_length_of_mem (ha a)⟩
  left_inv := by
    intro i
    apply Fin.ext
    exact hl.idxOf_getElem i.val i.2
  right_inv := by
    intro a
    exact List.getElem_idxOf (List.idxOf_lt_length_of_mem (ha a))

theorem older_source_list_rank {α : Type} [DecidableEq α] (l : List α)
    (hl : l.Nodup) (ha : ∀ a,a∈l) (a : α) :
    ((olderSourceListEquiv l hl ha).symm a).val=l.idxOf a := rfl

def olderSourceAssignmentEquiv (n : Nat) : Fin (olderSourceAssignments n).length ≃ Assignment n :=
  olderSourceListEquiv _ (older_source_assignments_nodup n) (older_source_assignments_complete n)

def olderSourcePairEquiv (m : Nat) : Fin (olderSourcePairRows m).length ≃ OlderJointPair m :=
  olderSourceListEquiv _ (older_source_pair_rows_nodup m) (older_source_pair_rows_complete m)

def olderSourceActiveEquiv (n : Nat) : Fin (olderSourceActiveRows n).length ≃ OlderPackedActive n :=
  olderSourceListEquiv _ (older_source_active_rows_nodup n) (older_source_active_rows_complete n)

theorem older_source_assignment_rank_inverse (n : Nat) (x : Assignment n) :
    olderSourceAssignmentEquiv n ((olderSourceAssignmentEquiv n).symm x)=x := Equiv.apply_symm_apply _ _

theorem older_source_pair_rank_inverse (m : Nat) (p : OlderJointPair m) :
    olderSourcePairEquiv m ((olderSourcePairEquiv m).symm p)=p := Equiv.apply_symm_apply _ _

theorem older_source_active_rank_inverse (n : Nat) (p : OlderPackedActive n) :
    olderSourceActiveEquiv n ((olderSourceActiveEquiv n).symm p)=p := Equiv.apply_symm_apply _ _

def olderSourceBigValue : (n : Nat) → Assignment n → Nat
  | 0,_ => 0
  | n+1,x => 2^n*natBit (x 0)+olderSourceBigValue n (fun i=>x i.succ)

theorem older_source_big_values_order (n : Nat) :
    (olderSourceAssignments n).map (olderSourceBigValue n)=List.range (2^n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [olderSourceAssignments,List.map_append,List.map_map,Function.comp_def,
      olderSourceBigValue,Fin.cons_zero,Fin.cons_succ,natBit,Bool.false_eq_true,
      ↓reduceIte,mul_zero,mul_one,zero_add]
    have ht : (olderSourceAssignments n).map (fun x=>2^n+olderSourceBigValue n x) =
        ((olderSourceAssignments n).map (olderSourceBigValue n)).map (2^n+·) := by
      rw [List.map_map]
      rfl
    rw [ht,ih,← List.range_add]
    congr 1
    simp [Nat.pow_succ]
    omega

theorem older_source_assignment_numeric_index (n : Nat)
    (i : Fin (olderSourceAssignments n).length) :
    olderSourceBigValue n (olderSourceAssignmentEquiv n i)=i.val := by
  have hi : i.val<2^n := by simpa only [older_source_assignments_length] using i.2
  have h := congrArg (fun l : List Nat=>l[i.val]?) (older_source_big_values_order n)
  rw [List.getElem?_map,List.getElem?_range hi,List.getElem?_eq_getElem i.2] at h
  exact Option.some.inj h

theorem older_source_assignment_rank_big_value (n : Nat) (x : Assignment n) :
    ((olderSourceAssignmentEquiv n).symm x).val=olderSourceBigValue n x := by
  have h := older_source_assignment_numeric_index n ((olderSourceAssignmentEquiv n).symm x)
  rw [older_source_assignment_rank_inverse] at h
  exact h.symm

def olderSourceIndexedFrom {α : Type} : Nat → List α → List (Nat × α)
  | _,[] => []
  | k,a::l => (k,a)::olderSourceIndexedFrom (k+1) l

theorem older_source_indexed_length {α : Type} (k : Nat) (l : List α) :
    (olderSourceIndexedFrom k l).length=l.length := by
  induction l generalizing k <;> simp_all [olderSourceIndexedFrom]

theorem older_source_indexed_get {α : Type} (k : Nat) (l : List α) (i : Fin l.length) :
    (olderSourceIndexedFrom k l).get (i.cast (older_source_indexed_length k l).symm)=(k+i.val,l.get i) := by
  induction l generalizing k with
  | nil => exact Fin.elim0 i
  | cons a l ih =>
    refine Fin.cases ?_ ?_ i
    · change (k,a)=(k,a)
      rfl
    · intro j
      change (olderSourceIndexedFrom (k+1) l).get
        (j.cast (older_source_indexed_length (k+1) l).symm)=(k+(j.val+1),l.get j)
      simpa only [Nat.add_assoc,Nat.add_comm,Nat.add_left_comm] using ih (k+1) j

def OlderSourceBlocks : List Nat → Type
  | [] => Fin 0
  | w::ws => Fin w ⊕ OlderSourceBlocks ws

def olderSourceBlocksEquiv : (ws : List Nat) → OlderSourceBlocks ws ≃ Fin ws.sum
  | [] => Equiv.refl _
  | w::ws => (Equiv.sumCongr (Equiv.refl (Fin w)) (olderSourceBlocksEquiv ws)).trans finSumFinEquiv

def olderSourceBlockOffset : (ws : List Nat) → OlderSourceBlocks ws → Nat
  | [],i => Fin.elim0 i
  | _::_,.inl i => i.val
  | w::ws,.inr s => w+olderSourceBlockOffset ws s

theorem older_source_block_offset_exact (ws : List Nat) (s : OlderSourceBlocks ws) :
    (olderSourceBlocksEquiv ws s).val=olderSourceBlockOffset ws s := by
  induction ws with
  | nil => exact Fin.elim0 s
  | cons w ws ih =>
    cases s with
    | inl i => rfl
    | inr s =>
      change w+(olderSourceBlocksEquiv ws s).val=w+olderSourceBlockOffset ws s
      rw [ih]

theorem older_source_block_offset_bound (ws : List Nat) (s : OlderSourceBlocks ws) :
    olderSourceBlockOffset ws s<ws.sum := by
  rw [← older_source_block_offset_exact]
  exact (olderSourceBlocksEquiv ws s).2

theorem older_source_block_offsets_injective (ws : List Nat) :
    Function.Injective (olderSourceBlockOffset ws) := by
  intro s t h
  apply (olderSourceBlocksEquiv ws).injective
  apply Fin.ext
  simpa only [older_source_block_offset_exact] using h

theorem older_source_block_offset_surjective (ws : List Nat) (i : Fin ws.sum) :
    ∃ s, olderSourceBlockOffset ws s=i.val := by
  refine ⟨(olderSourceBlocksEquiv ws).symm i,?_⟩
  rw [← older_source_block_offset_exact,Equiv.apply_symm_apply]

theorem older_source_blocks_roundtrip (ws : List Nat) (s : OlderSourceBlocks ws) :
    (olderSourceBlocksEquiv ws).symm (olderSourceBlocksEquiv ws s)=s := Equiv.symm_apply_apply _ _

def olderPackedPhysicalWidths (n m : Nat) : List Nat :=
  [olderSynthesisSlotCount (n+m)+1,2^n*m,2^n*m.choose 2,
   (2^n/2)*n*m,2^n*m,2^n*m.choose 2,2^n*m.choose 2*2]

abbrev OlderPackedPhysicalIndex (n m : Nat) := OlderSourceBlocks (olderPackedPhysicalWidths n m)

def olderPackedPhysicalVector {n m : Nat} (v : OlderPackedPhysicalIndex n m → Int) :
    Fin (olderPackedPhysicalWidths n m).sum → Int :=
  fun i=>v ((olderSourceBlocksEquiv _).symm i)

theorem older_packed_physical_vector_coordinate {n m : Nat}
    (v : OlderPackedPhysicalIndex n m → Int) (s : OlderPackedPhysicalIndex n m) :
    olderPackedPhysicalVector v (olderSourceBlocksEquiv _ s)=v s := by
  simp [olderPackedPhysicalVector]

theorem older_packed_physical_vector_inverse {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedPhysicalVector (fun s=>v (olderSourceBlocksEquiv _ s))=v := by
  funext i
  simp [olderPackedPhysicalVector]

theorem older_packed_physical_vector_injective {n m : Nat} :
    Function.Injective (olderPackedPhysicalVector (n:=n) (m:=m)) := by
  intro v w h
  funext s
  have he := congrFun h (olderSourceBlocksEquiv _ s)
  simpa only [older_packed_physical_vector_coordinate] using he

theorem older_packed_physical_vector_onto {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    ∃ w,olderPackedPhysicalVector w=v :=
  ⟨fun s=>v (olderSourceBlocksEquiv _ s),older_packed_physical_vector_inverse v⟩

theorem older_packed_physical_widths_sum (n m : Nat) :
    (olderPackedPhysicalWidths n m).sum=olderSynthesisSlotCount (n+m)+1+
      2^n*m+2^n*m.choose 2+olderPackedBundleCorrected n m+
      2^n*m.choose 2+2^n*m.choose 2*2 := by
  simp only [olderPackedPhysicalWidths,List.sum_cons,List.sum_nil,olderPackedBundleCorrected]
  ring

theorem older_packed_physical_coefficient_offset (n m : Nat)
    (i : Fin (olderSynthesisSlotCount (n+m)+1)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inl i)=i.val := rfl

theorem older_packed_physical_table_offset (n m : Nat) (i : Fin (2^n*m)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inl i))=
      olderSynthesisSlotCount (n+m)+1+i.val := rfl

theorem older_packed_physical_pair_bit_offset (n m : Nat) (i : Fin (2^n*m.choose 2)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inr (.inl i)))=
      olderSynthesisSlotCount (n+m)+1+2^n*m+i.val := by
  simp [olderSourceBlockOffset,olderPackedPhysicalWidths,Nat.add_assoc]

theorem older_packed_physical_cross_offset (n m : Nat) (i : Fin ((2^n/2)*n*m)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inr (.inr (.inl i))))=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+i.val := by
  simp [olderSourceBlockOffset,olderPackedPhysicalWidths,Nat.add_assoc]

theorem older_packed_physical_linear_offset (n m : Nat) (i : Fin (2^n*m)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inr (.inr (.inr (.inl i)))))=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+i.val := by
  simp [olderSourceBlockOffset,olderPackedPhysicalWidths,Nat.add_assoc]

theorem older_packed_physical_pair_product_offset (n m : Nat) (i : Fin (2^n*m.choose 2)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inr (.inr (.inr (.inr (.inl i))))))=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+olderPackedBundleCorrected n m+i.val := by
  simp [olderSourceBlockOffset,olderPackedPhysicalWidths,olderPackedBundleCorrected,Nat.add_assoc]
  ring

theorem older_packed_physical_extra_pair_offset (n m : Nat) (i : Fin (2^n*m.choose 2*2)) :
    olderSourceBlockOffset (olderPackedPhysicalWidths n m) (.inr (.inr (.inr (.inr (.inr (.inr (.inl i)))))))=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+olderPackedBundleCorrected n m+
        2^n*m.choose 2+i.val := by
  simp [olderSourceBlockOffset,olderPackedPhysicalWidths,olderPackedBundleCorrected,Nat.add_assoc]
  ring

end CryptoQUBO
