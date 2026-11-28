module
public import CryptoQUBO.CurrentXorNameMaskCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

theorem current_xor_name_indices_inter (names : List String) (left right : Finset String)
    (covered : ∀ name∈left∪right,name∈names) :
    currentXorNameIndices names (left∩right)=
      currentXorNameIndices names left∩currentXorNameIndices names right := by
  ext position
  constructor
  · intro member
    obtain ⟨name,inside,rfl⟩ := Finset.mem_image.mp member
    exact Finset.mem_inter.mpr
      ⟨Finset.mem_image.mpr ⟨name,(Finset.mem_inter.mp inside).1,rfl⟩,
       Finset.mem_image.mpr ⟨name,(Finset.mem_inter.mp inside).2,rfl⟩⟩
  · intro member
    obtain ⟨a,first,ha⟩ := Finset.mem_image.mp (Finset.mem_inter.mp member).1
    obtain ⟨b,second,hb⟩ := Finset.mem_image.mp (Finset.mem_inter.mp member).2
    have same : a=b := (List.idxOf_inj (covered a (Finset.mem_union_left _ first))).mp
      (ha.trans hb.symm)
    subst b
    exact Finset.mem_image.mpr ⟨a,Finset.mem_inter.mpr ⟨first,second⟩,ha⟩

theorem current_xor_name_mask_and_weight (names : List String) (left right : Finset String)
    (covered : ∀ name∈left∪right,name∈names) :
    currentXorMaskSourceWeight
      (currentXorNameSetMask names left &&& currentXorNameSetMask names right)=(left∩right).card := by
  rw [current_xor_mask_source_weight_card,current_xor_mask_source_support_and,
    current_xor_name_set_mask_support,current_xor_name_set_mask_support,
    ← current_xor_name_indices_inter names left right covered]
  exact current_xor_name_indices_card names (left∩right)
    (fun name member => covered name (Finset.mem_union_left _ (Finset.mem_inter.mp member).1))

/-- Literal signed source score, with the stored weight computed from the same candidate. -/
def currentXorSourceMaskScore (pending candidate : Nat) : Int :=
  2*(currentXorMaskSourceWeight (pending &&& candidate) : Int)-
    (currentXorMaskSourceWeight candidate : Int)

theorem current_xor_name_mask_score (names : List String) (inputs pivot : Finset String)
    (parity : Bool) (covered : ∀ name∈inputs∪pivot,name∈names) :
    currentXorSourceMaskScore (currentXorNameSetMask names inputs)
      (currentXorNameSetMask names pivot)=currentXorGreedyScore inputs (pivot,parity) := by
  rw [currentXorSourceMaskScore,current_xor_name_mask_and_weight names inputs pivot covered,
    current_xor_name_set_mask_weight names pivot
      (fun name member => covered name (Finset.mem_union_right _ member))]
  rfl

theorem current_xor_name_indices_symmDiff (names : List String) (left right : Finset String)
    (covered : ∀ name∈left∪right,name∈names) :
    currentXorNameIndices names (left∆right)=
      currentXorNameIndices names left∆currentXorNameIndices names right := by
  ext position
  simp only [currentXorNameIndices,Finset.mem_image,Finset.mem_symmDiff]
  constructor
  · rintro ⟨name,(⟨first,second⟩ | ⟨second,first⟩),rfl⟩
    · left
      refine ⟨⟨name,first,rfl⟩,?_⟩
      rintro ⟨other,member,equal⟩
      have same : name=other := (List.idxOf_inj
        (covered name (Finset.mem_union_left _ first))).mp equal.symm
      exact second (same ▸ member)
    · right
      refine ⟨⟨name,second,rfl⟩,?_⟩
      rintro ⟨other,member,equal⟩
      have same : name=other := (List.idxOf_inj
        (covered name (Finset.mem_union_right _ second))).mp equal.symm
      exact first (same ▸ member)
  · rintro (⟨⟨name,first,equal⟩,second⟩ | ⟨⟨name,second,equal⟩,first⟩)
    · exact ⟨name,Or.inl ⟨first,fun member => second ⟨name,member,equal⟩⟩,equal⟩
    · exact ⟨name,Or.inr ⟨second,fun member => first ⟨name,member,equal⟩⟩,equal⟩

theorem current_xor_name_mask_xor (names : List String) (left right : Finset String)
    (covered : ∀ name∈left∪right,name∈names) :
    currentXorNameSetMask names left ^^^ currentXorNameSetMask names right=
      currentXorNameSetMask names (left∆right) := by
  have support : currentXorMaskSourceSupport
      (currentXorNameSetMask names left ^^^ currentXorNameSetMask names right)=
      currentXorMaskSourceSupport (currentXorNameSetMask names (left∆right)) := by
    rw [current_xor_mask_source_support_xor,current_xor_name_set_mask_support,
      current_xor_name_set_mask_support,current_xor_name_set_mask_support,
      current_xor_name_indices_symmDiff names left right covered]
  apply Nat.eq_of_testBit_eq
  intro position
  have same := Finset.ext_iff.mp support position
  exact Bool.eq_iff_iff.mpr (by
    simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using same)

theorem current_xor_name_mask_output_cancel (names : List String) (inputs : Finset String)
    (output : String) (covered : ∀ name∈inputs∪{output},name∈names) :
    currentXorNameSetMask names inputs ^^^ (1 <<< names.idxOf output)=
      currentXorNameSetMask names (inputs∆{output}) := by
  have unit : currentXorNameSetMask names {output}=1 <<< names.idxOf output := by
    simp [currentXorNameSetMask,currentXorNameIndices,Nat.shiftLeft_eq]
  rw [← unit]
  exact current_xor_name_mask_xor names inputs {output} covered

theorem current_xor_name_mask_decode_distinct (names : List String) (distinct : names.Nodup)
    (mask : Nat) : (currentXorNameMaskDecode names mask).Nodup := by
  apply List.Nodup.map_on _ ((List.nodup_range).filter _)
  intro first firstMember second secondMember equal
  have firstBound := List.mem_range.mp (List.mem_filter.mp firstMember).1
  have secondBound := List.mem_range.mp (List.mem_filter.mp secondMember).1
  rw [getElem!_pos names first firstBound,getElem!_pos names second secondBound] at equal
  exact distinct.getElem_inj_iff.mp equal

end CryptoQUBO
