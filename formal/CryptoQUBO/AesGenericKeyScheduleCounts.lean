module
public import CryptoQUBO.AesKeyScheduleSemantics
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesKeyWriteNonlinear (size : AesKeySize) (i : Nat) : Bool :=
  decide (i%aesKeyWords size=0 ∨ (6<aesKeyWords size ∧ i%aesKeyWords size=4))

def aesKeyWriteAuxiliaryCount (size : AesKeySize) (a i : Nat) : Nat :=
  if aesKeyWriteNonlinear size i then 32+(a*4+32) else 32

theorem aes_key_write_auxiliary_sum (size : AesKeySize) (a : Nat) (indices : List Nat) :
    (indices.map (aesKeyWriteAuxiliaryCount size a)).sum =
      indices.length*32+(indices.filter (aesKeyWriteNonlinear size)).length*(a*4+32) := by
  induction indices with
  | nil => simp
  | cons i indices ih =>
    cases hb : aesKeyWriteNonlinear size i <;>
      simp only [List.map_cons,List.sum_cons,aesKeyWriteAuxiliaryCount,hb,
        Bool.false_eq_true,ite_false,ite_true,List.length_cons,List.filter_cons,ih,
        Nat.add_mul]
    all_goals omega

theorem aes_key_schedule_auxiliary_count_as_sum {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size)=
      ((List.range' (aesKeyWords size) (aesExpandedWordCount size-aesKeyWords size)).map
        (aesKeyWriteAuxiliaryCount size a)).sum := by
  rw [constraint_family_auxiliary_count,aesKeyScheduleConstraints,List.map_map]
  have haux :
      (fun entry => (aesKeyScheduleWordConstraint q he size entry).auxiliaryCount) =
        (fun entry => aesKeyWriteAuxiliaryCount size a (aesSourceKeyGroupIndex size entry)) := by
    funext entry
    change (aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size entry)).auxiliaryCount = _
    rw [aes_key_generated_word_constraint_auxiliary_count]
    simp only [aesKeyWriteAuxiliaryCount,aesKeyWriteNonlinear,decide_eq_true_eq]
  change ((aesSourceKeyGroupedProgram size).map
    (fun entry => (aesKeyScheduleWordConstraint q he size entry).auxiliaryCount)).sum=_
  rw [haux]
  have hm : ((aesSourceKeyGroupedProgram size).map
      (fun entry => aesKeyWriteAuxiliaryCount size a (aesSourceKeyGroupIndex size entry))) =
      (((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).map
        (aesKeyWriteAuxiliaryCount size a)) := by
    simpa only [Function.comp_def] using (List.map_map
      (g:=aesKeyWriteAuxiliaryCount size a) (f:=aesSourceKeyGroupIndex size)
      (l:=aesSourceKeyGroupedProgram size)).symm
  rw [hm,aes_source_key_grouped_program_indices]

theorem aes_key_generated_write_counts :
    ((List.range' 4 40).length=40 ∧
      ((List.range' 4 40).filter (aesKeyWriteNonlinear .aes128)).length=10) ∧
    ((List.range' 6 46).length=46 ∧
      ((List.range' 6 46).filter (aesKeyWriteNonlinear .aes192)).length=8) ∧
    ((List.range' 8 52).length=52 ∧
      ((List.range' 8 52).filter (aesKeyWriteNonlinear .aes256)).length=13) := by
  decide +kernel

theorem aes_key_schedule_auxiliary_count_formula {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size)=
      match size with
      | .aes128 => 1280+10*(a*4+32)
      | .aes192 => 1472+8*(a*4+32)
      | .aes256 => 1664+13*(a*4+32) := by
  rw [aes_key_schedule_auxiliary_count_as_sum,aes_key_write_auxiliary_sum]
  have hc := aes_key_generated_write_counts
  cases size
  · change 40*32+((List.range' 4 40).filter (aesKeyWriteNonlinear .aes128)).length*(a*4+32)=_
    rw [hc.1.2]
  · change 46*32+((List.range' 6 46).filter (aesKeyWriteNonlinear .aes192)).length*(a*4+32)=_
    rw [hc.2.1.2]
  · change 52*32+((List.range' 8 52).filter (aesKeyWriteNonlinear .aes256)).length*(a*4+32)=_
    rw [hc.2.2.2]

end CryptoQUBO
