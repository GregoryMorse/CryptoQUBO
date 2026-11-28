module
public import CryptoQUBO.CurrentCnfCommonRawTableSelection
public import CryptoQUBO.CurrentCnfCommonOrientedGroups
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonEncodeRow (row : List Int) (key : Nat × Nat) : Option (Fin 8 × Nat) :=
  (cnfCommonOrientRow row key).bind (fun out => match out with
    | [i,j,k] => (cnfCommonSourceKind i j k).map (fun kind => (kind,k.natAbs))
    | _ => none)

theorem current_cnf_common_encode_row_exists (row : List Int) (key : Nat × Nat)
    (hk : key∈cnfCommonRowKeys row) (hn : ∀ lit∈row,lit≠0) :
    ∃ code,cnfCommonEncodeRow row key=some code := by
  obtain ⟨out,ho⟩ := current_cnf_common_orient_row_exists row key hk
  obtain ⟨_,hm,i,j,k,rfl,_⟩ := current_cnf_common_orient_row_spec row out key ho
  have hi : i≠0 := hn i ((hm i).mp (by simp))
  have hj : j≠0 := hn j ((hm j).mp (by simp))
  have hkk : k≠0 := hn k ((hm k).mp (by simp))
  obtain ⟨kind,hkind⟩ := (current_cnf_common_source_kind_exists i j k).mpr ⟨hi,hj,hkk⟩
  exact ⟨(kind,k.natAbs),by simp [cnfCommonEncodeRow,ho,hkind]⟩

theorem current_cnf_common_encode_row_spec (row : List Int) (key : Nat × Nat)
    (code : Fin 8 × Nat) (h : cnfCommonEncodeRow row key=some code) :
    code.2∈row.map Int.natAbs ∧ ∀ x : Nat → Bool,
      cnfCommonAuxTruth code.1 (x key.1) (x key.2) (x code.2)=cnfSignedTruth row x := by
  cases ho : cnfCommonOrientRow row key with
  | none => simp [cnfCommonEncodeRow,ho] at h
  | some out =>
    obtain ⟨ht,hm,i,j,k,rfl,hpair⟩ := current_cnf_common_orient_row_spec row out key ho
    simp only [cnfCommonEncodeRow,ho,Option.bind_some] at h
    change (cnfCommonSourceKind i j k).map (fun kind => (kind,k.natAbs))=some code at h
    cases hkind : cnfCommonSourceKind i j k with
    | none => simp [hkind] at h
    | some kind =>
      have he : (kind,k.natAbs)=code := by simpa [hkind] using h
      subst code
      constructor
      · exact List.mem_map.mpr ⟨k,(hm k).mp (by simp),rfl⟩
      · intro x
        have hl : i.natAbs=key.1 := congrArg Prod.fst hpair
        have hr : j.natAbs=key.2 := congrArg Prod.snd hpair
        change cnfCommonAuxTruth kind (x key.1) (x key.2) (x k.natAbs)=_
        rw [←hl,←hr,current_cnf_common_source_kind_signed_truth i j k kind hkind]
        exact ht x

theorem current_cnf_common_filtered_row_encodes (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hn : ∀ row∈original,∀ lit∈row,lit≠0)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    ∀ row∈group.2,∃ code,cnfCommonEncodeRow row group.1=some code := by
  intro row hr
  have hs := (current_cnf_common_filtered_find_group_shape original excluded hd hl group hg).2.2 row hr
  exact current_cnf_common_encode_row_exists row group.1 hs.2.2.2.2 (hn row hs.1)

end CryptoQUBO
