module
public import CryptoQUBO.CurrentCnfCommonEncodeRow
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonEncodeRows (key : Nat × Nat) : List (List Int) → Option (List (Fin 8 × Nat))
  | [] => some []
  | row::rest => do
      let code ← cnfCommonEncodeRow row key
      let codes ← cnfCommonEncodeRows key rest
      pure (code::codes)

theorem current_cnf_common_encode_rows_exists (rows : List (List Int)) (key : Nat × Nat)
    (h : ∀ row∈rows,∃ code,cnfCommonEncodeRow row key=some code) :
    ∃ codes,cnfCommonEncodeRows key rows=some codes := by
  induction rows with
  | nil => exact ⟨[],rfl⟩
  | cons row rest ih =>
    obtain ⟨code,hc⟩ := h row (by simp)
    obtain ⟨codes,hs⟩ := ih (fun r hr => h r (by simp [hr]))
    exact ⟨code::codes,by simp [cnfCommonEncodeRows,hc,hs]⟩

theorem current_cnf_common_encode_rows_ordered (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (h : cnfCommonEncodeRows key rows=some codes) :
    List.Forall₂ (fun row code => cnfCommonEncodeRow row key=some code) rows codes := by
  induction rows generalizing codes with
  | nil => simp [cnfCommonEncodeRows] at h; subst codes; exact .nil
  | cons row rest ih =>
    cases hc : cnfCommonEncodeRow row key with
    | none => simp [cnfCommonEncodeRows,hc] at h
    | some code =>
      cases hs : cnfCommonEncodeRows key rest with
      | none => simp [cnfCommonEncodeRows,hc,hs] at h
      | some tail =>
        have he : code::tail=codes := by simpa [cnfCommonEncodeRows,hc,hs] using h
        subst codes
        exact .cons hc (ih tail hs)

theorem current_cnf_common_encode_rows_length (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (h : cnfCommonEncodeRows key rows=some codes) :
    codes.length=rows.length :=
  (current_cnf_common_encode_rows_ordered rows key codes h).length_eq.symm

theorem current_cnf_common_encode_rows_truth (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (h : cnfCommonEncodeRows key rows=some codes) (x : Nat → Bool) :
    (∀ code∈codes,cnfCommonAuxTruth code.1 (x key.1) (x key.2) (x code.2)=true) ↔
      ∀ row∈rows,cnfSignedTruth row x=true := by
  have ho := current_cnf_common_encode_rows_ordered rows key codes h
  clear h
  induction ho with
  | nil => simp
  | @cons row code rows codes hc _ ih =>
    simpa only [List.forall_mem_cons,(current_cnf_common_encode_row_spec row key code hc).2 x] using
      and_congr Iff.rfl ih

theorem current_cnf_common_encode_rows_third_reserved {N : Nat}
    (names : Fin N → String) (varmap : Nat → Fin N) (used : List String)
    (rows : List (List Int)) (key : Nat × Nat) (codes : List (Fin 8 × Nat))
    (h : cnfCommonEncodeRows key rows=some codes)
    (hr : ∀ row∈rows,∀ lit∈row,names (varmap lit.natAbs)∈used) :
    ∀ code∈codes,names (varmap code.2)∈used := by
  have ho := current_cnf_common_encode_rows_ordered rows key codes h
  clear h
  induction ho with
  | nil => simp
  | @cons row code rows codes hc _ ih =>
    intro c hm
    rcases List.mem_cons.mp hm with hec|hm
    · subst c
      obtain ⟨lit,hl,he⟩ := List.mem_map.mp (current_cnf_common_encode_row_spec row key code hc).1
      rw [←he]; exact hr row (by simp) lit hl
    · exact ih (fun r hh => hr r (by simp [hh])) c hm

theorem current_cnf_common_filtered_group_encodes (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hn : ∀ row∈original,∀ lit∈row,lit≠0)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    ∃ codes,cnfCommonEncodeRows group.1 group.2=some codes ∧ codes≠[] := by
  obtain ⟨codes,hc⟩ := current_cnf_common_encode_rows_exists group.2 group.1
    (current_cnf_common_filtered_row_encodes original excluded hd hl hn group hg)
  refine ⟨codes,hc,?_⟩
  intro he
  have hlen := current_cnf_common_encode_rows_length group.2 group.1 codes hc
  have hne := (current_cnf_common_filtered_find_group_shape original excluded hd hl group hg).1
  apply hne
  apply List.eq_nil_of_length_eq_zero
  simpa [he] using hlen.symm

end CryptoQUBO
