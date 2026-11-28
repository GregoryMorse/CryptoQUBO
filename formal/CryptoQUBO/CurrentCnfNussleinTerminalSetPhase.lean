module
public import CryptoQUBO.CurrentCnfNussleinTerminalSetFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_list_map_toFinset {α β : Type} [DecidableEq α] [DecidableEq β]
    (f : α → β) (xs : List α) : (xs.map f).toFinset=xs.toFinset.image f := by
  ext b
  simp

theorem current_cnf_nusslein_long_phase_set_keys (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (ho : (rows.map List.toFinset).Nodup) :
    ((cnfNussleinLongPhase base rows initial).2.map List.toFinset).Nodup := by
  have hl := (current_cnf_nusslein_long_partition_valid base rows initial hv).2
  have houter := current_cnf_nusslein_long_family_set_keys base (cnfNussleinLongPopRows rows) initial hw hl
    (fun row hr => ((current_cnf_nusslein_long_partition_members rows row).2.mp hr).2)
  have hnew := (current_cnf_nusslein_long_family_new_terminals base (cnfNussleinLongPopRows rows) initial hw hl
    (fun row hr => ((current_cnf_nusslein_long_partition_members rows row).2.mp hr).2)).2
  have hsub : List.Sublist (cnfNussleinShortRows rows) rows := List.filter_sublist
  have hs : ((cnfNussleinShortRows rows).map List.toFinset).Nodup := ho.sublist (hsub.map List.toFinset)
  change ((cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2).map List.toFinset).Nodup
  rw [List.map_append]
  apply List.nodup_append'.mpr
  refine ⟨hs,houter,List.disjoint_left.mpr ?_⟩
  intro key hshort hlong
  obtain ⟨short,hshort,heS⟩ := List.mem_map.mp hshort
  obtain ⟨long,hlong,heL⟩ := List.mem_map.mp hlong
  obtain ⟨lit,hlit⟩ := List.exists_mem_of_ne_nil long (hnew long hlong).1
  have hmem : lit∈short := by
    apply List.mem_toFinset.mp
    rw [heS,←heL]
    exact List.mem_toFinset.mpr hlit
  have hup := (hv short ((current_cnf_nusslein_long_partition_members rows short).1.mp hshort).1 lit hmem).1
  have hlo := (hnew long hlong).2.2 lit hlit
  omega

theorem current_cnf_nusslein_encoded_set_roundtrip (row : List (Bool × Nat))
    (hp : ∀ lit∈row,0<lit.2) :
    (row.map cnfNussleinSignedLiteral).toFinset.image cnfNussleinNumericLiteral=row.toFinset := by
  rw [←current_cnf_list_map_toFinset,current_cnf_nusslein_long_encoded_row_roundtrip row hp]

theorem current_cnf_nusslein_encoded_set_keys (rows : List (List (Bool × Nat)))
    (hp : ∀ row∈rows,∀ lit∈row,0<lit.2) (hs : (rows.map List.toFinset).Nodup) :
    ((rows.map (List.map cnfNussleinSignedLiteral)).map List.toFinset).Nodup := by
  have h : ((rows.map List.toFinset).map (Finset.image cnfNussleinSignedLiteral)).Nodup := by
    apply List.Nodup.map_on _ hs
    intro a ha b hb he
    obtain ⟨ra,hra,rfl⟩ := List.mem_map.mp ha
    obtain ⟨rb,hrb,rfl⟩ := List.mem_map.mp hb
    have he' := congrArg (Finset.image cnfNussleinNumericLiteral) he
    have hA := current_cnf_nusslein_encoded_set_roundtrip ra (hp ra hra)
    have hB := current_cnf_nusslein_encoded_set_roundtrip rb (hp rb hrb)
    rw [current_cnf_list_map_toFinset] at hA hB
    exact hA.symm.trans (he'.trans hB)
  simpa only [List.map_map,current_cnf_list_map_toFinset,Function.comp_def] using h

end CryptoQUBO
