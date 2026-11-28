module
public import CryptoQUBO.CurrentCnfNussleinSourceMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_family_set_keys (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hl : ∀ row∈rows,3<row.length) :
    ((cnfNussleinLongFamily base rows initial).2.map List.toFinset).Nodup := by
  induction rows generalizing initial with
  | nil => simp [cnfNussleinLongFamily]
  | cons row rows ih =>
    have hhead : cnfNussleinLongRowsValid base initial [row] := fun r hr => hv r (List.mem_cons.mpr (Or.inl (List.mem_singleton.mp hr)))
    obtain ⟨hb,hi,_⟩ := current_cnf_nusslein_long_row_inputs base row initial hhead
    let first := cnfNussleinLongRowRun base row initial
    have hw1 : cnfNussleinLongWellFormed base first.1 := current_cnf_nusslein_long_recursive_well_formed base row.length row.length _ _ initial hw hb hi
    have hu1 : ∀ name∈initial.2.1,name∈first.1.2.1 := current_cnf_nusslein_long_recursive_used base row.length row.length _ _ initial
    have hc1 : initial.1≤first.1.1 := current_cnf_nusslein_long_recursive_counter base row.length row.length _ _ initial
    have hn1 : ∀ key,key≤base+initial.1 → first.1.2.2.1 key=initial.2.2.1 key := current_cnf_nusslein_long_recursive_old_numeric base row.length row.length _ _ initial
    have ht : cnfNussleinLongRowsValid base initial rows := fun r hr => hv r (List.mem_cons_of_mem row hr)
    have hv1 := current_cnf_nusslein_long_rows_transport base initial first.1 rows hc1 hu1 hn1 ht
    have hND := ih first.1 hw1 hv1 (fun r hr => hl r (List.mem_cons_of_mem row hr))
    have hAll := (current_cnf_nusslein_long_family_new_terminals base rows first.1 hw1 hv1
      (fun r hr => hl r (List.mem_cons_of_mem row hr))).2
    have hnew := current_cnf_nusslein_long_row_new_terminal base row initial (hl row (by simp))
    change first.2≠[] ∧ first.2.Nodup ∧ (∀ lit∈first.2,base+initial.1<lit.2) at hnew
    have hvalid := current_cnf_nusslein_long_row_terminal_valid base row initial hhead
    change cnfNussleinLongRowsValid base first.1 [first.2] at hvalid
    change (first.2.toFinset::((cnfNussleinLongFamily base rows first.1).2.map List.toFinset)).Nodup
    apply List.nodup_cons.mpr
    refine ⟨?_,hND⟩
    intro hm
    obtain ⟨result,hr,he⟩ := List.mem_map.mp hm
    obtain ⟨lit,hlit⟩ := List.exists_mem_of_ne_nil first.2 hnew.1
    have hm : lit∈result := by
      apply List.mem_toFinset.mp
      rw [he]
      exact List.mem_toFinset.mpr hlit
    have hlo := (hAll result hr).2.2 lit hm
    have hhi := (hvalid first.2 (by simp) lit hlit).1
    omega

end CryptoQUBO
