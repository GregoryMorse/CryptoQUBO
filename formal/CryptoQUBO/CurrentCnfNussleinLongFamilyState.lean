module
public import CryptoQUBO.CurrentCnfNussleinLongDefined
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Rows are supplied in pop order: the source's initial long-clause stack is reversed.
-- A pushed replacement is exhausted before the next original row is popped.
def cnfNussleinLongFamily (base : Nat) : List (List (Bool × Nat)) → CnfNussleinLongState →
    CnfNussleinLongState × List (List (Bool × Nat))
  | [],initial => (initial,[])
  | row::rows,initial =>
    let first := cnfNussleinLongRowRun base row initial
    let rest := cnfNussleinLongFamily base rows first.1
    (rest.1,first.2::rest.2)

theorem current_cnf_nusslein_long_rows_transport (base : Nat)
    (initial final : CnfNussleinLongState) (rows : List (List (Bool × Nat)))
    (hc : initial.1≤final.1) (hu : ∀ name∈initial.2.1,name∈final.2.1)
    (hn : ∀ key,key≤base+initial.1 → final.2.2.1 key=initial.2.2.1 key)
    (hv : cnfNussleinLongRowsValid base initial rows) : cnfNussleinLongRowsValid base final rows := by
  intro row hr lit hl
  obtain ⟨hb,name,he,hm⟩ := hv row hr lit hl
  exact ⟨by omega,name,(hn lit.2 hb).trans he,hu name hm⟩

theorem current_cnf_nusslein_long_family_invariants (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial rows) :
    cnfNussleinLongWellFormed base (cnfNussleinLongFamily base rows initial).1 ∧
    (∀ name∈initial.2.1,name∈(cnfNussleinLongFamily base rows initial).1.2.1) ∧
    initial.1≤(cnfNussleinLongFamily base rows initial).1.1 ∧
    (∀ key,key≤base+initial.1 → (cnfNussleinLongFamily base rows initial).1.2.2.1 key=initial.2.2.1 key) ∧
    (∀ name∈initial.2.1,(cnfNussleinLongFamily base rows initial).1.2.2.2.1 name=initial.2.2.2.1 name) ∧
    cnfNussleinLongRowsValid base (cnfNussleinLongFamily base rows initial).1 (cnfNussleinLongFamily base rows initial).2 ∧
    (∀ row∈(cnfNussleinLongFamily base rows initial).2,row.length≤3) := by
  induction rows generalizing initial with
  | nil => exact ⟨hw,fun _ h => h,le_refl _,fun _ _ => rfl,fun _ _ => rfl,by simp [cnfNussleinLongRowsValid,cnfNussleinLongFamily],by simp [cnfNussleinLongFamily]⟩
  | cons row rows ih =>
    have hhead : cnfNussleinLongRowsValid base initial [row] := fun r hr => hv r (List.mem_cons.mpr (Or.inl (List.mem_singleton.mp hr)))
    obtain ⟨hb,hi,_⟩ := current_cnf_nusslein_long_row_inputs base row initial hhead
    let first := cnfNussleinLongRowRun base row initial
    have hw1 : cnfNussleinLongWellFormed base first.1 :=
      current_cnf_nusslein_long_recursive_well_formed base row.length row.length _ _ initial hw hb hi
    have hu1 : ∀ name∈initial.2.1,name∈first.1.2.1 := current_cnf_nusslein_long_recursive_used base row.length row.length _ _ initial
    have hc1 : initial.1≤first.1.1 := current_cnf_nusslein_long_recursive_counter base row.length row.length _ _ initial
    have hn1 : ∀ key,key≤base+initial.1 → first.1.2.2.1 key=initial.2.2.1 key :=
      current_cnf_nusslein_long_recursive_old_numeric base row.length row.length _ _ initial
    have ht : cnfNussleinLongRowsValid base initial rows := fun r hr => hv r (List.mem_cons_of_mem row hr)
    have hv1 := current_cnf_nusslein_long_rows_transport base initial first.1 rows hc1 hu1 hn1 ht
    obtain ⟨hwF,huF,hcF,hnF,hmF,hvF,htF⟩ := ih first.1 hw1 hv1
    change _ ∧ _ ∧ _ ∧ _ ∧ _ ∧ cnfNussleinLongRowsValid base (cnfNussleinLongFamily base rows first.1).1
      (first.2::(cnfNussleinLongFamily base rows first.1).2) ∧ _
    refine ⟨hwF,fun name hn => huF name (hu1 name hn),le_trans hc1 hcF,?_,?_,?_,?_⟩
    · intro key hk
      change (cnfNussleinLongFamily base rows first.1).1.2.2.1 key=initial.2.2.1 key
      rw [hnF key (by omega),hn1 key hk]
    · intro name hn
      change (cnfNussleinLongFamily base rows first.1).1.2.2.2.1 name=initial.2.2.2.1 name
      rw [hmF name (hu1 name hn)]
      exact current_cnf_nusslein_long_recursive_old_metadata base row.length row.length _ _ initial hb name hn
    · have hh := current_cnf_nusslein_long_rows_transport base first.1 _ [first.2] hcF huF hnF
        (current_cnf_nusslein_long_row_terminal_valid base row initial hhead)
      intro r hr
      rcases List.mem_cons.mp hr with he|hr
      · subst r;exact hh first.2 (by simp)
      · exact hvF r hr
    · intro r hr
      rcases List.mem_cons.mp hr with he|hr
      · subst r;exact current_cnf_nusslein_long_row_terminal base row initial
      · exact htF r hr

end CryptoQUBO
