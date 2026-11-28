module
public import CryptoQUBO.CurrentCnfNussleinLongFamilyEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_family_fixed_lower {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hc : ∀ name∈(cnfNussleinLongFamily base rows initial).1.2.1,∃ k,names k=name)
    (original x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
    pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original≤
      pesNamedFiniteEnergy names (cnfNussleinLongFamily base rows initial).1.2.2.2.2 x+
        cnfNussleinLongRowsCost (cnfNussleinLongFamily base rows initial).2
          (cnfNussleinLongFamily base rows initial).1 x := by
  have h := current_cnf_nusslein_long_family_energy_lower names base rows initial hw hv hc x
  rwa [current_pes_named_initial_energy_frame names initial.2.2.2.2 initial.2.1 x original hw.2.2.2 hx,
    current_cnf_nusslein_long_rows_cost_assignment_frame base rows initial hv x original hx] at h

theorem current_cnf_nusslein_long_family_witness {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hc : ∀ name∈(cnfNussleinLongFamily base rows initial).1.2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongFamily base rows initial).1.2.2.2.2 x+
        cnfNussleinLongRowsCost (cnfNussleinLongFamily base rows initial).2
          (cnfNussleinLongFamily base rows initial).1 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original ∧
      cnfNussleinLongMetadataConsistent (cnfNussleinLongFamily base rows initial).1.2.2.2.1 x := by
  induction rows generalizing initial original with
  | nil =>
    refine ⟨original,fun _ _ => rfl,?_,hm⟩
    simp only [cnfNussleinLongFamily,cnfNussleinLongRowsCost,List.map_nil,List.sum_nil]
  | cons row rows ih =>
    have hhead : cnfNussleinLongRowsValid base initial [row] := fun r hr => hv r (List.mem_cons.mpr (Or.inl (List.mem_singleton.mp hr)))
    obtain ⟨hb,hi,_⟩ := current_cnf_nusslein_long_row_inputs base row initial hhead
    let first := cnfNussleinLongRowRun base row initial
    have hw1 : cnfNussleinLongWellFormed base first.1 := current_cnf_nusslein_long_recursive_well_formed base row.length row.length _ _ initial hw hb hi
    have hu1 : ∀ name∈initial.2.1,name∈first.1.2.1 := current_cnf_nusslein_long_recursive_used base row.length row.length _ _ initial
    have hc1 : initial.1≤first.1.1 := current_cnf_nusslein_long_recursive_counter base row.length row.length _ _ initial
    have hn1 : ∀ key,key≤base+initial.1 → first.1.2.2.1 key=initial.2.2.1 key := current_cnf_nusslein_long_recursive_old_numeric base row.length row.length _ _ initial
    have htail : cnfNussleinLongRowsValid base initial rows := fun r hr => hv r (List.mem_cons_of_mem row hr)
    have hv1 := current_cnf_nusslein_long_rows_transport base initial first.1 rows hc1 hu1 hn1 htail
    obtain ⟨_,huF,_,hnF,_,_,_⟩ := current_cnf_nusslein_long_family_invariants base rows first.1 hw1 hv1
    have hcover : ∀ name∈first.1.2.1,∃ k,names k=name := fun name hn => hc name (huF name hn)
    obtain ⟨y,hy,hrow,hM⟩ := current_cnf_nusslein_long_recursive_witness names base row.length row.length _ _ initial hw hb hi hcover original hm
    rw [current_cnf_nusslein_long_row_cost] at hrow
    obtain ⟨x,hx,hrest,hFinal⟩ := ih first.1 hw1 hv1 hc y hM
    have hterminal := current_cnf_nusslein_long_row_terminal_valid base row initial hhead
    change cnfNussleinLongRowsValid base first.1 [first.2] at hterminal
    have hheadcost := current_cnf_nusslein_long_row_cost_map_frame first.2 first.1 _
      (fun lit hl => hnF lit.2 (hterminal first.2 (by simp) lit hl).1) x
    have hheadassignment := current_cnf_nusslein_long_rows_cost_assignment_frame base [first.2] first.1 hterminal x y hx
    have htailmap := current_cnf_nusslein_long_rows_cost_map_frame rows initial first.1
      (fun r hr lit hl => hn1 lit.2 (htail r hr lit hl).1) y
    have htailassignment := current_cnf_nusslein_long_rows_cost_assignment_frame base rows initial htail y original hy
    refine ⟨x,fun name hn => (hx name (hu1 name hn)).trans (hy name hn),?_,hFinal⟩
    change pesNamedFiniteEnergy names (cnfNussleinLongFamily base rows first.1).1.2.2.2.2 x+
      (cnfNussleinLongTerminalCost first.2 (cnfNussleinLongFamily base rows first.1).1 x+
        cnfNussleinLongRowsCost (cnfNussleinLongFamily base rows first.1).2 (cnfNussleinLongFamily base rows first.1).1 x)=
      pesNamedFiniteEnergy names initial.2.2.2.2 original+
        (cnfNussleinLongTerminalCost row initial original+cnfNussleinLongRowsCost rows initial original)
    simp only [cnfNussleinLongRowsCost,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,add_zero] at hheadassignment
    change pesNamedFiniteEnergy names first.1.2.2.2.2 y+cnfNussleinLongTerminalCost first.2 first.1 y=
      pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongTerminalCost row initial original at hrow
    omega

-- The input is the source stack before any pop, not an assumed sorted pop order.
def cnfNussleinLongStack (base : Nat) (stack : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) := cnfNussleinLongFamily base stack.reverse initial

theorem current_cnf_nusslein_long_family_terminal_count (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState) :
    (cnfNussleinLongFamily base rows initial).2.length=rows.length := by
  induction rows generalizing initial with
  | nil => rfl
  | cons row rows ih =>
    change ((cnfNussleinLongRowRun base row initial).2::
      (cnfNussleinLongFamily base rows (cnfNussleinLongRowRun base row initial).1).2).length=(row::rows).length
    simp only [List.length_cons,ih]

end CryptoQUBO
