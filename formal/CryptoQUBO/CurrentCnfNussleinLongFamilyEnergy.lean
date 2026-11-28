module
public import CryptoQUBO.CurrentCnfNussleinLongFamilyState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongRowsCost (rows : List (List (Bool × Nat))) (state : CnfNussleinLongState)
    (x : String → Bool) : Int := (rows.map (fun row => cnfNussleinLongTerminalCost row state x)).sum

theorem current_cnf_nusslein_long_row_cost (row : List (Bool × Nat))
    (state : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongNamedClauseCost (fun i : Fin row.length => (row.get i).1)
      (fun i => (row.get i).2) state x=cnfNussleinLongTerminalCost row state x := by
  have he : List.ofFn (fun i : Fin row.length => ((row.get i).1,(row.get i).2))=row := List.ofFn_get row
  simpa only [he] using (current_cnf_nusslein_long_terminal_ofFn
    (fun i : Fin row.length => (row.get i).1) (fun i => (row.get i).2) state x).symm

theorem current_cnf_nusslein_long_row_cost_map_frame (row : List (Bool × Nat))
    (initial final : CnfNussleinLongState)
    (hm : ∀ lit∈row,final.2.2.1 lit.2=initial.2.2.1 lit.2) (x : String → Bool) :
    cnfNussleinLongTerminalCost row final x=cnfNussleinLongTerminalCost row initial x := by
  rw [←current_cnf_nusslein_long_row_cost row final x,←current_cnf_nusslein_long_row_cost row initial x]
  unfold cnfNussleinLongNamedClauseCost
  congr 1
  funext i
  rw [hm (row.get i) (List.get_mem row i)]

theorem current_cnf_nusslein_long_rows_cost_map_frame (rows : List (List (Bool × Nat)))
    (initial final : CnfNussleinLongState)
    (hm : ∀ row∈rows,∀ lit∈row,final.2.2.1 lit.2=initial.2.2.1 lit.2) (x : String → Bool) :
    cnfNussleinLongRowsCost rows final x=cnfNussleinLongRowsCost rows initial x := by
  unfold cnfNussleinLongRowsCost
  congr 1
  exact List.map_congr_left (fun row hr => current_cnf_nusslein_long_row_cost_map_frame row initial final (hm row hr) x)

theorem current_cnf_nusslein_long_rows_cost_assignment_frame (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hv : cnfNussleinLongRowsValid base initial rows) (x original : String → Bool)
    (hx : ∀ name∈initial.2.1,x name=original name) :
    cnfNussleinLongRowsCost rows initial x=cnfNussleinLongRowsCost rows initial original := by
  unfold cnfNussleinLongRowsCost
  congr 1
  apply List.map_congr_left
  intro row hr
  rw [←current_cnf_nusslein_long_row_cost row initial x,←current_cnf_nusslein_long_row_cost row initial original]
  apply current_cnf_nusslein_long_named_cost_frame _ _ initial _ x original hx
  intro i
  obtain ⟨_,name,he,hn⟩ := hv row hr (row.get i) (List.get_mem row i)
  simpa only [he,Option.getD_some] using hn

theorem current_cnf_nusslein_long_family_energy_lower {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hc : ∀ name∈(cnfNussleinLongFamily base rows initial).1.2.1,∃ k,names k=name)
    (x : String → Bool) :
    pesNamedFiniteEnergy names initial.2.2.2.2 x+cnfNussleinLongRowsCost rows initial x≤
      pesNamedFiniteEnergy names (cnfNussleinLongFamily base rows initial).1.2.2.2.2 x+
        cnfNussleinLongRowsCost (cnfNussleinLongFamily base rows initial).2
          (cnfNussleinLongFamily base rows initial).1 x := by
  induction rows generalizing initial with
  | nil => simp only [cnfNussleinLongFamily,cnfNussleinLongRowsCost,List.map_nil,List.sum_nil];exact le_refl _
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
    have hrow := current_cnf_nusslein_long_recursive_energy_lower names base row.length row.length _ _ initial hb hi hcover x
    rw [current_cnf_nusslein_long_row_cost] at hrow
    have hrest := ih first.1 hw1 hv1 hc
    have htailcost := current_cnf_nusslein_long_rows_cost_map_frame rows initial first.1
      (fun r hr lit hl => hn1 lit.2 (htail r hr lit hl).1) x
    have hterminal := current_cnf_nusslein_long_row_terminal_valid base row initial hhead
    change cnfNussleinLongRowsValid base first.1 [first.2] at hterminal
    have hheadcost := current_cnf_nusslein_long_row_cost_map_frame first.2 first.1 _
      (fun lit hl => hnF lit.2 (hterminal first.2 (by simp) lit hl).1) x
    change pesNamedFiniteEnergy names initial.2.2.2.2 x+
      (cnfNussleinLongTerminalCost row initial x+cnfNussleinLongRowsCost rows initial x)≤
      pesNamedFiniteEnergy names (cnfNussleinLongFamily base rows first.1).1.2.2.2.2 x+
      (cnfNussleinLongTerminalCost first.2 (cnfNussleinLongFamily base rows first.1).1 x+
        cnfNussleinLongRowsCost (cnfNussleinLongFamily base rows first.1).2 (cnfNussleinLongFamily base rows first.1).1 x)
    change pesNamedFiniteEnergy names initial.2.2.2.2 x+cnfNussleinLongTerminalCost row initial x≤
      pesNamedFiniteEnergy names first.1.2.2.2.2 x+cnfNussleinLongTerminalCost first.2 first.1 x at hrow
    omega

end CryptoQUBO
