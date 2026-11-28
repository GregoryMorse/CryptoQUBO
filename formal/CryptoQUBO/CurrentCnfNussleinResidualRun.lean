module
public import CryptoQUBO.CurrentCnfNussleinGroupZeroSet
public import CryptoQUBO.CurrentCnfWholeResidualEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinWholeRun (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (initial : CnfNussleinGroupState) : CnfNussleinGroupState :=
  let common := cnfNussleinGroupRun base groups initial
  (common.1,common.2.1,common.2.2.1,common.2.2.2.1,
    cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => (common.2.2.1 v).getD "") rows (fun _ => false)) common.2.2.2.2)

def cnfNussleinGroupPenalty (vm : Nat → Option String) (used : List String) (start : Nat)
    (groups : List (List (List Int))) (x : String → Bool) : Int :=
  ((cnfNussleinGroupPackets vm used start groups).map (fun p => cnfNussleinSignedEnergy p.1
    (x p.2.1) (x p.2.2.1) (x p.2.2.2.1) (x p.2.2.2.2))).sum

theorem current_cnf_nusslein_group_penalty_nonnegative (vm : Nat → Option String)
    (used : List String) (start : Nat) (groups : List (List (List Int))) (x : String → Bool) :
    0≤cnfNussleinGroupPenalty vm used start groups x := by
  apply List.sum_nonneg
  intro value hm
  obtain ⟨p,_,rfl⟩ := List.mem_map.mp hm
  have h := current_cnf_nusslein_signed_lower p.1 (x p.2.1) (x p.2.2.1) (x p.2.2.2.1) (x p.2.2.2.2)
  split_ifs at h <;> omega

theorem current_cnf_nusslein_residual_rows_frame (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (initial : CnfNussleinGroupState)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base) :
    cnfSignedPhysicalRows (fun v => ((cnfNussleinGroupRun base groups initial).2.2.1 v).getD "") rows (fun _ => false)=
      cnfSignedPhysicalRows (fun v => (initial.2.2.1 v).getD "") rows (fun _ => false) := by
  unfold cnfSignedPhysicalRows
  apply List.map_congr_left
  intro row hr
  congr 1
  apply List.map_congr_left
  intro lit hl
  exact congrArg (fun n : Option String => (decide (lit<0),n.getD ""))
    (current_cnf_nusslein_group_run_below base groups initial lit.natAbs (hb row hr lit hl))

theorem current_cnf_nusslein_whole_residual_energy (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base) (x : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    pesNamedFiniteEnergy names (cnfNussleinWholeRun base groups rows initial).2.2.2.2 x=
      pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (initial.2.2.1 v).getD "") rows (fun _ => false)) x := by
  intro names
  let idx := cnfCommonTraceIndex initial.2.1 initial.1 (groups.map List.length).sum
  have hf : (fun v => names (idx ((initial.2.2.1 v).getD "")))=(fun v => (initial.2.2.1 v).getD "") := by
    funext v
    exact current_cnf_common_trace_index_varmap _ _ _ _ hv v
  have he := current_cnf_residual_energy names (fun v => idx ((initial.2.2.1 v).getD "")) rows
    (fun _ => false) (cnfNussleinGroupRun base groups initial).2.2.2.2 x
  rw [hf] at he
  change pesNamedFiniteEnergy names (cnfShortFamilyRun _ _) x=_
  rw [current_cnf_nusslein_residual_rows_frame base groups rows initial hb]
  exact he

theorem current_cnf_nusslein_whole_run_frames (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (initial : CnfNussleinGroupState) :
    (cnfNussleinWholeRun base groups rows initial).1=(cnfNussleinGroupRun base groups initial).1 ∧
    (cnfNussleinWholeRun base groups rows initial).2.1=(cnfNussleinGroupRun base groups initial).2.1 ∧
    (cnfNussleinWholeRun base groups rows initial).2.2.1=(cnfNussleinGroupRun base groups initial).2.2.1 ∧
    (cnfNussleinWholeRun base groups rows initial).2.2.2.1=(cnfNussleinGroupRun base groups initial).2.2.2.1 :=
  ⟨rfl,rfl,rfl,rfl⟩

end CryptoQUBO
