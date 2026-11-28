module
public import CryptoQUBO.CurrentCnfCommonAuxSourceCertificates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Each row has its own third variable value; a,b and the auxiliary s are shared.
def cnfCommonAuxGroupEnergy (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (a b s : Bool) : Int :=
  (rows.map (fun row => cnfCommonAuxEnergy (packets row.1) a b row.2 s)).sum

theorem current_cnf_common_aux_group_nonnegative (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (column : Fin 10)
    (h : ∀ row∈rows,cnfCommonAuxFeasible (packets row.1)
      (cnfCommonAuxTruth row.1) (cnfCommonAuxSub column)) (a b s : Bool) :
    0≤cnfCommonAuxGroupEnergy rows packets a b s := by
  induction rows with
  | nil => simp [cnfCommonAuxGroupEnergy]
  | cons row rows ih =>
    have he := current_cnf_common_aux_nonnegative (packets row.1) _ _
      (h row (by simp)) a b row.2 s
    have ht := ih (fun r hr => h r (by simp [hr]))
    simp only [cnfCommonAuxGroupEnergy,List.map_cons,List.sum_cons] at *
    omega

theorem current_cnf_common_aux_group_zero_truth (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (column : Fin 10)
    (h : ∀ row∈rows,cnfCommonAuxFeasible (packets row.1)
      (cnfCommonAuxTruth row.1) (cnfCommonAuxSub column)) (a b s : Bool)
    (hz : cnfCommonAuxGroupEnergy rows packets a b s=0) :
    ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true := by
  induction rows with
  | nil => simp
  | cons row rows ih =>
    have hf := h row (by simp)
    have he := current_cnf_common_aux_nonnegative (packets row.1) _ _ hf a b row.2 s
    have ht : ∀ r∈rows,cnfCommonAuxFeasible (packets r.1)
        (cnfCommonAuxTruth r.1) (cnfCommonAuxSub column) := fun r hr => h r (by simp [hr])
    have hn := current_cnf_common_aux_group_nonnegative rows packets column ht a b s
    have hadd : cnfCommonAuxEnergy (packets row.1) a b row.2 s +
        cnfCommonAuxGroupEnergy rows packets a b s=0 := by
      simpa [cnfCommonAuxGroupEnergy] using hz
    have hzhead : cnfCommonAuxEnergy (packets row.1) a b row.2 s=0 := by omega
    have hztail : cnfCommonAuxGroupEnergy rows packets a b s=0 := by omega
    have hh := current_cnf_common_aux_zero_truth (packets row.1) _ _ hf a b row.2 s hzhead
    have hi := ih ht hztail
    intro r hr
    rcases List.mem_cons.mp hr with hr | hr
    · subst r; exact hh
    · exact hi r hr

theorem current_cnf_common_aux_group_shared_witness (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (column : Fin 10)
    (h : ∀ row∈rows,cnfCommonAuxFeasible (packets row.1)
      (cnfCommonAuxTruth row.1) (cnfCommonAuxSub column)) (a b : Bool)
    (ht : ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true) :
    cnfCommonAuxGroupEnergy rows packets a b (cnfCommonAuxSub column a b)=0 := by
  unfold cnfCommonAuxGroupEnergy
  apply List.sum_eq_zero
  intro e he
  obtain ⟨row,hr,rfl⟩ := List.mem_map.mp he
  exact (h row hr).1 a b row.2 (ht row hr)

theorem current_cnf_common_aux_group_exists_zero (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (column : Fin 10)
    (h : ∀ row∈rows,cnfCommonAuxFeasible (packets row.1)
      (cnfCommonAuxTruth row.1) (cnfCommonAuxSub column)) (a b : Bool) :
    (∃ s,cnfCommonAuxGroupEnergy rows packets a b s=0) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true := by
  constructor
  · rintro ⟨s,hs⟩; exact current_cnf_common_aux_group_zero_truth rows packets column h a b s hs
  · intro ht
    exact ⟨cnfCommonAuxSub column a b,
      current_cnf_common_aux_group_shared_witness rows packets column h a b ht⟩

theorem current_cnf_common_aux_source_group (rows : List (Fin 8 × Bool))
    (packets : Fin 8 → Fin 11 → Int) (column : Fin 10)
    (h : ∀ row∈rows,cnfCommonAuxSourcePacket row.1 column=some (packets row.1)) (a b : Bool) :
    (∀ s,0≤cnfCommonAuxGroupEnergy rows packets a b s) ∧
    ((∃ s,cnfCommonAuxGroupEnergy rows packets a b s=0) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true) := by
  have hf : ∀ row∈rows,cnfCommonAuxFeasible (packets row.1)
      (cnfCommonAuxTruth row.1) (cnfCommonAuxSub column) := by
    intro row hr; exact current_cnf_common_aux_source_feasible row.1 column _ (h row hr)
  exact ⟨fun s => current_cnf_common_aux_group_nonnegative rows packets column hf a b s,
    current_cnf_common_aux_group_exists_zero rows packets column hf a b⟩

end CryptoQUBO
