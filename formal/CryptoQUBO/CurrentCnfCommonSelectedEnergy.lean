module
public import CryptoQUBO.CurrentCnfCommonStableChoice
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonAuxChoice (kinds : List (Fin 8)) : Option (Fin 10) :=
  cnfCommonStableBest (cnfCommonAuxScore kinds) (cnfCommonAuxCandidates kinds)

theorem current_cnf_common_choice_exists (kinds : List (Fin 8)) :
    ∃ column,cnfCommonAuxChoice kinds=some column ∧ column∈cnfCommonAuxCandidates kinds ∧
      ∀ c∈cnfCommonAuxCandidates kinds,cnfCommonAuxScore kinds c≤cnfCommonAuxScore kinds column := by
  apply current_cnf_common_best_selected
  intro h
  have hz := current_cnf_common_aux_candidates_zero kinds
  simp [h] at hz

theorem current_cnf_common_choice_candidate (kinds : List (Fin 8)) (column : Fin 10)
    (hc : cnfCommonAuxChoice kinds=some column) : column∈cnfCommonAuxCandidates kinds := by
  obtain ⟨chosen,hchosen,hm,_⟩ := current_cnf_common_choice_exists kinds
  have he : chosen=column := Option.some.inj (hchosen.symm.trans hc)
  simpa [he] using hm

theorem current_cnf_common_choice_score (kinds : List (Fin 8)) (column : Fin 10)
    (hc : cnfCommonAuxChoice kinds=some column) :
    ∀ c∈cnfCommonAuxCandidates kinds,cnfCommonAuxScore kinds c≤cnfCommonAuxScore kinds column := by
  obtain ⟨chosen,hchosen,_,hm⟩ := current_cnf_common_choice_exists kinds
  have he : chosen=column := Option.some.inj (hchosen.symm.trans hc)
  simpa [he] using hm

theorem current_cnf_common_choice_group_energy (rows : List (Fin 8 × Bool)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column) (a b : Bool) :
    (∀ s,0≤cnfCommonAuxGroupEnergy rows (fun kind => cnfCommonAuxPacketAt kind column) a b s) ∧
    ((∃ s,cnfCommonAuxGroupEnergy rows (fun kind => cnfCommonAuxPacketAt kind column) a b s=0) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true) := by
  apply current_cnf_common_aux_source_group rows _ column
  intro row hr
  exact current_cnf_common_aux_candidate_lookup (rows.map Prod.fst) column
    (current_cnf_common_choice_candidate _ column hc) row.1 (List.mem_map.mpr ⟨row,hr,rfl⟩)

theorem current_cnf_common_choice_prescribed_zero (rows : List (Fin 8 × Bool)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column) (a b : Bool)
    (ht : ∀ row∈rows,cnfCommonAuxTruth row.1 a b row.2=true) :
    cnfCommonAuxGroupEnergy rows (fun kind => cnfCommonAuxPacketAt kind column) a b
      (cnfCommonAuxSub column a b)=0 := by
  apply current_cnf_common_aux_group_shared_witness rows _ column _ a b ht
  intro row hr
  exact current_cnf_common_aux_source_feasible row.1 column _
    (current_cnf_common_aux_candidate_lookup _ column (current_cnf_common_choice_candidate _ column hc)
      row.1 (List.mem_map.mpr ⟨row,hr,rfl⟩))

end CryptoQUBO
