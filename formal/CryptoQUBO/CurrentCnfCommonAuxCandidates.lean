module
public import CryptoQUBO.CurrentCnfCommonAuxGroupEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonAuxPacketAt (kind : Fin 8) (column : Fin 10) : Fin 11 → Int :=
  (cnfCommonAuxSourcePacket kind column).getD (fun _ => 0)

def cnfCommonAuxCandidates (kinds : List (Fin 8)) : List (Fin 10) :=
  (List.finRange 10).filter (fun column => kinds.all
    (fun kind => (cnfCommonAuxSourcePacket kind column).isSome))

def cnfCommonAuxSum (kinds : List (Fin 8)) (column : Fin 10) (i : Fin 11) : Int :=
  (kinds.map (fun kind => cnfCommonAuxPacketAt kind column i)).sum

def cnfCommonAuxScore (kinds : List (Fin 8)) (column : Fin 10) : Nat :=
  ((List.finRange 10).filter (fun i => cnfCommonAuxSum kinds column (Fin.castSucc i)=0)).length

theorem current_cnf_common_aux_candidates_exact (kinds : List (Fin 8)) (column : Fin 10) :
    column∈cnfCommonAuxCandidates kinds ↔
      ∀ kind∈kinds,∃ q,cnfCommonAuxSourcePacket kind column=some q := by
  simp only [cnfCommonAuxCandidates,List.mem_filter,List.mem_finRange,true_and,List.all_eq_true]
  constructor
  · intro h kind hk
    have hp := h kind hk
    cases he : cnfCommonAuxSourcePacket kind column with
    | none => simp [he] at hp
    | some q => exact ⟨q,rfl⟩
  · intro h kind hk
    obtain ⟨q,hq⟩ := h kind hk
    simp [hq]

theorem current_cnf_common_aux_candidates_zero (kinds : List (Fin 8)) :
    (0 : Fin 10)∈cnfCommonAuxCandidates kinds := by
  apply (current_cnf_common_aux_candidates_exact kinds 0).mpr
  intro kind _
  have h := current_cnf_common_aux_source_available kind
  cases he : cnfCommonAuxSourcePacket kind 0 with
  | none => simp [he] at h
  | some q => exact ⟨q,rfl⟩

theorem current_cnf_common_aux_candidate_lookup (kinds : List (Fin 8)) (column : Fin 10)
    (hc : column∈cnfCommonAuxCandidates kinds) (kind : Fin 8) (hk : kind∈kinds) :
    cnfCommonAuxSourcePacket kind column=some (cnfCommonAuxPacketAt kind column) := by
  obtain ⟨q,hq⟩ := (current_cnf_common_aux_candidates_exact kinds column).mp hc kind hk
  simp [cnfCommonAuxPacketAt,hq]

theorem current_cnf_common_aux_candidates_nodup (kinds : List (Fin 8)) :
    (cnfCommonAuxCandidates kinds).Nodup := by
  exact (List.nodup_finRange 10).filter _

theorem current_cnf_common_aux_sum_energy (kinds : List (Fin 8)) (column : Fin 10)
    (a b c s : Bool) :
    cnfCommonAuxEnergy (cnfCommonAuxSum kinds column) a b c s =
      (kinds.map (fun kind => cnfCommonAuxEnergy (cnfCommonAuxPacketAt kind column) a b c s)).sum := by
  induction kinds with
  | nil => simp [cnfCommonAuxSum,cnfCommonAuxEnergy]
  | cons kind kinds ih =>
    calc
      cnfCommonAuxEnergy (cnfCommonAuxSum (kind::kinds) column) a b c s =
          cnfCommonAuxEnergy (cnfCommonAuxPacketAt kind column) a b c s +
          cnfCommonAuxEnergy (cnfCommonAuxSum kinds column) a b c s := by
        simp only [cnfCommonAuxEnergy,cnfCommonAuxSum,List.map_cons,List.sum_cons]
        ring
      _ = _ := by rw [ih]; rfl

end CryptoQUBO
