module
public import CryptoQUBO.CurrentCnfCommonFreshMetadata
public import CryptoQUBO.CurrentCnfSevenSourceCertificates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonClauseMask (kind : Fin 8) : TernaryMask :=
  ![254,253,251,239,247,223,191,127] kind

theorem current_cnf_common_clause_mask_truth (kind : Fin 8) (a b c : Bool) :
    ternaryTruth (cnfCommonClauseMask kind) a b c=cnfCommonAuxTruth kind a b c := by
  have h : ∀ k : Fin 8,∀ a b c : Bool,
      ternaryTruth (cnfCommonClauseMask k) a b c=cnfCommonAuxTruth k a b c := by decide
  exact h kind a b c

theorem current_cnf_common_clause_requires_aux (kind : Fin 8) :
    ternaryNeedsAuxiliary (cnfCommonClauseMask kind) := by
  have h : ∀ k : Fin 8,ternaryNeedsAuxiliary (cnfCommonClauseMask k) := by decide
  exact h kind

theorem current_cnf_common_clause_no_aux_impossible (kind : Fin 8) (q : Fin 7 → Int) :
    ¬cnfGroupPacketFeasible q (cnfCommonClauseMask kind) := by
  intro h
  have he : ∀ a b c,if cnfCommonAuxTruth kind a b c then cnfGroupPacketEnergy q a b c=0
      else 1≤cnfGroupPacketEnergy q a b c := by
    intro a b c
    simpa only [current_cnf_common_clause_mask_truth] using h a b c
  have h000 := he false false false
  have h001 := he false false true
  have h010 := he false true false
  have h011 := he false true true
  have h100 := he true false false
  have h101 := he true false true
  have h110 := he true true false
  have h111 := he true true true
  fin_cases kind <;>
    norm_num [cnfCommonAuxTruth,cnfGroupPacketEnergy,bit] at h000 h001 h010 h011 h100 h101 h110 h111 <;> omega

theorem current_cnf_common_no_aux_sound_none (kind : Fin 8) (out : Option (Fin 7 → Int))
    (hs : ∀ q,out=some q → cnfGroupPacketFeasible q (cnfCommonClauseMask kind)) : out=none := by
  cases he : out with
  | none => rfl
  | some q => exact False.elim (current_cnf_common_clause_no_aux_impossible kind q (hs q he))

theorem current_cnf_common_recorded_no_aux_none (kind : Fin 8) :
    cnfSevenSourcePacket (cnfCommonClauseMask kind)=none := by
  have h : ∀ k : Fin 8,cnfSevenSourcePacket (cnfCommonClauseMask k)=none := by decide
  exact h kind

end CryptoQUBO
