module
public import CryptoQUBO.CurrentCnfNussleinUnitMinimum
public import CryptoQUBO.CurrentCnfNussleinAllocatedHelper
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinDecodedBit (kind : Fin 8) (a b c : Bool) (A B C : String) : Bool :=
  decide (((cnfNussleinMetadataValue kind A B C).2.2 /
    2^(cnfNussleinMetadataIndex kind a b c))%2=1)

theorem current_cnf_nusslein_decoded_bit_canonical (kind : Fin 8) (a b c : Bool) (A B C : String) :
    cnfNussleinDecodedBit kind a b c A B C=cnfNussleinCanonicalBit kind a b c := by
  have h := current_cnf_nusslein_metadata_decode kind a b c A B C
  change _ ↔ cnfNussleinCanonicalBit kind a b c=true at h
  cases hc : cnfNussleinCanonicalBit kind a b c <;>
    simp_all [cnfNussleinDecodedBit]

theorem current_cnf_nusslein_decoded_unit_cost (kind : Fin 8) (a b c : Bool) (A B C : String) :
    cnfNussleinSignedEnergy kind a b c (cnfNussleinDecodedBit kind a b c A B C)=
      (if cnfCommonAuxTruth kind a b c then 0 else 1) := by
  rw [current_cnf_nusslein_decoded_bit_canonical]
  exact current_cnf_nusslein_signed_unit_witness _ _ _ _

theorem current_cnf_nusslein_decoded_family_minimum {p : Nat} (kind : Fin p → Fin 8)
    (a b c : Fin p → Bool) (A B C : Fin p → String) :
    (∀ s,cnfNussleinFamilyViolationCost kind a b c≤cnfNussleinFamilyEnergy kind a b c s) ∧
    cnfNussleinFamilyEnergy kind a b c
      (fun j => cnfNussleinDecodedBit (kind j) (a j) (b j) (c j) (A j) (B j) (C j))=
      cnfNussleinFamilyViolationCost kind a b c := by
  refine ⟨fun s => current_cnf_nusslein_family_unit_lower kind a b c s,?_⟩
  apply Finset.sum_congr rfl
  intro j _
  exact current_cnf_nusslein_decoded_unit_cost _ _ _ _ _ _ _

end CryptoQUBO
