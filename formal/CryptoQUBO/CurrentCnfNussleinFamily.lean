module
public import CryptoQUBO.CurrentCnfNussleinPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Each emitted Nusslein clause has its own auxiliary, as in the source branch.
def cnfNussleinFamilyEnergy {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → Bool) : Int :=
  ∑ j,cnfNussleinSignedEnergy (kind j) (a j) (b j) (c j) (s j)

theorem current_cnf_nusslein_family_nonnegative {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → Bool) : 0≤cnfNussleinFamilyEnergy kind a b c s := by
  apply Finset.sum_nonneg
  intro j _
  have h := current_cnf_nusslein_signed_lower (kind j) (a j) (b j) (c j) (s j)
  split_ifs at h <;> omega

theorem current_cnf_nusslein_family_zero_components {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → Bool) :
    cnfNussleinFamilyEnergy kind a b c s=0 ↔
      ∀ j,cnfNussleinSignedEnergy (kind j) (a j) (b j) (c j) (s j)=0 := by
  apply (Finset.sum_eq_zero_iff_of_nonneg ?_).trans
  · simp only [Finset.mem_univ,true_implies]
  · intro j _
    have h := current_cnf_nusslein_signed_lower (kind j) (a j) (b j) (c j) (s j)
    split_ifs at h <;> omega

theorem current_cnf_nusslein_family_projected_zero {p : Nat} (kind : Fin p → Fin 8)
    (a b c : Fin p → Bool) :
    (∃ s,cnfNussleinFamilyEnergy kind a b c s=0) ↔
      ∀ j,cnfCommonAuxTruth (kind j) (a j) (b j) (c j)=true := by
  constructor
  · rintro ⟨s,hs⟩ j
    exact (current_cnf_nusslein_signed_zero (kind j) (a j) (b j) (c j)).mp
      ⟨s j,(current_cnf_nusslein_family_zero_components kind a b c s).mp hs j⟩
  · intro ht
    let witness := fun j =>
      let args := cnfNussleinSignedArgs (kind j) (a j) (b j) (c j)
      cnfNussleinWitness (cnfNussleinSignedKind (kind j)) args.1 args.2.1 args.2.2
    refine ⟨witness,(current_cnf_nusslein_family_zero_components kind a b c witness).mpr ?_⟩
    intro j
    apply current_cnf_nusslein_packet_witness
    rw [current_cnf_nusslein_signed_truth]
    exact ht j

end CryptoQUBO
