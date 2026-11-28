module
public import CryptoQUBO.CurrentCnfNussleinResidualRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_whole_fresh_zero_set (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hinputs : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hrb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base)
    (hri : ∀ row∈rows,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hi : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinWholeRun base groups rows initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original) ↔
      (∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun v => original ((initial.2.2.1 v).getD ""))=true) ∧
      (∀ row∈rows,row.length≤2 → cnfSignedTruth row (fun v => original ((initial.2.2.1 v).getD ""))=true) := by
  intro names
  let varmap := fun v => (initial.2.2.1 v).getD ""
  let physical := cnfSignedPhysicalRows varmap rows (fun _ => false)
  have hr : ∀ row∈rows,∀ lit∈row,varmap lit.natAbs∈initial.2.1 := by
    intro row hm lit hlit
    obtain ⟨name,he⟩ := hri row hm lit hlit
    simpa only [varmap,he,Option.getD_some] using hv _ name he
  have hg := current_cnf_nusslein_group_fresh_zero_set base groups initial hv hl hn hb hinputs hi original
  have hs := current_cnf_residual_zero varmap rows (fun _ => false) original
  simp only [Bool.false_eq_true,false_or] at hs
  constructor
  · rintro ⟨x,hx,hz⟩
    have he := current_cnf_nusslein_whole_residual_energy base groups rows initial hv hrb x
    have hf := current_cnf_residual_penalty_frame varmap rows (fun _ => false) initial.2.1 x original hr hx
    have hif := current_pes_named_initial_energy_frame names initial.2.2.2.2 initial.2.1 x original hi hx
    have heg : pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 x+
          cnfNussleinGroupPenalty initial.2.2.1 initial.2.1 initial.1 groups x :=
      current_cnf_nusslein_group_physical_energy base groups initial hv hl hb hinputs x
    have hgn := current_cnf_nusslein_group_penalty_nonnegative initial.2.2.1 initial.2.1 initial.1 groups x
    have hsn := current_cnf_short_family_nonnegative physical original
    have hgz : pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original := by
      change cnfShortFamilyPenalty physical x=cnfShortFamilyPenalty physical original at hf
      change _=_+cnfShortFamilyPenalty physical x at he
      dsimp only [names,physical,varmap] at *
      omega
    have hsz : cnfShortFamilyPenalty physical original=0 := by
      change cnfShortFamilyPenalty physical x=cnfShortFamilyPenalty physical original at hf
      change _=_+cnfShortFamilyPenalty physical x at he
      dsimp only [names,physical,varmap] at *
      omega
    refine ⟨hg.mp ⟨x,hx,hgz⟩,?_⟩
    intro row hm hlen
    exact (hs.mp hsz row hm).resolve_left (by omega)
  · rintro ⟨hgroups,hshort⟩
    obtain ⟨x,hx,hgz⟩ := hg.mpr hgroups
    have hsz : cnfShortFamilyPenalty physical original=0 := by
      apply hs.mpr
      intro row hm
      by_cases hlen : row.length≤2
      · exact Or.inr (hshort row hm hlen)
      · exact Or.inl (by omega)
    have hf := current_cnf_residual_penalty_frame varmap rows (fun _ => false) initial.2.1 x original hr hx
    refine ⟨x,hx,?_⟩
    have he := current_cnf_nusslein_whole_residual_energy base groups rows initial hv hrb x
    change cnfShortFamilyPenalty physical x=cnfShortFamilyPenalty physical original at hf
    change _=_+cnfShortFamilyPenalty physical x at he
    rw [hgz,hf,hsz,add_zero] at he
    exact he

end CryptoQUBO
