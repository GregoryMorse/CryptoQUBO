module
public import CryptoQUBO.CurrentCnfNussleinGroupMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_whole_unit_minimum (base : Nat) (groups : List (List (List Int)))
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
    let energy := fun x => pesNamedFiniteEnergy names (cnfNussleinWholeRun base groups rows initial).2.2.2.2 x
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      (cnfSignedViolationCost groups.flatten (fun v => original ((initial.2.2.1 v).getD ""))+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (initial.2.2.1 v).getD "") rows (fun _ => false)) original)
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧ energy x=minimum := by
  intro names energy minimum
  let varmap := fun v => (initial.2.2.1 v).getD ""
  have hr : ∀ row∈rows,∀ lit∈row,varmap lit.natAbs∈initial.2.1 := by
    intro row hm lit hlit
    obtain ⟨name,he⟩ := hri row hm lit hlit
    simpa only [varmap,he,Option.getD_some] using hv _ name he
  have hg := current_cnf_nusslein_group_unit_minimum base groups initial hv hl hn hb hinputs hi original
  have he (x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
      energy x=pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap rows (fun _ => false)) original := by
    dsimp only [energy]
    rw [current_cnf_nusslein_whole_residual_energy base groups rows initial hv hrb x,
      current_cnf_residual_penalty_frame varmap rows (fun _ => false) initial.2.1 x original hr hx]
  constructor
  · intro x hx
    have hgx := hg.1 x hx
    rw [he x hx]
    dsimp only [minimum,names,varmap] at *
    omega
  · obtain ⟨x,hx,hgx⟩ := hg.2
    refine ⟨x,hx,?_⟩
    rw [he x hx]
    dsimp only [minimum,names,varmap] at *
    omega

end CryptoQUBO
