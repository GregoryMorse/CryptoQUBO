module
public import CryptoQUBO.CurrentCnfFilteredJointWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_whole_full30_energy_components {N p : Nat} (names : Fin N ↪o String)
    (base start : Nat) (used : List String) (vm : Nat → Option String)
    (binary : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (hbound : ∀ key,vm key≠none → key≤base)
    (hkeys : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hfirst : ∀ j∈order,∀ i,(vm (ids j i)).getD ""∈used)
    (hi : ∀ j : Fin groups.length,cnfCommonCoupledInputs used (cnfCommonDictionaryEvent vm groups j))
    (hr : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈used)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.1,
      ∃ i,names i=name)
    (x : String → Bool) (hfn : 0≤cnfFirstNamedPenalty vm ids coeff order x) :
    0≤pesNamedFiniteEnergy names
      (cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.2.2.2 x-
        pesNamedFiniteEnergy names initial x ∧
    (pesNamedFiniteEnergy names
      (cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial x →
      cnfFirstNamedPenalty vm ids coeff order x=0 ∧
      (∀ j : Fin groups.length,∀ row∈(cnfCommonDictionaryEvent vm groups j).1.2,
        cnfCommonAuxTruth row.1 (x ((vm (groups.get j).1.1).getD ""))
          (x ((vm (groups.get j).1.2).getD "")) (x row.2)=true) ∧
      cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded) x=0) := by
  let first := cnfFirstDictionaryRun vm ids coeff order initial
  let state : CnfCommonCoupledState := (start,used,vm,binary,first)
  let common := cnfCommonFull30DynamicRun base groups (List.finRange groups.length) state
  have hmono : ∀ name∈used,name∈common.2.1 := by
    dsimp only [common]
    rw [current_cnf_common_full30_dynamic_run,current_cnf_common_dynamic_dictionary_run base start used vm binary first groups hkeys]
    exact current_cnf_common_coupled_run_used_mono base state _
  have hcCover : ∀ name∈common.2.1,∃ i,names i=name := hcover
  have huCover : ∀ name∈used,∃ i,names i=name := fun name hn => hcCover name (hmono name hn)
  have heFirst := current_cnf_first_named_energy names vm ids coeff order
    (fun j hj k => huCover _ (hfirst j hj k)) initial x
  have heCommon := current_cnf_full30_energy_sound names base groups (List.finRange groups.length) state
    (fun j _ => hkeys j) (fun j _ => hi j) hcCover x
  change 0≤pesNamedFiniteEnergy names common.2.2.2.2 x-pesNamedFiniteEnergy names first x ∧ _ at heCommon
  have hstatic : common=cnfCommonDictionaryRun base start used vm binary first groups :=
    (current_cnf_common_full30_dynamic_run base groups (List.finRange groups.length) state).trans
      (current_cnf_common_dynamic_dictionary_run base start used vm binary first groups hkeys)
  have hwhole := (current_cnf_whole_full30_run base start used vm binary ids coeff order groups rows excluded initial).trans
    (current_cnf_whole_dynamic_dictionary_eq base start used vm hbound binary ids coeff order groups hkeys rows excluded initial hinputs)
  have heResidual := current_cnf_named_residual_energy names (fun v => (vm v).getD "") rows excluded
    (fun row hm lit hl => huCover _ (hr row hm lit hl))
    (cnfCommonDictionaryRun base start used vm binary first groups).2.2.2.2 x
  have hnResidual := current_cnf_short_family_nonnegative
    (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded) x
  have heFinal : pesNamedFiniteEnergy names
      (cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.2.2.2 x=
      pesNamedFiniteEnergy names common.2.2.2.2 x+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded) x := by
    rw [hwhole]
    change pesNamedFiniteEnergy names (cnfShortFamilyRun _ _) x=_
    rw [heResidual,hstatic]
  change pesNamedFiniteEnergy names first x=pesNamedFiniteEnergy names initial x+_ at heFirst
  have hnCommon := heCommon.1
  refine ⟨by omega,?_⟩
  intro hz
  have hzFirst : cnfFirstNamedPenalty vm ids coeff order x=0 := by omega
  have hzCommon : pesNamedFiniteEnergy names common.2.2.2.2 x=pesNamedFiniteEnergy names first x := by omega
  have hzResidual : cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded) x=0 := by omega
  exact ⟨hzFirst,fun j => heCommon.2 hzCommon j (by simp),hzResidual⟩

end CryptoQUBO
