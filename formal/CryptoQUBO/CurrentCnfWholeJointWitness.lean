module
public import CryptoQUBO.CurrentCnfFirstNamedEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_whole_full30_joint_witness {N p : Nat} (names : Fin N ↪o String)
    (base start : Nat) (used : List String) (vm : Nat → Option String)
    (binary : String → Option ((String × String) × Nat)) (old : String → Option PesTaggedMetadata)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (ho : cnfPreludeTaggedReserved used old) (hb : cnfShortBinaryReserved used binary)
    (hs : cnfCommonStoreReserved used initial)
    (hbound : ∀ key,vm key≠none → key≤base)
    (hkeys : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hfirst : ∀ j∈order,∀ i,(vm (ids j i)).getD ""∈used)
    (hi : ∀ j : Fin groups.length,cnfCommonCoupledInputs used (cnfCommonDictionaryEvent vm groups j))
    (hr : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈used)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.1,
      ∃ i,names i=name)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old binary) original)
    (hzFirst : cnfFirstNamedPenalty vm ids coeff order original=0)
    (ht : ∀ j : Fin groups.length,∀ row∈(cnfCommonDictionaryEvent vm groups j).1.2,
      cnfCommonAuxTruth row.1 (original ((vm (groups.get j).1.1).getD ""))
        (original ((vm (groups.get j).1.2).getD "")) (original row.2)=true)
    (hzResidual : cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded) original=0) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.2.2.1) x ∧
      pesNamedFiniteEnergy names
        (cnfWholeFull30Run base start used vm binary ids coeff order groups rows excluded initial).2.2.2.2 x=
          pesNamedFiniteEnergy names initial original := by
  let first := cnfFirstDictionaryRun vm ids coeff order initial
  let state : CnfCommonCoupledState := (start,used,vm,binary,first)
  let common := cnfCommonFull30DynamicRun base groups (List.finRange groups.length) state
  have hmono : ∀ name∈used,name∈common.2.1 := by
    dsimp only [common]
    rw [current_cnf_common_full30_dynamic_run,current_cnf_common_dynamic_dictionary_run base start used vm binary first groups hkeys]
    exact current_cnf_common_coupled_run_used_mono base state _
  have hcCover : ∀ name∈common.2.1,∃ i,names i=name := hcover
  have huCover : ∀ name∈used,∃ i,names i=name := fun name hn => hcCover name (hmono name hn)
  have hfirstE := current_cnf_first_named_energy names vm ids coeff order
    (fun j hj k => huCover _ (hfirst j hj k)) initial original
  rw [hzFirst,add_zero] at hfirstE
  obtain ⟨x,hx,hcX,hzX⟩ := current_cnf_full30_joint_witness names base groups
    (List.finRange groups.length) state old ho hb
    (current_cnf_first_named_reserved used vm ids coeff order hfirst initial hs)
    (fun j _ => hkeys j) (fun j _ => hi j) hcCover original hc (fun j _ => ht j)
  have hstatic := current_cnf_common_full30_dynamic_run base groups (List.finRange groups.length) state
  rw [current_cnf_common_dynamic_dictionary_run base start used vm binary first groups hkeys] at hstatic
  have hwhole := (current_cnf_whole_full30_run base start used vm binary ids coeff order groups rows excluded initial).trans
    (current_cnf_whole_dynamic_dictionary_eq base start used vm hbound binary ids coeff order groups hkeys rows excluded initial hinputs)
  have hzR := current_cnf_residual_penalty_frame (fun v => (vm v).getD "") rows excluded used x original hr hx
  rw [hzResidual] at hzR
  have heR := current_cnf_named_residual_energy names (fun v => (vm v).getD "") rows excluded
    (fun row hm lit hl => huCover _ (hr row hm lit hl))
    (cnfCommonDictionaryRun base start used vm binary first groups).2.2.2.2 x
  rw [hzR,add_zero] at heR
  refine ⟨x,hx,?_,?_⟩
  · change cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old common.2.2.2.1) x
    exact hcX
  · rw [hwhole]
    change pesNamedFiniteEnergy names (cnfShortFamilyRun _ _) x=_
    rw [heR]
    change pesNamedFiniteEnergy names common.2.2.2.2 x=pesNamedFiniteEnergy names first original at hzX
    dsimp only [common] at hzX
    rw [hstatic] at hzX
    exact hzX.trans hfirstE

end CryptoQUBO
