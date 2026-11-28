module
public import CryptoQUBO.CurrentCnfCommonJointRun
public import CryptoQUBO.CurrentCnfFull30TaggedWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_full30_joint_witness {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (groups : List ((Nat × Nat) × List (List Int)))
    (order : List (Fin groups.length)) (initial : CnfCommonCoupledState)
    (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved initial.2.1 old)
    (hb : cnfShortBinaryReserved initial.2.1 initial.2.2.2.1)
    (hs : cnfCommonStoreReserved initial.2.1 initial.2.2.2.2)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hi : ∀ j∈order,cnfCommonCoupledInputs initial.2.1 (cnfCommonDictionaryEvent initial.2.2.1 groups j))
    (hcover : ∀ name∈(cnfCommonFull30DynamicRun base groups order initial).2.1,∃ i,names i=name)
    (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old initial.2.2.2.1) original)
    (ht : ∀ j∈order,∀ row∈(cnfCommonDictionaryEvent initial.2.2.1 groups j).1.2,
      cnfCommonAuxTruth row.1 (original ((initial.2.2.1 (groups.get j).1.1).getD ""))
        (original ((initial.2.2.1 (groups.get j).1.2).getD "")) (original row.2)=true) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonFull30DynamicRun base groups order initial).2.2.2.1) x ∧
      pesNamedFiniteEnergy names (cnfCommonFull30DynamicRun base groups order initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original := by
  have he := current_cnf_common_full30_dynamic_run base groups order initial
  rw [current_cnf_common_dynamic_run_snapshot base groups order initial initial.2.2.1
    (fun _ _ => rfl) hkeys] at he
  rw [he] at hcover ⊢
  apply current_cnf_common_run_joint_witness names base initial _ old ho hb hs
  · intro event hm
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hm
    exact hi j hj
  · exact hcover
  · intro event hm
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hm
    exact current_cnf_common_full30_dictionary_choice _ groups j
  · exact hc
  · intro event hm
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hm
    exact ht j hj

theorem current_cnf_full30_energy_sound {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (groups : List ((Nat × Nat) × List (List Int)))
    (order : List (Fin groups.length)) (initial : CnfCommonCoupledState)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (hi : ∀ j∈order,cnfCommonCoupledInputs initial.2.1 (cnfCommonDictionaryEvent initial.2.2.1 groups j))
    (hcover : ∀ name∈(cnfCommonFull30DynamicRun base groups order initial).2.1,∃ i,names i=name)
    (x : String → Bool) :
    0≤pesNamedFiniteEnergy names (cnfCommonFull30DynamicRun base groups order initial).2.2.2.2 x-
      pesNamedFiniteEnergy names initial.2.2.2.2 x ∧
    (pesNamedFiniteEnergy names (cnfCommonFull30DynamicRun base groups order initial).2.2.2.2 x=
      pesNamedFiniteEnergy names initial.2.2.2.2 x →
      ∀ j∈order,∀ row∈(cnfCommonDictionaryEvent initial.2.2.1 groups j).1.2,
        cnfCommonAuxTruth row.1 (x ((initial.2.2.1 (groups.get j).1.1).getD ""))
          (x ((initial.2.2.1 (groups.get j).1.2).getD "")) (x row.2)=true) := by
  have he := current_cnf_common_full30_dynamic_run base groups order initial
  rw [current_cnf_common_dynamic_run_snapshot base groups order initial initial.2.2.1
    (fun _ _ => rfl) hkeys] at he
  rw [he] at hcover ⊢
  have hi' : ∀ event∈order.map (cnfCommonDictionaryEvent initial.2.2.1 groups),
      cnfCommonCoupledInputs initial.2.1 event := by
    intro event hm
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hm
    exact hi j hj
  have hchoice : ∀ event∈order.map (cnfCommonDictionaryEvent initial.2.2.1 groups),
      cnfCommonAuxChoice (event.1.2.map Prod.fst)=some event.2 := by
    intro event hm
    obtain ⟨j,hj,rfl⟩ := List.mem_map.mp hm
    exact current_cnf_common_full30_dictionary_choice _ groups j
  have h := current_cnf_common_run_energy_sound names base initial _ hi' hcover hchoice x
  exact ⟨h.1,fun hz j hj => h.2 hz _ (List.mem_map.mpr ⟨j,hj,rfl⟩)⟩

end CryptoQUBO
