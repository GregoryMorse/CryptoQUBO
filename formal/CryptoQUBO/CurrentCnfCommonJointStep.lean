module
public import CryptoQUBO.CurrentCnfCommonNamedEnergy
public import CryptoQUBO.CurrentCnfCommonTaggedWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_step_canonical_tagged (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved state.2.1 old)
    (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hi : cnfCommonCoupledInputs state.2.1 event) (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old state.2.2.2.1) original) :
    let x := cnfCommonFreshWitness original (pesFreshName state.2.1 ("s" ++ toString state.1))
      event.1.1.1 event.1.1.2 event.2
    cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonCoupledStep base state event).2.2.2.1) x := by
  let aux := pesFreshName state.2.1 ("s" ++ toString state.1)
  let x := cnfCommonFreshWitness original aux event.1.1.1 event.1.1.2 event.2
  have hf : aux∉state.2.1 := current_pes_fresh_unused _ _
  have hx : ∀ name∈state.2.1,x name=original name :=
    current_cnf_common_fresh_witness_used original aux _ _ _ state.2.1 hf
  have hcx := current_cnf_prelude_tagged_consistency_frame state.2.1 _
    (current_cnf_short_tagged_reserved state.2.1 old _ ho hb) x original hx hc
  dsimp only
  change cnfPreludeTaggedConsistent
    (cnfShortTaggedMetadata old (Function.update state.2.2.2.1 aux
      (some ((event.1.1.1,event.1.1.2),cnfCommonSubMask event.2)))) x
  rw [current_cnf_short_tagged_update]
  intro name value he
  by_cases hn : name=aux
  · subst name
    have hv : cnfTaggedFunctionValue [event.1.1.1,event.1.1.2] (cnfCommonSubMask event.2)=value := by simpa using he
    subst value
    rw [current_cnf_short_tagged_value]
    apply congrArg some
    apply Bool.eq_iff_iff.mpr
    simp only [decide_eq_true_eq]
    rw [current_cnf_common_submask_decode]
    have hm := current_cnf_common_fresh_witness_equation original aux event.1.1.1 event.1.1.2 event.2 state.2.1 hf hi.1 hi.2.1
    change x aux=cnfCommonAuxSub event.2 (x event.1.1.1) (x event.1.1.2) at hm
    rw [hm]
  · exact hcx name value (by simpa [Function.update_apply,hn] using he)

theorem current_cnf_common_reserved_energy_frame {N : Nat} (names : Fin N → String)
    (used : List String) (store : PesNamedSparseState String)
    (hs : cnfCommonStoreReserved used store) (x original : String → Bool)
    (hx : ∀ name∈used,x name=original name) :
    pesNamedFiniteEnergy names store x=pesNamedFiniteEnergy names store original := by
  apply current_pes_named_initial_energy_frame names store used x original _ hx
  intro u v hn
  cases he : store.entries (u,v) with
  | none => simp [he] at hn
  | some value => exact hs u v value he

theorem current_cnf_common_step_joint_witness {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (state : CnfCommonCoupledState) (event : CnfCommonCoupledEvent)
    (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved state.2.1 old)
    (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hs : cnfCommonStoreReserved state.2.1 state.2.2.2.2)
    (hi : cnfCommonCoupledInputs state.2.1 event)
    (hcover : ∀ name∈(cnfCommonCoupledStep base state event).2.1,∃ i,names i=name)
    (hchoice : cnfCommonAuxChoice (event.1.2.map Prod.fst)=some event.2)
    (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old state.2.2.2.1) original)
    (ht : ∀ row∈event.1.2,cnfCommonAuxTruth row.1 (original event.1.1.1)
      (original event.1.1.2) (original row.2)=true) :
    ∃ x : String → Bool,(∀ name∈state.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonCoupledStep base state event).2.2.2.1) x ∧
      pesNamedFiniteEnergy names (cnfCommonCoupledStep base state event).2.2.2.2 x=
        pesNamedFiniteEnergy names state.2.2.2.2 original := by
  let aux := pesFreshName state.2.1 ("s" ++ toString state.1)
  let x := cnfCommonFreshWitness original aux event.1.1.1 event.1.1.2 event.2
  have hf : aux∉state.2.1 := current_pes_fresh_unused _ _
  have hx : ∀ name∈state.2.1,x name=original name :=
    current_cnf_common_fresh_witness_used original aux _ _ _ state.2.1 hf
  refine ⟨x,hx,current_cnf_common_step_canonical_tagged base state event old ho hb hi original hc,?_⟩
  have hm := current_cnf_common_coupled_step_used_mono base state event
  have hz := current_cnf_common_named_group_prescribed_zero names event.1.1.1 event.1.1.2 aux
    event.1.2 event.2 state.2.2.2.2 x (hcover _ (hm _ hi.1)) (hcover _ (hm _ hi.2.1))
    (hcover aux (by exact List.mem_cons_self))
    (fun row hr => hcover _ (hm _ (hi.2.2 row hr))) hchoice
    (current_cnf_common_fresh_witness_equation original aux _ _ _ state.2.1 hf hi.1 hi.2.1)
    (by intro row hr; simpa only [hx _ hi.1,hx _ hi.2.1,hx _ (hi.2.2 row hr)] using ht row hr)
  exact hz.trans (current_cnf_common_reserved_energy_frame names state.2.1 _ hs x original hx)

end CryptoQUBO
