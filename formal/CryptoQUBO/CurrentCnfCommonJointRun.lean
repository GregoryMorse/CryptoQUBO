module
public import CryptoQUBO.CurrentCnfCommonJointStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_step_store_reserved (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (hs : cnfCommonStoreReserved state.2.1 state.2.2.2.2)
    (hi : cnfCommonCoupledInputs state.2.1 event) :
    cnfCommonStoreReserved (cnfCommonCoupledStep base state event).2.1
      (cnfCommonCoupledStep base state event).2.2.2.2 := by
  apply current_cnf_common_named_group_reserved
  · exact current_cnf_common_store_reserved_mono _ _ _
      (current_cnf_common_coupled_step_used_mono base state event) hs
  · exact List.mem_cons_of_mem _ hi.1
  · exact List.mem_cons_of_mem _ hi.2.1
  · exact List.mem_cons_self
  · exact fun row hr => List.mem_cons_of_mem _ (hi.2.2 row hr)

theorem current_cnf_common_run_joint_witness {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (state : CnfCommonCoupledState) (events : List CnfCommonCoupledEvent)
    (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved state.2.1 old)
    (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hs : cnfCommonStoreReserved state.2.1 state.2.2.2.2)
    (hi : ∀ event∈events,cnfCommonCoupledInputs state.2.1 event)
    (hcover : ∀ name∈(cnfCommonCoupledRun base state events).2.1,∃ i,names i=name)
    (hchoice : ∀ event∈events,cnfCommonAuxChoice (event.1.2.map Prod.fst)=some event.2)
    (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old state.2.2.2.1) original)
    (ht : ∀ event∈events,∀ row∈event.1.2,cnfCommonAuxTruth row.1
      (original event.1.1.1) (original event.1.1.2) (original row.2)=true) :
    ∃ x : String → Bool,(∀ name∈state.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonCoupledRun base state events).2.2.2.1) x ∧
      pesNamedFiniteEnergy names (cnfCommonCoupledRun base state events).2.2.2.2 x=
        pesNamedFiniteEnergy names state.2.2.2.2 original := by
  induction events generalizing state original with
  | nil => exact ⟨original,fun _ _ => rfl,hc,rfl⟩
  | cons event rest ih =>
    have hiE := hi event List.mem_cons_self
    have hm := current_cnf_common_coupled_step_used_mono base state event
    have coverStep : ∀ name∈(cnfCommonCoupledStep base state event).2.1,∃ i,names i=name := by
      intro name hn
      exact hcover name (current_cnf_common_coupled_run_used_mono base
        (cnfCommonCoupledStep base state event) rest name hn)
    obtain ⟨middle,hmid,hcM,hzM⟩ := current_cnf_common_step_joint_witness names base state event
      old ho hb hs hiE coverStep (hchoice event List.mem_cons_self) original hc
      (ht event List.mem_cons_self)
    have hoN := current_cnf_short_tagged_reserved_mono _ _ old ho hm
    have hbN := current_cnf_common_step_binary_reserved base state event hb hiE
    have hsN := current_cnf_common_step_store_reserved base state event hs hiE
    have hiN : ∀ e∈rest,cnfCommonCoupledInputs (cnfCommonCoupledStep base state event).2.1 e := by
      intro e he
      exact current_cnf_common_coupled_inputs_mono _ _ e hm (hi e (List.mem_cons_of_mem event he))
    have htN : ∀ e∈rest,∀ row∈e.1.2,cnfCommonAuxTruth row.1
        (middle e.1.1.1) (middle e.1.1.2) (middle row.2)=true := by
      intro e he row hr
      have inp := hi e (List.mem_cons_of_mem event he)
      simpa only [hmid _ inp.1,hmid _ inp.2.1,hmid _ (inp.2.2 row hr)] using
        ht e (List.mem_cons_of_mem event he) row hr
    obtain ⟨x,hx,hcX,hzX⟩ := ih (cnfCommonCoupledStep base state event) hoN hbN hsN hiN hcover
      (fun e he => hchoice e (List.mem_cons_of_mem event he)) middle hcM htN
    exact ⟨x,fun name hn => (hx name (hm name hn)).trans (hmid name hn),hcX,hzX.trans hzM⟩

theorem current_cnf_common_run_energy_sound {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (state : CnfCommonCoupledState) (events : List CnfCommonCoupledEvent)
    (hi : ∀ event∈events,cnfCommonCoupledInputs state.2.1 event)
    (hcover : ∀ name∈(cnfCommonCoupledRun base state events).2.1,∃ i,names i=name)
    (hchoice : ∀ event∈events,cnfCommonAuxChoice (event.1.2.map Prod.fst)=some event.2)
    (x : String → Bool) :
    0≤pesNamedFiniteEnergy names (cnfCommonCoupledRun base state events).2.2.2.2 x-
      pesNamedFiniteEnergy names state.2.2.2.2 x ∧
    (pesNamedFiniteEnergy names (cnfCommonCoupledRun base state events).2.2.2.2 x=
      pesNamedFiniteEnergy names state.2.2.2.2 x →
      ∀ event∈events,∀ row∈event.1.2,cnfCommonAuxTruth row.1
        (x event.1.1.1) (x event.1.1.2) (x row.2)=true) := by
  induction events generalizing state with
  | nil => exact ⟨by simp [cnfCommonCoupledRun],by simp⟩
  | cons event rest ih =>
    have inp := hi event List.mem_cons_self
    have hm := current_cnf_common_coupled_step_used_mono base state event
    have cov : ∀ name∈(cnfCommonCoupledStep base state event).2.1,∃ i,names i=name := by
      intro name hn
      exact hcover name (current_cnf_common_coupled_run_used_mono base
        (cnfCommonCoupledStep base state event) rest name hn)
    have hs := current_cnf_common_named_group_selected names event.1.1.1 event.1.1.2
      (pesFreshName state.2.1 ("s" ++ toString state.1)) event.1.2 event.2 state.2.2.2.2 x
      (cov _ (hm _ inp.1)) (cov _ (hm _ inp.2.1)) (cov _ List.mem_cons_self)
      (fun row hr => cov _ (hm _ (inp.2.2 row hr))) (hchoice event List.mem_cons_self)
    change 0≤pesNamedFiniteEnergy names (cnfCommonCoupledStep base state event).2.2.2.2 x-
      pesNamedFiniteEnergy names state.2.2.2.2 x ∧ _ at hs
    have hn := ih (cnfCommonCoupledStep base state event)
      (fun e he => current_cnf_common_coupled_inputs_mono _ _ e hm (hi e (List.mem_cons_of_mem event he)))
      hcover (fun e he => hchoice e (List.mem_cons_of_mem event he))
    change 0≤pesNamedFiniteEnergy names (cnfCommonCoupledRun base (cnfCommonCoupledStep base state event) rest).2.2.2.2 x-
      pesNamedFiniteEnergy names state.2.2.2.2 x ∧ _
    have hsN := hs.1
    have hnN := hn.1
    refine ⟨by omega,?_⟩
    intro hz e he row hr
    change pesNamedFiniteEnergy names (cnfCommonCoupledRun base (cnfCommonCoupledStep base state event) rest).2.2.2.2 x=
      pesNamedFiniteEnergy names state.2.2.2.2 x at hz
    have hzS : pesNamedFiniteEnergy names (cnfCommonCoupledStep base state event).2.2.2.2 x=
        pesNamedFiniteEnergy names state.2.2.2.2 x := by omega
    have hzR : pesNamedFiniteEnergy names (cnfCommonCoupledRun base (cnfCommonCoupledStep base state event) rest).2.2.2.2 x=
        pesNamedFiniteEnergy names (cnfCommonCoupledStep base state event).2.2.2.2 x := by omega
    rcases List.mem_cons.mp he with rfl|he
    · exact hs.2 hzS row hr
    · exact hn.2 hzR e he row hr

end CryptoQUBO
