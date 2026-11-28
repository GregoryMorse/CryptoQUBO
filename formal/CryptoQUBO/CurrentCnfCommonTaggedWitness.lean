module
public import CryptoQUBO.CurrentCnfShortTaggedMetadata
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfCommonTaggedReady (base : Nat) : CnfCommonCoupledState → List CnfCommonCoupledEvent → Prop
  | _,[] => True
  | state,event::rest => cnfCommonCoupledInputs state.2.1 event ∧
      CnfCommonTaggedReady base (cnfCommonCoupledStep base state event) rest

theorem current_cnf_short_tagged_reserved_mono (used larger : List String)
    (metadata : String → Option PesTaggedMetadata) (h : cnfPreludeTaggedReserved used metadata)
    (hm : ∀ name∈used,name∈larger) : cnfPreludeTaggedReserved larger metadata := by
  intro name value he
  obtain ⟨hn,hd⟩ := h name value he
  exact ⟨hm name hn,fun dep hh => hm dep (hd dep hh)⟩

theorem current_cnf_common_step_binary_reserved (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (h : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hi : cnfCommonCoupledInputs state.2.1 event) :
    cnfShortBinaryReserved (cnfCommonCoupledStep base state event).2.1
      (cnfCommonCoupledStep base state event).2.2.2.1 :=
  current_cnf_short_binary_reserved_update state.2.1 state.2.2.2.1 h _ _ _ _ hi.1 hi.2.1

theorem current_cnf_common_step_tagged_witness (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved state.2.1 old)
    (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hi : cnfCommonCoupledInputs state.2.1 event) (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old state.2.2.2.1) original) :
    ∃ x : String → Bool,(∀ name∈state.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonCoupledStep base state event).2.2.2.1) x := by
  let aux := pesFreshName state.2.1 ("s" ++ toString state.1)
  let x := cnfCommonFreshWitness original aux event.1.1.1 event.1.1.2 event.2
  have hf : aux∉state.2.1 := current_pes_fresh_unused _ _
  have hx : ∀ name∈state.2.1,x name=original name :=
    current_cnf_common_fresh_witness_used original aux _ _ _ state.2.1 hf
  have hcx := current_cnf_prelude_tagged_consistency_frame state.2.1 _
    (current_cnf_short_tagged_reserved state.2.1 old _ ho hb) x original hx hc
  refine ⟨x,hx,?_⟩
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

theorem current_cnf_common_run_tagged_witness (base : Nat) (state : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) (old : String → Option PesTaggedMetadata)
    (ho : cnfPreludeTaggedReserved state.2.1 old)
    (hb : cnfShortBinaryReserved state.2.1 state.2.2.2.1)
    (hi : CnfCommonTaggedReady base state events) (original : String → Bool)
    (hc : cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old state.2.2.2.1) original) :
    ∃ x : String → Bool,(∀ name∈state.2.1,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfCommonCoupledRun base state events).2.2.2.1) x := by
  induction events generalizing state original with
  | nil => exact ⟨original,fun _ _ => rfl,hc⟩
  | cons event rest ih =>
    obtain ⟨middle,hm,hcM⟩ := current_cnf_common_step_tagged_witness base state event old ho hb hi.1 original hc
    have hoNext := current_cnf_short_tagged_reserved_mono _ _ old ho
      (current_cnf_common_coupled_step_used_mono base state event)
    obtain ⟨x,hx,hcX⟩ := ih (cnfCommonCoupledStep base state event) hoNext
      (current_cnf_common_step_binary_reserved base state event hb hi.1) hi.2 middle hcM
    refine ⟨x,?_,hcX⟩
    intro name hn
    exact (hx name (current_cnf_common_coupled_step_used_mono base state event name hn)).trans (hm name hn)

end CryptoQUBO
