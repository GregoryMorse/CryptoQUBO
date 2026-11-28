module
public import CryptoQUBO.CurrentCnfCommonStoreReservation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfCommonCoupledEvent : Type := ((String × String) × List (Fin 8 × String)) × Fin 10

def CnfCommonCoupledState : Type := Nat × List String × (Nat → Option String) ×
  (String → Option ((String × String) × Nat)) × PesNamedSparseState String

def cnfCommonCoupledInputs (used : List String) (event : CnfCommonCoupledEvent) : Prop :=
  event.1.1.1∈used ∧ event.1.1.2∈used ∧ ∀ row∈event.1.2,row.2∈used

def cnfCommonCoupledReserved (state : CnfCommonCoupledState) : Prop :=
  (∀ key name,state.2.2.1 key=some name → name∈state.2.1) ∧
  (∀ name value,state.2.2.2.1 name=some value →
    name∈state.2.1 ∧ value.1.1∈state.2.1 ∧ value.1.2∈state.2.1) ∧
  cnfCommonStoreReserved state.2.1 state.2.2.2.2

def cnfCommonCoupledStep (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) : CnfCommonCoupledState :=
  let name := pesFreshName state.2.1 ("s" ++ toString state.1)
  (state.1+1,name::state.2.1,
    Function.update state.2.2.1 (cnfCommonAllocationKey base state.1 0) (some name),
    cnfCommonSubmapUpdate state.2.2.2.1 name event.1.1.1 event.1.1.2 event.2,
    cnfCommonNamedGroupRun event.1.1.1 event.1.1.2 name event.1.2 event.2 state.2.2.2.2)

theorem current_cnf_common_coupled_inputs_mono (used larger : List String)
    (event : CnfCommonCoupledEvent) (hsub : ∀ name∈used,name∈larger)
    (h : cnfCommonCoupledInputs used event) : cnfCommonCoupledInputs larger event := by
  exact ⟨hsub _ h.1,hsub _ h.2.1,fun row hm => hsub _ (h.2.2 row hm)⟩

theorem current_cnf_common_coupled_step_used_mono (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) :
    ∀ name∈state.2.1,name∈(cnfCommonCoupledStep base state event).2.1 := by
  intro name hm
  exact List.mem_cons_of_mem _ hm

theorem current_cnf_common_coupled_step_reserved (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (h : cnfCommonCoupledReserved state)
    (he : cnfCommonCoupledInputs state.2.1 event) :
    cnfCommonCoupledReserved (cnfCommonCoupledStep base state event) := by
  rcases state with ⟨idx,used,vm,metadata,store⟩
  obtain ⟨hv,hm,hs⟩ := h
  obtain ⟨ha,hb,hr⟩ := he
  let name := pesFreshName used ("s" ++ toString idx)
  change (∀ key value,Function.update vm (cnfCommonAllocationKey base idx 0) (some name) key=some value →
      value∈name::used) ∧
    (∀ key value,cnfCommonSubmapUpdate metadata name event.1.1.1 event.1.1.2 event.2 key=some value →
      key∈name::used ∧ value.1.1∈name::used ∧ value.1.2∈name::used) ∧
    cnfCommonStoreReserved (name::used)
      (cnfCommonNamedGroupRun event.1.1.1 event.1.1.2 name event.1.2 event.2 store)
  refine ⟨?_,?_,?_⟩
  · intro key value hx
    by_cases hk : key=cnfCommonAllocationKey base idx 0
    · subst key
      have hh : name=value := by simpa using hx
      simp [←hh]
    · have hh : vm key=some value := by simpa [hk] using hx
      exact List.mem_cons_of_mem _ (hv key value hh)
  · intro key value hx
    by_cases hk : key=name
    · subst key
      have hh : ((event.1.1.1,event.1.1.2),cnfCommonSubMask event.2)=value := by
        simpa [cnfCommonSubmapUpdate] using hx
      subst value
      exact ⟨by simp,List.mem_cons_of_mem _ ha,List.mem_cons_of_mem _ hb⟩
    · have hh : metadata key=some value := by simpa [cnfCommonSubmapUpdate,hk] using hx
      have hold := hm key value hh
      exact ⟨List.mem_cons_of_mem _ hold.1,List.mem_cons_of_mem _ hold.2.1,List.mem_cons_of_mem _ hold.2.2⟩
  · apply current_cnf_common_named_group_reserved
    · exact current_cnf_common_store_reserved_mono used (name::used) store
        (fun _ hh => List.mem_cons_of_mem _ hh) hs
    · exact List.mem_cons_of_mem _ ha
    · exact List.mem_cons_of_mem _ hb
    · simp
    · intro row hrow
      exact List.mem_cons_of_mem _ (hr row hrow)

end CryptoQUBO
