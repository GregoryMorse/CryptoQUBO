module
public import CryptoQUBO.CurrentCnfCommonCoupledStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonCoupledRun (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) : CnfCommonCoupledState :=
  events.foldl (cnfCommonCoupledStep base) initial

theorem current_cnf_common_coupled_run_used_mono (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    ∀ name∈initial.2.1,name∈(cnfCommonCoupledRun base initial events).2.1 := by
  induction events generalizing initial with
  | nil => exact fun _ hm => hm
  | cons event rest ih =>
    intro name hm
    exact ih _ name (current_cnf_common_coupled_step_used_mono base initial event name hm)

theorem current_cnf_common_coupled_run_reserved (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) (hi : cnfCommonCoupledReserved initial)
    (he : ∀ event∈events,cnfCommonCoupledInputs initial.2.1 event) :
    cnfCommonCoupledReserved (cnfCommonCoupledRun base initial events) := by
  induction events generalizing initial with
  | nil => exact hi
  | cons event rest ih =>
    apply ih
    · exact current_cnf_common_coupled_step_reserved base initial event hi (he event (by simp))
    · intro e hm
      exact current_cnf_common_coupled_inputs_mono _ _ e
        (current_cnf_common_coupled_step_used_mono base initial event)
        (he e (List.mem_cons_of_mem event hm))

theorem current_cnf_common_coupled_run_counter (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    (cnfCommonCoupledRun base initial events).1=initial.1+events.length := by
  induction events generalizing initial with
  | nil => simp [cnfCommonCoupledRun]
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base initial event) rest).1=_
    rw [ih]
    simp only [cnfCommonCoupledStep,List.length_cons]
    omega

theorem current_cnf_common_coupled_run_used_exact (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    (cnfCommonCoupledRun base initial events).2.1=
      (cnfCommonAllocationLabels initial.2.1 initial.1 events.length).reverse++initial.2.1 := by
  induction events generalizing initial with
  | nil => simp [cnfCommonCoupledRun,cnfCommonAllocationLabels]
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base initial event) rest).2.1=_
    rw [ih]
    simp [cnfCommonCoupledStep,cnfCommonAllocationLabels,List.reverse_cons,List.append_assoc]

theorem current_cnf_common_coupled_run_varmap_exact (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    (cnfCommonCoupledRun base initial events).2.2.1=
      cnfCommonAllocationVarMap base initial.1 initial.2.2.1
        (cnfCommonAllocationLabels initial.2.1 initial.1 events.length) := by
  induction events generalizing initial with
  | nil => rfl
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base initial event) rest).2.2.1=_
    rw [ih]
    rfl

theorem current_cnf_common_coupled_run_varmap_original_frame (base : Nat)
    (initial : CnfCommonCoupledState) (events : List CnfCommonCoupledEvent)
    (hb : ∀ k,initial.2.2.1 k≠none → k≤base) :
    ∀ k,initial.2.2.1 k≠none →
      (cnfCommonCoupledRun base initial events).2.2.1 k=initial.2.2.1 k := by
  rw [current_cnf_common_coupled_run_varmap_exact]
  exact current_cnf_common_allocation_varmap_original_frame _ _ _ _ hb

def cnfCommonAllocatedStoreRun (events : List CnfCommonCoupledEvent) (labels : List String)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  match events,labels with
  | event::rest,name::names => cnfCommonAllocatedStoreRun rest names
      (cnfCommonNamedGroupRun event.1.1.1 event.1.1.2 name event.1.2 event.2 initial)
  | _,_ => initial

def cnfCommonAllocatedMetadataRun (events : List CnfCommonCoupledEvent) (labels : List String)
    (initial : String → Option ((String × String) × Nat)) : String → Option ((String × String) × Nat) :=
  match events,labels with
  | event::rest,name::names => cnfCommonAllocatedMetadataRun rest names
      (cnfCommonSubmapUpdate initial name event.1.1.1 event.1.1.2 event.2)
  | _,_ => initial

theorem current_cnf_common_coupled_run_store_exact (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    (cnfCommonCoupledRun base initial events).2.2.2.2=
      cnfCommonAllocatedStoreRun events
        (cnfCommonAllocationLabels initial.2.1 initial.1 events.length) initial.2.2.2.2 := by
  induction events generalizing initial with
  | nil => rfl
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base initial event) rest).2.2.2.2=_
    rw [ih]
    rfl

theorem current_cnf_common_coupled_run_metadata_exact (base : Nat) (initial : CnfCommonCoupledState)
    (events : List CnfCommonCoupledEvent) :
    (cnfCommonCoupledRun base initial events).2.2.2.1=
      cnfCommonAllocatedMetadataRun events
        (cnfCommonAllocationLabels initial.2.1 initial.1 events.length) initial.2.2.2.1 := by
  induction events generalizing initial with
  | nil => rfl
  | cons event rest ih =>
    change (cnfCommonCoupledRun base (cnfCommonCoupledStep base initial event) rest).2.2.2.1=_
    rw [ih]
    rfl

end CryptoQUBO
