module
-- Private draft; this dependency is the queued, not-yet-installed inventory bridge.
public import CryptoQUBO.CurrentPesLiteralPhysicalInventoryBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual emitted labels in source order. Equality prepends to the used registry,
-- whereas NF appends a block: this history records emission order independently.
def pesLiteralStepAllocatedNames (state : PesTaggedCallerState) :
    PesLiteralCallerOperation → List String
  | .equality _ _ candidate => [pesFreshName state.used candidate]
  | .nf call => List.ofFn (pesFreshAuxLabels state.used call.candidates)

def pesLiteralAllocatedNames : PesTaggedCallerState → List PesLiteralCallerOperation → List String
  | _,[] => []
  | state,op::rest => pesLiteralStepAllocatedNames state op ++
      pesLiteralAllocatedNames (pesLiteralCallerStep state op) rest

theorem current_pes_literal_step_allocations_nodup (state : PesTaggedCallerState)
    (op : PesLiteralCallerOperation) : (pesLiteralStepAllocatedNames state op).Nodup := by
  cases op with
  | equality C limit candidate => simp [pesLiteralStepAllocatedNames]
  | nf call => exact List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective _ _)

theorem current_pes_literal_step_allocations_unused (state : PesTaggedCallerState)
    (op : PesLiteralCallerOperation) :
    ∀ name∈pesLiteralStepAllocatedNames state op, name∉state.used := by
  cases op with
  | equality C limit candidate =>
    intro name hn
    have he : name=pesFreshName state.used candidate := by simpa [pesLiteralStepAllocatedNames] using hn
    subst name
    exact current_pes_fresh_unused state.used candidate
  | nf call =>
    intro name hn
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hn
    exact current_pes_fresh_aux_disjoint state.used call.candidates j

theorem current_pes_literal_step_allocations_reserved (state : PesTaggedCallerState)
    (op : PesLiteralCallerOperation) :
    ∀ name∈pesLiteralStepAllocatedNames state op, name∈(pesLiteralCallerStep state op).used := by
  cases op with
  | equality C limit candidate =>
    intro name hn
    have he : name=pesFreshName state.used candidate := by simpa [pesLiteralStepAllocatedNames] using hn
    subst name
    exact List.mem_cons_self
  | nf call =>
    intro name hn
    exact List.mem_append_right _ hn

-- These facts require no ready dictionary, positive arity, distinct initial
-- registry or assumption about candidate-name collisions.
theorem current_pes_literal_allocations_unused (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈pesLiteralAllocatedNames state operations, name∉state.used := by
  induction operations generalizing state with
  | nil => simp [pesLiteralAllocatedNames]
  | cons op rest ih =>
    intro name hn hu
    rcases List.mem_append.mp hn with head | tail
    · exact current_pes_literal_step_allocations_unused state op name head hu
    · exact ih (pesLiteralCallerStep state op) name tail
        (current_pes_literal_step_used_mono state op name hu)

theorem current_pes_literal_allocations_nodup (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    (pesLiteralAllocatedNames state operations).Nodup := by
  induction operations generalizing state with
  | nil => simp [pesLiteralAllocatedNames]
  | cons op rest ih =>
    change (pesLiteralStepAllocatedNames state op ++
      pesLiteralAllocatedNames (pesLiteralCallerStep state op) rest).Nodup
    rw [List.nodup_append]
    refine ⟨current_pes_literal_step_allocations_nodup state op,ih _,?_⟩
    intro name hn other ho he
    exact current_pes_literal_allocations_unused (pesLiteralCallerStep state op) rest other ho
      (he ▸ current_pes_literal_step_allocations_reserved state op name hn)

theorem current_pes_literal_allocation_index_injective (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    Function.Injective (pesLiteralAllocatedNames state operations).get :=
  List.nodup_iff_injective_get.mp (current_pes_literal_allocations_nodup state operations)

theorem current_pes_literal_recorded_nf_allocated (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ entry∈pesLiteralRecordedNfCalls state operations, ∀ j,
      pesFreshAuxLabels entry.1.used entry.2.candidates j∈
        pesLiteralAllocatedNames state operations := by
  induction operations generalizing state with
  | nil =>
    intro entry hc
    simp only [pesLiteralRecordedNfCalls,List.not_mem_nil] at hc
  | cons op rest ih =>
    intro entry hc j
    cases op with
    | equality C limit candidate =>
      exact List.mem_append_right _ (ih _ entry hc j)
    | nf call =>
      change entry∈(state,call)::pesLiteralRecordedNfCalls
        (pesLiteralCallerStep state (.nf call)) rest at hc
      rcases List.mem_cons.mp hc with rfl | hc
      · exact List.mem_append_left _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
      · exact List.mem_append_right _ (ih _ entry hc j)

end CryptoQUBO
