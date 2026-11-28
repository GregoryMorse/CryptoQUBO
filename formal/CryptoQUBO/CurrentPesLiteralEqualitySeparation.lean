module
public import CryptoQUBO.CurrentPesLiteralNfSlotEmbedding
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesLiteralEqualityAllocatedNames : PesTaggedCallerState →
    List PesLiteralCallerOperation → List String
  | _,[] => []
  | state,op::rest =>
    let tail := pesLiteralEqualityAllocatedNames (pesLiteralCallerStep state op) rest
    match op with
    | .equality _ _ candidate => pesFreshName state.used candidate::tail
    | .nf _ => tail

theorem current_pes_literal_equality_names_allocated (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈pesLiteralEqualityAllocatedNames state operations,
      name∈pesLiteralAllocatedNames state operations := by
  induction operations generalizing state with
  | nil => simp [pesLiteralEqualityAllocatedNames]
  | cons op rest ih =>
    intro name hn
    cases op with
    | equality C limit candidate =>
      rcases List.mem_cons.mp hn with rfl | tail
      · exact List.mem_append_left _ (List.mem_cons_self)
      · exact List.mem_append_right _ (ih _ name tail)
    | nf call => exact List.mem_append_right _ (ih _ name hn)

theorem current_pes_literal_equality_names_initial_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈pesLiteralEqualityAllocatedNames state operations, name∉state.used := by
  intro name hn
  exact current_pes_literal_allocations_unused state operations name
    (current_pes_literal_equality_names_allocated state operations name hn)

theorem current_pes_literal_nf_names_initial_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈pesLiteralNfAllocatedNames state operations, name∉state.used := by
  intro name hn
  exact current_pes_literal_allocations_unused state operations name
    ((current_pes_literal_nf_allocations_sublist state operations).subset hn)

theorem current_pes_literal_nf_equality_names_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    List.Disjoint (pesLiteralNfAllocatedNames state operations)
      (pesLiteralEqualityAllocatedNames state operations) := by
  induction operations generalizing state with
  | nil => simp [pesLiteralNfAllocatedNames,pesLiteralRecordedNfCalls]
  | cons op rest ih =>
    apply List.disjoint_left.mpr
    intro name hnf heq
    cases op with
    | equality C limit candidate =>
      rcases List.mem_cons.mp heq with rfl | tail
      · exact current_pes_literal_nf_names_initial_disjoint
          (pesLiteralCallerStep state (.equality C limit candidate)) rest _ hnf
          (List.mem_cons_self)
      · exact List.disjoint_left.mp (ih _) hnf tail
    | nf call =>
      change name∈List.ofFn (pesFreshAuxLabels state.used call.candidates) ++
        pesLiteralNfAllocatedNames (pesLiteralCallerStep state (.nf call)) rest at hnf
      rcases List.mem_append.mp hnf with head | tail
      · exact current_pes_literal_equality_names_initial_disjoint
          (pesLiteralCallerStep state (.nf call)) rest name heq
          (List.mem_append_right _ head)
      · exact List.disjoint_left.mp (ih _) tail heq

theorem current_pes_literal_nf_slot_equality_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) :
    pesLiteralNfSlotName state operations slot∉pesLiteralEqualityAllocatedNames state operations := by
  apply List.disjoint_left.mp (current_pes_literal_nf_equality_names_disjoint state operations)
  exact List.mem_flatMap.mpr ⟨_,List.get_mem _ _,List.mem_ofFn.mpr ⟨slot.2,rfl⟩⟩

end CryptoQUBO
