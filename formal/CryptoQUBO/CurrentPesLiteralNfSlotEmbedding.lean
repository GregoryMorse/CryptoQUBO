module
public import CryptoQUBO.CurrentPesLiteralAllocationHistoryBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Occurrences are indexed even when two calls have identical payloads.
def pesLiteralNfAllocatedNames (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) : List String :=
  (pesLiteralRecordedNfCalls state operations).flatMap
    (fun entry => List.ofFn (pesFreshAuxLabels entry.1.used entry.2.candidates))

def PesLiteralNfSlots (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) : Type :=
  Σ i : Fin (pesLiteralRecordedNfCalls state operations).length,
    Fin (pesProducerWidth ((pesLiteralRecordedNfCalls state operations).get i).2.arity)

def pesLiteralNfSlotName (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) : String :=
  let entry := (pesLiteralRecordedNfCalls state operations).get slot.1
  pesFreshAuxLabels entry.1.used entry.2.candidates slot.2

theorem current_pes_literal_nf_allocations_sublist (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    List.Sublist (pesLiteralNfAllocatedNames state operations) (pesLiteralAllocatedNames state operations) := by
  induction operations generalizing state with
  | nil => exact List.Sublist.refl _
  | cons op rest ih =>
    cases op with
    | equality C limit candidate =>
      exact (ih _).trans (List.sublist_append_right _ _)
    | nf call =>
      change List.Sublist (List.ofFn (pesFreshAuxLabels state.used call.candidates) ++
        pesLiteralNfAllocatedNames (pesLiteralCallerStep state (.nf call)) rest) _
      exact List.Sublist.append (List.Sublist.refl _) (ih _)

theorem current_pes_literal_nf_allocations_nodup (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    (pesLiteralNfAllocatedNames state operations).Nodup :=
  (current_pes_literal_allocations_nodup state operations).sublist
    (current_pes_literal_nf_allocations_sublist state operations)

theorem current_pes_literal_nf_slot_name_injective (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    Function.Injective (pesLiteralNfSlotName state operations) := by
  intro a b he
  rcases a with ⟨i,j⟩
  rcases b with ⟨k,l⟩
  simp only [pesLiteralNfSlotName] at he
  have hp := (List.nodup_flatMap.mp
    (current_pes_literal_nf_allocations_nodup state operations)).2
  have hi : i=k := by
    rcases lt_trichotomy i k with hlt | heq | hgt
    · have hd := hp.rel_get_of_lt hlt
      exact False.elim (List.disjoint_left.mp hd
        (List.mem_ofFn.mpr ⟨j,rfl⟩) (he.symm ▸ List.mem_ofFn.mpr ⟨l,rfl⟩))
    · exact heq
    · have hd := hp.rel_get_of_lt hgt
      exact False.elim (List.disjoint_left.mp hd
        (List.mem_ofFn.mpr ⟨l,rfl⟩) (he ▸ List.mem_ofFn.mpr ⟨j,rfl⟩))
  subst k
  have hj : j=l := current_pes_fresh_aux_injective _ _ he
  subst l
  rfl

theorem current_pes_literal_allocations_final_reserved (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈pesLiteralAllocatedNames state operations,
      name∈(pesLiteralCallerRun state operations).used := by
  induction operations generalizing state with
  | nil => simp [pesLiteralAllocatedNames]
  | cons op rest ih =>
    intro name hn
    rcases List.mem_append.mp hn with head | tail
    · exact current_pes_literal_run_used_mono (pesLiteralCallerStep state op) rest name
        (current_pes_literal_step_allocations_reserved state op name head)
    · exact ih _ name tail

theorem current_pes_literal_nf_slot_allocated (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) :
    pesLiteralNfSlotName state operations slot∈pesLiteralAllocatedNames state operations :=
  current_pes_literal_recorded_nf_allocated state operations _
    (List.get_mem _ _) slot.2

theorem current_pes_literal_nf_slot_initial_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) :
    pesLiteralNfSlotName state operations slot∉state.used :=
  current_pes_literal_allocations_unused state operations _
    (current_pes_literal_nf_slot_allocated state operations slot)

-- An actual finite embedding into the sorted final caller inventory, rather
-- than an externally supplied variable map or a cardinality-only bound.
noncomputable def pesLiteralNfSlotInventoryIndex (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) :
    Fin (pesLiteralPhysicalInventory state operations).card :=
  Classical.choose (current_pes_literal_inventory_covers state operations _
    (current_pes_literal_allocations_final_reserved state operations _
      (current_pes_literal_nf_slot_allocated state operations slot)))

theorem current_pes_literal_nf_slot_inventory_name (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (slot : PesLiteralNfSlots state operations) :
    pesLiteralPhysicalInventoryNames state operations
      (pesLiteralNfSlotInventoryIndex state operations slot)=pesLiteralNfSlotName state operations slot :=
  Classical.choose_spec (current_pes_literal_inventory_covers state operations _
    (current_pes_literal_allocations_final_reserved state operations _
      (current_pes_literal_nf_slot_allocated state operations slot)))

theorem current_pes_literal_nf_slot_inventory_injective (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    Function.Injective (pesLiteralNfSlotInventoryIndex state operations) := by
  intro a b he
  apply current_pes_literal_nf_slot_name_injective state operations
  rw [←current_pes_literal_nf_slot_inventory_name state operations a,
    ←current_pes_literal_nf_slot_inventory_name state operations b,he]

end CryptoQUBO
