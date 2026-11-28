module
public import CryptoQUBO.CurrentPesLiteralEqualitySeparation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_literal_joint_call_auxiliary_name {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (j : Fin (pesProducerWidth ((pesLiteralJointCall names entry hp hw ha).k+1))) :
    names ((pesLiteralJointCall names entry hp hw ha).auxiliary j)=
      pesFreshAuxLabels entry.1.used entry.2.candidates
        (Fin.cast (congrArg pesProducerWidth (current_pes_literal_joint_call_arity names entry hp hw ha)) j) := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k => exact Classical.choose_spec (ha j)

theorem current_pes_literal_joint_call_input_name {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (j : Fin ((pesLiteralJointCall names entry hp hw ha).k+1)) :
    names ((pesLiteralJointCall names entry hp hw ha).inputs j)=
      entry.2.wires (Fin.cast (current_pes_literal_joint_call_arity names entry hp hw ha) j) := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k => exact Classical.choose_spec (hw j)

noncomputable def pesLiteralJointCalls (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) :
    Fin (pesLiteralRecordedNfCalls state operations).length →
      PesJointNfCall (pesLiteralPhysicalInventory state operations).card := fun i =>
  pesLiteralJointCall (pesLiteralPhysicalInventoryNames state operations)
    ((pesLiteralRecordedNfCalls state operations).get i)
    (current_pes_literal_recorded_nf_positive state operations hp _ (List.get_mem _ _))
    (current_pes_literal_recorded_nf_inventory seeds state operations h ha _ (List.get_mem _ _)).1
    (current_pes_literal_recorded_nf_inventory seeds state operations h ha _ (List.get_mem _ _)).2

theorem current_pes_literal_joint_calls_arity (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (i : Fin (pesLiteralRecordedNfCalls state operations).length) :
    (pesLiteralJointCalls state operations seeds h ha hp i).k+1=
      ((pesLiteralRecordedNfCalls state operations).get i).2.arity :=
  current_pes_literal_joint_call_arity _ _ _ _ _

noncomputable def pesLiteralJointSlotToLiteral (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (slot : PesJointAuxSlots (pesLiteralJointCalls state operations seeds h ha hp)) :
    PesLiteralNfSlots state operations :=
  ⟨slot.1,Fin.cast (congrArg pesProducerWidth
    (current_pes_literal_joint_calls_arity state operations seeds h ha hp slot.1)) slot.2⟩

theorem current_pes_literal_joint_slot_to_literal_injective (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) :
    Function.Injective (pesLiteralJointSlotToLiteral state operations seeds h ha hp) := by
  rintro ⟨i,j⟩ ⟨k,l⟩ he
  have hi : i=k := congrArg Sigma.fst he
  subst k
  have hj : j=l := Fin.ext (congrArg (fun s : PesLiteralNfSlots state operations => s.2.val) he)
  subst l
  rfl

theorem current_pes_literal_joint_slot_name (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (slot : PesJointAuxSlots (pesLiteralJointCalls state operations seeds h ha hp)) :
    pesJointAuxName (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp) slot=
    pesLiteralNfSlotName state operations
      (pesLiteralJointSlotToLiteral state operations seeds h ha hp slot) :=
  current_pes_literal_joint_call_auxiliary_name _ _ _ _ _ slot.2

theorem current_pes_literal_joint_aux_name_injective (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) :
    Function.Injective (pesJointAuxName (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp)) := by
  intro a b he
  simp only [current_pes_literal_joint_slot_name] at he
  exact current_pes_literal_joint_slot_to_literal_injective state operations seeds h ha hp
    (current_pes_literal_nf_slot_name_injective state operations he)

theorem current_pes_literal_joint_aux_reserved_disjoint (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (slot : PesJointAuxSlots (pesLiteralJointCalls state operations seeds h ha hp)) :
    pesJointAuxName (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp) slot∉
        state.used++pesLiteralEqualityAllocatedNames state operations := by
  rw [current_pes_literal_joint_slot_name]
  intro hm
  rcases List.mem_append.mp hm with initial | equality
  · exact current_pes_literal_nf_slot_initial_disjoint state operations _ initial
  · exact current_pes_literal_nf_slot_equality_disjoint state operations _ equality

end CryptoQUBO
