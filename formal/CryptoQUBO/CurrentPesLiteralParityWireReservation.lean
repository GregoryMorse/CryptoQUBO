module
public import CryptoQUBO.CurrentPesLiteralJointSlotAdapter
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_literal_recorded_nf_append (state : PesTaggedCallerState)
    (first rest : List PesLiteralCallerOperation) :
    pesLiteralRecordedNfCalls state (first++rest)=pesLiteralRecordedNfCalls state first ++
      pesLiteralRecordedNfCalls (pesLiteralCallerRun state first) rest := by
  induction first generalizing state with
  | nil => simp [pesLiteralRecordedNfCalls,pesLiteralCallerRun]
  | cons op first ih =>
    cases op <;> simp [pesLiteralRecordedNfCalls,pesLiteralCallerRun,List.foldl_cons,ih]

theorem current_pes_literal_equality_names_append (state : PesTaggedCallerState)
    (first rest : List PesLiteralCallerOperation) :
    pesLiteralEqualityAllocatedNames state (first++rest)=pesLiteralEqualityAllocatedNames state first ++
      pesLiteralEqualityAllocatedNames (pesLiteralCallerRun state first) rest := by
  induction first generalizing state with
  | nil => simp [pesLiteralEqualityAllocatedNames,pesLiteralCallerRun]
  | cons op first ih =>
    cases op <;> simp [pesLiteralEqualityAllocatedNames,pesLiteralCallerRun,List.foldl_cons,ih]

-- The finite XOR producer only feeds original row labels or equality labels to
-- NF. This property is stronger than generic caller availability.
theorem current_pes_literal_parity_nf_wires_reserved (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (reserved : List String) (hi : ∀ p∈C,p.2∈reserved) :
    ∀ entry∈pesLiteralRecordedNfCalls state operations, ∀ i,
      entry.2.wires i∈reserved++pesLiteralEqualityAllocatedNames state operations := by
  induction trace generalizing reserved with
  | stop state C hstop =>
    intro entry he i
    have heq : entry=(state,pesLiteralNfCall C (nfCandidate C.length state.counter)) := by
      simpa [pesLiteralRecordedNfCalls] using he
    subst entry
    exact List.mem_append_left _ (hi (C.get i) (List.get_mem _ _))
  | split state C rest hloop tail ih =>
    let eqname := pesFreshName state.used (eqCandidate state.counter)
    let pair := pesLiteralLoopPair state C limit eqCandidate nfCandidate
    have hi' : ∀ p∈pesLiteralLoopResidual state C limit eqCandidate,
        p.2∈reserved++[eqname] := by
      intro p hp
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_append_left _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,eqname) := by simpa [eqname] using fresh
        subst p
        exact List.mem_append_right _ (List.mem_cons_self)
    have ht := ih (reserved++[eqname]) hi'
    have heq : pesLiteralEqualityAllocatedNames state (pair++rest)=
        eqname::pesLiteralEqualityAllocatedNames (pesLiteralCallerRun state pair) rest := by
      rw [current_pes_literal_equality_names_append]
      simp [pair,eqname,pesLiteralLoopPair,pesLiteralSplitPair,pesLiteralEqualityAllocatedNames]
    intro entry he i
    rw [current_pes_literal_recorded_nf_append] at he
    rw [heq]
    rcases List.mem_append.mp he with first | later
    · have he : entry=(pesLiteralCallerStep state (.equality C limit (eqCandidate state.counter)),
          pesLiteralNfCall ((true,eqname)::C.take (limit-1))
            (nfCandidate ((C.take (limit-1)).length+1) (state.counter+1))) := by
        simpa [pair,eqname,pesLiteralLoopPair,pesLiteralSplitPair,pesLiteralRecordedNfCalls] using first
      subst entry
      have hm := List.get_mem ((true,eqname)::C.take (limit-1)) i
      rcases List.mem_cons.mp hm with fresh | old
      · have hw : (((true,eqname)::C.take (limit-1)).get i).2=eqname := congrArg Prod.snd fresh
        change (((true,eqname)::C.take (limit-1)).get i).2∈_
        rw [hw]
        exact List.mem_append_right _ (List.mem_cons_self)
      · exact List.mem_append_left _ (hi _ (List.mem_of_mem_take old))
    · simpa only [List.append_assoc,List.singleton_append] using ht entry later i

end CryptoQUBO
