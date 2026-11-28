module
public import CryptoQUBO.CurrentCnfPreludeIncomingState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

noncomputable def cnfPreludeCoveredCalls {N : Nat} (names : Fin N → String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation)
    (hp : PesLiteralOperationsPositive operations)
    (hw : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ i,∃ v,names v=entry.2.wires i)
    (ha : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ j,∃ v,names v=pesFreshAuxLabels entry.1.used entry.2.candidates j) :
    Fin (pesLiteralRecordedNfCalls state operations).length → PesJointNfCall N := fun i =>
  pesLiteralJointCall names ((pesLiteralRecordedNfCalls state operations).get i)
    (current_pes_literal_recorded_nf_positive state operations hp _ (List.get_mem _ _))
    (hw _ (List.get_mem _ _)) (ha _ (List.get_mem _ _))

theorem current_cnf_prelude_covered_sparse_run {N : Nat} (names : Fin N → String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation)
    (hp : PesLiteralOperationsPositive operations)
    (hw : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ i,∃ v,names v=entry.2.wires i)
    (ha : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ j,∃ v,names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (initial : PesNamedSparseState String) :
    pesJointNfRun names initial (List.ofFn (cnfPreludeCoveredCalls names state operations hp hw ha))=
      pesLiteralNamedSparseRun state operations initial := by
  let calls := cnfPreludeCoveredCalls names state operations hp hw ha
  let entries := pesLiteralRecordedNfCalls state operations
  have hm : (List.ofFn calls).map (fun call => fun sparse : PesNamedSparseState String =>
      pesNamedEmit names sparse (pesJointNfTerms call))=
      entries.map (fun entry => fun sparse => pesLiteralNfNamedEmit entry sparse) := by
    rw [List.map_ofFn]
    have he : (fun i => (fun sparse : PesNamedSparseState String =>
        pesNamedEmit names sparse (pesJointNfTerms (calls i))))=
        ((fun entry => fun sparse => pesLiteralNfNamedEmit entry sparse) ∘ entries.get) := by
      funext i sparse
      exact current_pes_literal_joint_call_named_emit _ _ _ _ _ sparse
    change List.ofFn (fun i => fun sparse => pesNamedEmit names sparse (pesJointNfTerms (calls i)))=_
    rw [he,←List.map_ofFn,List.ofFn_get]
  have hf := congrArg (fun fs : List (PesNamedSparseState String → PesNamedSparseState String) =>
    fs.foldl (fun sparse f => f sparse) initial) hm
  rw [current_pes_literal_named_sparse_recorded]
  simpa only [List.foldl_map,pesJointNfRun,calls,entries] using hf

theorem current_cnf_prelude_covered_energy_zero {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (hp : PesLiteralOperationsPositive operations)
    (hv : ∀ name∈(pesLiteralCallerRun state operations).used,∃ i,names i=name)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol)
    (ho : ∀ op∈operations,PesLiteralNfRelation (fun name => (sol name).getD false) op)
    (initial : PesNamedSparseState String) :
    pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial)
      (fun name => (sol name).getD false)=pesNamedFiniteEnergy names initial (fun name => (sol name).getD false) := by
  have hw := fun entry he i => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).1 i)
  have hb := fun entry he j => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).2 j)
  rw [←current_cnf_prelude_covered_sparse_run names state operations hp hw hb initial]
  apply (current_pes_joint_run_zero_all names initial _ _).mpr
  intro call hm
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hm
  exact current_cnf_prelude_adapted_zero _ _ _ _ _ _
    (current_cnf_prelude_recorded_consistent_bits state seeds operations h ha sol hc _ (List.get_mem _ _))
    (current_cnf_prelude_recorded_relations state operations _ ho _ (List.get_mem _ _))

theorem current_cnf_prelude_covered_energy_lower {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (hp : PesLiteralOperationsPositive operations)
    (hv : ∀ name∈(pesLiteralCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial) x := by
  have hw := fun entry he i => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).1 i)
  have hb := fun entry he j => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).2 j)
  rw [←current_cnf_prelude_covered_sparse_run names state operations hp hw hb initial,current_pes_joint_run_energy]
  have hn := current_pes_joint_penalty_sum_nonnegative names
    (List.ofFn (cnfPreludeCoveredCalls names state operations hp hw hb)) x
  omega

end CryptoQUBO
