module
public import CryptoQUBO.CurrentCnfPreludeConsistentBits
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_recorded_relations (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (x : String → Bool)
    (ho : ∀ op∈operations,PesLiteralNfRelation x op) :
    ∀ entry∈pesLiteralRecordedNfCalls state operations,
      population entry.2.arity (fun i => Bool.xor (x (entry.2.wires i)) (entry.2.flags i))%2=1 := by
  induction operations generalizing state with
  | nil => simp [pesLiteralRecordedNfCalls]
  | cons op rest ih =>
    intro entry he
    cases op with
    | equality C limit candidate => exact ih _ (fun op hm => ho op (List.mem_cons_of_mem _ hm)) entry he
    | nf call =>
      rcases List.mem_cons.mp he with rfl | he
      · exact ho (.nf call) (List.mem_cons_self)
      · exact ih _ (fun op hm => ho op (List.mem_cons_of_mem _ hm)) entry he

theorem current_cnf_prelude_adapted_zero {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i,∃ v,names v=entry.2.wires i)
    (ha : ∀ j,∃ v,names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (x : String → Bool)
    (hb : ∀ j,x (pesFreshAuxLabels entry.1.used entry.2.candidates j)=
      decide (population entry.2.arity (fun i => Bool.xor (x (entry.2.wires i)) (entry.2.flags i))∈
        pesProducerReturnedSet entry.2.arity j))
    (ho : population entry.2.arity (fun i => Bool.xor (x (entry.2.wires i)) (entry.2.flags i))%2=1) :
    pesJointNfPenalty names (pesLiteralJointCall names entry hp hw ha) x=0 := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k =>
    change population (k+1) (fun i => Bool.xor (x (wires i)) (flags i))%2=1 at ho
    change pesProducerActualEnergy (k+1)
      (population (k+1) (fun i => Bool.xor (x (names (Classical.choose (hw i)))) (flags i)))
      (fun j => x (names (Classical.choose (ha j))))=0
    have hwi : ∀ i,names (Classical.choose (hw i))=wires i := fun i => Classical.choose_spec (hw i)
    have hai : ∀ j,names (Classical.choose (ha j))=pesFreshAuxLabels state.used candidates j :=
      fun j => Classical.choose_spec (ha j)
    simp_rw [hwi,hai,hb]
    exact current_pes_returned_reconstructs_odd_root (k+1) _ (by omega) (by omega)
      (population_bound _ _) ho

theorem current_cnf_prelude_consistent_energy (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol)
    (ho : ∀ op∈operations,PesLiteralNfRelation (fun name => (sol name).getD false) op)
    (initial : PesNamedSparseState String) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let x := fun name => (sol name).getD false
    pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2 x=
      pesNamedFiniteEnergy names initial x := by
  dsimp only
  rw [current_pes_literal_named_caller_run,←current_pes_literal_joint_named_sparse_run state operations seeds h ha hp initial]
  apply (current_pes_joint_run_zero_all _ initial _ _).mpr
  intro call hm
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hm
  exact current_cnf_prelude_adapted_zero _ _ _ _ _ _
    (current_cnf_prelude_recorded_consistent_bits state seeds operations h ha sol hc _ (List.get_mem _ _))
    (current_cnf_prelude_recorded_relations state operations _ ho _ (List.get_mem _ _))

end CryptoQUBO
