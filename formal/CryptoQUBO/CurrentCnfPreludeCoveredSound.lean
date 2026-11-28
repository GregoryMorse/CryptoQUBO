module
public import CryptoQUBO.CurrentCnfPreludeCnfComposition
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_covered_input_rows {N : Nat} (names : Fin N → String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation)
    (hp : PesLiteralOperationsPositive operations)
    (hw : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ i,∃ v,names v=entry.2.wires i)
    (ha : ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ j,∃ v,names v=pesFreshAuxLabels entry.1.used entry.2.candidates j) :
    List.ofFn (fun i => pesJointInputRow names (cnfPreludeCoveredCalls names state operations hp hw ha i))=
      pesLiteralNfRows operations := by
  have he : (fun i => pesJointInputRow names (cnfPreludeCoveredCalls names state operations hp hw ha i))=
      ((fun entry : PesTaggedCallerState × PesTaggedCall =>
        List.ofFn (fun j => (entry.2.flags j,entry.2.wires j))) ∘
        (pesLiteralRecordedNfCalls state operations).get) := by
    funext i
    exact current_pes_literal_joint_call_input_row _ _ _ _ _
  rw [he,←List.map_ofFn,List.ofFn_get,current_pes_literal_recorded_input_rows]

theorem current_cnf_prelude_covered_zero_sound {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (hp : PesLiteralOperationsPositive operations)
    (hv : ∀ name∈(pesLiteralCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial) x=
      pesNamedFiniteEnergy names initial x) :
    ∀ row∈pesLiteralNfRows operations,pesCallerSignedCount row x%2=1 := by
  have hw := fun entry he i => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).1 i)
  have hb := fun entry he j => hv _ ((current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).2 j)
  let calls := cnfPreludeCoveredCalls names state operations hp hw hb
  rw [←current_cnf_prelude_covered_sparse_run names state operations hp hw hb initial] at hz
  have hzero := (current_pes_joint_run_zero_all names initial (List.ofFn calls) x).mp hz
  have hrel : ∀ i,PesJointNfRelation names (calls i) x := by
    intro i
    exact current_pes_joint_penalty_zero_relation names (calls i) x (hzero _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
  exact (current_pes_parity_trace_joint_relations names calls _
    (current_cnf_prelude_covered_input_rows names state operations hp hw hb) x).mp hrel

theorem current_cnf_prelude_empty_zero_source_sound (used : List String) (limit : Option Nat)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
    {N : Nat} (names : Fin N ↪o String)
    (hv : ∀ name∈(pesLiteralCallerRun (cnfPreludeEmptyState used) operations).used,∃ i,names i=name)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name)
    (hz : pesNamedFiniteEnergy names (pesLiteralNamedSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore) x=0) :
    ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1 := by
  have h := current_cnf_prelude_empty_ready used
  have ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames (cnfPreludeEmptyState used).dictionary.values
        (cnfPreludeEmptyState used).dictionary.keys used := by
    simpa [cnfPreludeEmptyState,pesTaggedAvailableNames] using hi
  have hd := current_cnf_prelude_source_execution_ready limit _ maps operations he used h ha
  have hnf := current_cnf_prelude_covered_zero_sound names _ used operations h hd.1 hd.2.1 hv
    cnfNussleinEmptyStore x (by simpa only [current_cnf_nusslein_empty_store_energy] using hz)
  have hs := current_pes_literal_family_rows_sound _ _ _
    (current_cnf_prelude_source_family_actual_trace limit _ _ operations he) x hnf
  intro row hr
  rw [←current_pes_split_signed_frame row x original (fun p hp => hx p.2 (hi row hr p hp))]
  exact hs row hr

end CryptoQUBO
