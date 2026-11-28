module
public import CryptoQUBO.CurrentCnfPreludeReferenceFrame
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_incoming_covered_witness (state : PesTaggedCallerState)
    (seeds : List String) (limit : Option Nat) (maps : List (Bool × List String × String))
    (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used) (hv : cnfPreludeDictionaryValid state.dictionary)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈state.used)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent state.dictionary.values original)
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) :
    let final := pesLiteralCallerRun state operations
    ∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      cnfPreludeTaggedConsistent final.dictionary.values x ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈final.used,∃ i,names i=name) →
        ∀ initial : PesNamedSparseState String,
          (∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) →
          pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial) x=
            pesNamedFiniteEnergy names initial original := by
  dsimp only
  let final := pesLiteralCallerRun state operations
  have hd := current_cnf_prelude_source_execution_ready limit state maps operations he seeds h ha
  have hfReady := hd.2.2
  let sol := pesTaggedReferenceRun final.dictionary.values final.dictionary.keys (fun name => some (original name))
  let x := fun name => (sol name).getD false
  have hsol : sol=(fun name => some (x name)) := by
    funext name
    apply current_pes_partial_completion_available [name] sol
    · exact current_pes_tagged_reference_run_domain _ _ [name] _ (by intro _ _;simp)
    · exact List.mem_singleton_self _
  have hconsistent : PesTaggedConsistent final.dictionary.values final.dictionary.keys (fun name => some (x name)) := by
    rw [←hsol]
    exact current_pes_tagged_reference_run_consistent _ _ _ hfReady.distinct
      (current_pes_tagged_order_stable _ _ seeds hfReady.ordered hfReady.distinct hfReady.seedDisjoint)
  have hframe : ∀ name∈state.used,x name=original name := by
    intro name hn
    change (sol name).getD false=original name
    have hh : sol name=some (original name) :=
      current_cnf_prelude_reference_old_used state seeds operations h hd.1 original hc name hn
    rw [hh]
    rfl
  have hvFinal := current_cnf_prelude_dictionary_run state operations hv
  have hwhole : cnfPreludeTaggedConsistent final.dictionary.values x :=
    current_cnf_prelude_tagged_total_consistency _ _ x
      (fun name value he => (hvFinal name value he).1)
      (fun name value he => (hvFinal name value he).2) hconsistent
  have hrows : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row x%2=1 := by
    intro row hr
    rw [current_pes_split_signed_frame row x original (fun p hp => hframe p.2 (hi row hr p hp))]
    exact ho row hr
  have hnf := (current_cnf_prelude_family_consistent_relations _ _ _
    (current_cnf_prelude_source_family_actual_trace limit state _ operations he)
    seeds h hd.1 (fun name => some (x name)) hconsistent).mpr (by simpa only [Option.getD_some] using hrows)
  refine ⟨x,hframe,hwhole,?_⟩
  intro N names hn initial hs
  have henergy := current_cnf_prelude_covered_energy_zero names state seeds operations h hd.1 hd.2.1 hn
    (fun name => some (x name)) hconsistent hnf initial
  simp only [Option.getD_some] at henergy
  exact henergy.trans (current_pes_named_initial_energy_frame _ initial state.used x original hs hframe)

theorem current_cnf_prelude_incoming_covered_lower {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (limit : Option Nat)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (hn : ∀ name∈(pesLiteralCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial) x := by
  have hd := current_cnf_prelude_source_execution_ready limit state maps operations he seeds h ha
  exact current_cnf_prelude_covered_energy_lower names state seeds operations h hd.1 hd.2.1 hn initial x

theorem current_cnf_prelude_incoming_covered_sound {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (limit : Option Nat)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (hn : ∀ name∈(pesLiteralCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x) :
    ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row x%2=1 := by
  have hd := current_cnf_prelude_source_execution_ready limit state maps operations he seeds h ha
  have hnf := current_cnf_prelude_covered_zero_sound names state seeds operations h hd.1 hd.2.1 hn initial x hz
  exact current_pes_literal_family_rows_sound _ _ _
    (current_cnf_prelude_source_family_actual_trace limit state _ operations he) x hnf

end CryptoQUBO
