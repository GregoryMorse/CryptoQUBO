module
public import CryptoQUBO.CurrentCnfPreludeSparseState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_source_execution_ready (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesLiteralCallerOperationsAvailable seeds state operations ∧
    PesLiteralOperationsPositive operations ∧
    PesTaggedReady (pesLiteralCallerRun state operations).dictionary seeds
      (pesLiteralCallerRun state operations).used := by
  have trace := current_cnf_prelude_source_family_actual_trace limit state (cnfPreludeSourceRows maps) operations he
  have ha := current_pes_literal_family_available _ _ _ trace seeds h hi
  exact ⟨ha,current_pes_literal_family_positive _ _ _ trace (current_cnf_prelude_source_rows_positive maps),
    current_pes_literal_run_ready state seeds operations h ha⟩

theorem current_cnf_prelude_source_execution_map (base : Nat) (limit : Option Nat)
    (state : PesTaggedCallerState) (maps : List (Bool × List String × String))
    (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (vm : Nat → Option String) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat)
    (hr : ∀ key name,vm key=some name → name∈state.used) :
    (pesLiteralCallerRun state operations).counter=state.counter+(operations.map pesLiteralCallerCounterDelta).sum ∧
    (∀ key name,cnfPreludeNumericMapRun base state vm operations key=some name →
      key≤base+(pesLiteralCallerRun state operations).counter.toNat) ∧
    (∀ key,key≤base → cnfPreludeNumericMapRun base state vm operations key=vm key) ∧
    (∀ key name,cnfPreludeNumericMapRun base state vm operations key=some name →
      name∈(pesLiteralCallerRun state operations).used) := by
  exact ⟨current_pes_literal_run_counter state operations,
    current_cnf_prelude_map_run_bound base state vm operations hc hb,
    current_cnf_prelude_map_run_below base state vm operations,
    current_cnf_prelude_map_run_reserved base state vm operations hr⟩

theorem current_cnf_prelude_source_execution_energy (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesLiteralNamedCallerRun state operations initial).2) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1 := by
  exact current_pes_literal_family_derived_domain_energy _ _ _ state (cnfPreludeSourceRows maps) operations
    (current_cnf_prelude_source_family_actual_trace limit state (cnfPreludeSourceRows maps) operations he)
    seeds h ha (current_cnf_prelude_source_rows_positive maps) initial original base hb hi hs

theorem current_cnf_prelude_source_execution_reconstruction (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (sol : String → Option Bool) (hs : PesSolutionAvailable seeds sol) :
    let final := pesLiteralCallerRun state operations
    ∃ completed,pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈seeds,completed name=sol name) ∧
      PesSolutionAvailable (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed := by
  exact current_pes_literal_run_reconstruction state seeds operations h
    (current_cnf_prelude_source_execution_ready limit state maps operations he seeds h hi).1 sol hs

end CryptoQUBO
