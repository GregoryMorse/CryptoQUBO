module
public import CryptoQUBO.CurrentCnfPreludeDictionaryValid
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeEmptyState (used : List String) : PesTaggedCallerState := ⟨⟨[],fun _ => none⟩,used,0⟩

theorem current_cnf_prelude_empty_ready (used : List String) :
    PesTaggedReady (cnfPreludeEmptyState used).dictionary used used := by
  refine ⟨by simp [cnfPreludeEmptyState],?_,True.intro,?_,?_⟩
  · intro name hn; simp [cnfPreludeEmptyState]
  · exact fun _ h => h
  · intro key hk; cases hk

theorem current_cnf_prelude_ready_reserved (state : PesTaggedCallerState) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used) (hv : cnfPreludeDictionaryValid state.dictionary) :
    cnfPreludeTaggedReserved state.used state.dictionary.values := by
  intro name value he
  have hk := (hv name value he).1
  exact ⟨h.keysReserved name hk,current_pes_tagged_order_dependencies_reserved state.dictionary.values
    state.dictionary.keys seeds state.used h.ordered h.seedsReserved h.keysReserved name hk value he⟩

theorem current_cnf_prelude_run_reserved (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (hv : cnfPreludeDictionaryValid state.dictionary) (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    cnfPreludeTaggedReserved (pesLiteralCallerRun state operations).used
      (pesLiteralCallerRun state operations).dictionary.values :=
  current_cnf_prelude_ready_reserved _ seeds (current_pes_literal_run_ready state seeds operations h ha)
    (current_cnf_prelude_dictionary_run state operations hv)

theorem current_cnf_prelude_source_derived_joint (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hv : cnfPreludeDictionaryValid state.dictionary)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : List String)
    (hb : ∀ name∈base,name∈seeds) (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) :
    let final := pesLiteralCallerRun state operations
    let names := pesLiteralPhysicalInventoryNames state operations
    cnfPreludeTaggedReserved final.used final.dictionary.values ∧
    ∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      cnfPreludeTaggedConsistent final.dictionary.values x ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2 x=
        pesNamedFiniteEnergy names initial original := by
  dsimp only
  have hd := current_cnf_prelude_source_execution_ready limit state maps operations he seeds h ha
  have hvF := current_cnf_prelude_dictionary_run state operations hv
  exact ⟨current_cnf_prelude_run_reserved state seeds operations h hv hd.1,
    current_cnf_prelude_source_joint_total limit state maps operations he seeds h ha initial original base hb hi hs ho
      (fun name value he => (hvF name value he).1) (fun name value he => (hvF name value he).2)⟩

end CryptoQUBO
