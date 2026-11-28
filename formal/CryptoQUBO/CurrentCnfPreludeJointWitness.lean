module
public import CryptoQUBO.CurrentCnfPreludeConsistentRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_family_joint_witness (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : List String)
    (hb : ∀ name∈base,name∈seeds) (hi : ∀ row∈rows,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (ho : ∀ row∈rows,pesCallerSignedCount row original%2=1) :
    let final := pesLiteralCallerRun state operations
    let names := pesLiteralPhysicalInventoryNames state operations
    ∃ completed,pesTaggedRun final.dictionary.values final.dictionary.keys (fun name => some (original name))=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈base,completed name=some (original name)) ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2
        (fun name => (completed name).getD false)=pesNamedFiniteEnergy names initial original := by
  dsimp only
  obtain ⟨completed,hr,hc,hframe,_⟩ := current_pes_literal_run_reconstruction state seeds operations h ha
    (fun name => some (original name)) (fun _ _ => by simp)
  have hf : ∀ name∈base,(completed name).getD false=original name := by
    intro name hn
    rw [hframe name (hb name hn)]
    rfl
  have hrOdd : ∀ row∈rows,pesCallerSignedCount row (fun name => (completed name).getD false)%2=1 := by
    intro row hr
    rw [current_pes_split_signed_frame row _ original (fun p hp => hf p.2 (hi row hr p hp))]
    exact ho row hr
  have hn := (current_cnf_prelude_family_consistent_relations limit eqCandidate nfCandidate trace seeds h ha completed hc).mpr hrOdd
  have he := current_cnf_prelude_consistent_energy state seeds operations h ha hp completed hc hn initial
  exact ⟨completed,hr,hc,fun name hm => hframe name (hb name hm),
    he.trans (current_pes_named_initial_energy_frame _ initial base _ original hs hf)⟩

theorem current_cnf_prelude_source_joint_witness (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : List String)
    (hb : ∀ name∈base,name∈seeds) (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) :
    let final := pesLiteralCallerRun state operations
    let names := pesLiteralPhysicalInventoryNames state operations
    ∃ completed,pesTaggedRun final.dictionary.values final.dictionary.keys (fun name => some (original name))=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈base,completed name=some (original name)) ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2
        (fun name => (completed name).getD false)=pesNamedFiniteEnergy names initial original := by
  have hd := current_cnf_prelude_source_execution_ready limit state maps operations he seeds h ha
  exact current_cnf_prelude_family_joint_witness _ _ _
    (current_cnf_prelude_source_family_actual_trace limit state (cnfPreludeSourceRows maps) operations he)
    seeds h hd.1 hd.2.1 initial original base hb hi hs ho

theorem current_cnf_prelude_source_joint_total (limit : Option Nat) (state : PesTaggedCallerState)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit state (cnfPreludeSourceRows maps)=some operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : List String)
    (hb : ∀ name∈base,name∈seeds) (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base)
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1)
    (hk : ∀ name value,(pesLiteralCallerRun state operations).dictionary.values name=some value →
      name∈(pesLiteralCallerRun state operations).dictionary.keys)
    (hr : ∀ name value,(pesLiteralCallerRun state operations).dictionary.values name=some value → pesTaggedRecognized value) :
    let final := pesLiteralCallerRun state operations
    let names := pesLiteralPhysicalInventoryNames state operations
    ∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      cnfPreludeTaggedConsistent final.dictionary.values x ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2 x=
        pesNamedFiniteEnergy names initial original := by
  dsimp only
  obtain ⟨completed,_,hc,hframe,henergy⟩ := current_cnf_prelude_source_joint_witness limit state maps operations he
    seeds h ha initial original base hb hi hs ho
  let x := fun name => (completed name).getD false
  have hcT : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys (fun name => some (x name)) := by
    intro name hn value hv hrV
    have hvC := hc name hn value hv hrV
    change some ((completed name).getD false)=_
    have hvS := (current_pes_tagged_value_recognized value x).mpr hrV
    cases hval : pesTaggedValue value x with
    | none => simp [hval] at hvS
    | some b =>
      change completed name=pesTaggedValue value x at hvC
      rw [hval] at hvC
      simpa only [hvC,Option.getD_some] using hval.symm
  exact ⟨x,fun name hn => by change (completed name).getD false=_;rw [hframe name hn];rfl,
    current_cnf_prelude_tagged_total_consistency _ _ x hk hr hcT,henergy⟩

end CryptoQUBO
