module
public import CryptoQUBO.CurrentCnfFamilyOptionalLimit
public import CryptoQUBO.CurrentMixedSourceCnfFamilyGeneral
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def mixedSourceCnfOptionalFamilyRun (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String)
    (operations : List MixedPreludeOperation) (rows : List (List (Bool × String))) :
    PesTaggedCallerState × PesNamedSparseState String :=
  cnfFamilyOptionalExecute limit hl
    (mixedPreludeCallerRun (cnfPreludeEmptyState used) operations,
      mixedPreludeSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore) rows

def MixedSourceCnfOptionalFamilyCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (maps : List MixedSourceMap) (rows : List (List (Bool × String)))
    (run : PesTaggedCallerState × PesNamedSparseState String) : Prop :=
  ∀ original : String → Bool,
    ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names run.2 x=0) ↔
      (∀ map∈maps,MixedSourceSatisfied original map) ∧ (∀ C∈rows,CnfSourceClause C original)) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names run.2 x) ∧
    (((∀ map∈maps,MixedSourceSatisfied original map) ∧ (∀ C∈rows,CnfSourceClause C original)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfPreludeTaggedConsistent run.1.dictionary.values x ∧ pesNamedFiniteEnergy names run.2 x=0)

theorem current_mixed_source_cnf_optional_family_zero_set {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List (Bool × String))) (hn : ∀ C∈rows,2≤C.length)
    (hrows : ∀ C∈rows,∀ p∈C,p.2∈used)
    (hcover : ∀ name∈(mixedSourceCnfOptionalFamilyRun limit hl used operations rows).1.used,∃ i,names i=name) :
    MixedSourceCnfOptionalFamilyCorrect names used maps rows
      (mixedSourceCnfOptionalFamilyRun limit hl used operations rows) := by
  intro original
  exact current_mixed_source_cnf_family_general_zero_set names
    (cnfFamilyEffectiveLimit limit rows) (current_cnf_family_effective_limit_ge limit hl rows)
    limit used maps operations he hinputs hproviders rows hn hrows hcover original

theorem current_mixed_source_cnf_optional_family_total (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (maps : List MixedSourceMap)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List (Bool × String))) (hn : ∀ C∈rows,2≤C.length)
    (hrows : ∀ C∈rows,∀ p∈C,p.2∈used) :
    ∃ operations,mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈(mixedSourceCnfOptionalFamilyRun limit hl used operations rows).1.used,∃ i,names i=name) →
        MixedSourceCnfOptionalFamilyCorrect names used maps rows
          (mixedSourceCnfOptionalFamilyRun limit hl used operations rows) := by
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  exact ⟨operations,he,fun _ names hc => current_mixed_source_cnf_optional_family_zero_set names
    limit hl used maps operations he hinputs hproviders rows hn hrows hc⟩

end CryptoQUBO
