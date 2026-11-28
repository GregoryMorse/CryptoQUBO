module
public import CryptoQUBO.CurrentCnfFamilySparseInvariants
public import CryptoQUBO.CurrentMixedPreludeSparseInvariants
public import CryptoQUBO.CurrentMixedSourceCnfNumericRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_cnf_numeric_sparse_canonical (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base) :
    cnfSparseCanonical (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.2.entries := by
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  exact current_cnf_family_optional_sparse_canonical limit hl _ _ (
  current_mixed_prelude_run_canonical _ operations cnfNussleinEmptyStore
    (by intro key;simp [cnfNussleinEmptyStore]))

theorem current_mixed_source_cnf_numeric_sparse_dictionary_ready (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base) :
    cnfSparseDictionaryReady (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.2.entries := by
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  exact current_cnf_family_optional_sparse_dictionary_ready limit hl _ _ (
  current_mixed_prelude_run_dictionary_ready _ operations cnfNussleinEmptyStore
    current_cnf_sparse_empty_ready)

theorem current_mixed_source_cnf_numeric_sparse_exact_domain (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base) :
    let store := (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.2
    ∃ keys : List (String × String),keys.Nodup ∧
      (∀ key∈keys,pesNamedSparseKey key.1 key.2=key) ∧
      (∀ key,key∈keys ↔ store.entries key≠none) ∧
      (∀ key,key∉keys → (store.entries key).getD 0=0) := by
  intro store
  have hr := current_mixed_source_cnf_numeric_sparse_dictionary_ready base limit hl used vm operations rows hb
  obtain ⟨keys,hd,hk⟩ := current_cnf_sparse_finite_exact_domain store.entries hr.2
  refine ⟨keys,hd,fun key hm => hr.1 key ((hk key).mp hm),hk,?_⟩
  intro key hn
  have he : store.entries key=none := by
    by_contra he
    exact hn ((hk key).mpr he)
  simp [he]

end CryptoQUBO
