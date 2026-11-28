module
public import CryptoQUBO.CurrentCnfFull30TaggedWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem current_cnf_sparse_merge_energy {N : Nat} (names : Fin N → String)
    (a b : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfSparseMerge a b) x=
      pesNamedFiniteEnergy names a x+pesNamedFiniteEnergy names b x := by
  simp only [pesNamedFiniteEnergy,cnfSparseMerge,current_cnf_sparse_value_getD,add_mul,Finset.sum_add_distrib]
  omega

theorem current_cnf_sparse_merge_nonnegative {N : Nat} (names : Fin N → String)
    (a b : PesNamedSparseState String)
    (ha : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names a x)
    (hb : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names b x) :
    ∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSparseMerge a b) x := by
  intro x
  rw [current_cnf_sparse_merge_energy]
  exact add_nonneg (ha x) (hb x)

theorem current_cnf_sparse_merge_zero_iff {N : Nat} (names : Fin N → String)
    (a b : PesNamedSparseState String) (x : String → Bool)
    (ha : 0≤pesNamedFiniteEnergy names a x) (hb : 0≤pesNamedFiniteEnergy names b x) :
    pesNamedFiniteEnergy names (cnfSparseMerge a b) x=0 ↔
      pesNamedFiniteEnergy names a x=0 ∧ pesNamedFiniteEnergy names b x=0 := by
  rw [current_cnf_sparse_merge_energy]
  omega

theorem current_cnf_sparse_merge_reserved (used : List String) (a b : PesNamedSparseState String)
    (ha : cnfCommonStoreReserved used a) (hb : cnfCommonStoreReserved used b) :
    cnfCommonStoreReserved used (cnfSparseMerge a b) := by
  intro u v value he
  cases haE : a.entries (u,v) with
  | some va => exact ha u v va haE
  | none =>
    cases hbE : b.entries (u,v) with
    | some vb => exact hb u v vb hbE
    | none => simp [cnfSparseMerge,haE,hbE,cnfSparseValue] at he

theorem current_cnf_sparse_merge_framed_zero {N : Nat} (names : Fin N → String)
    (used : List String) (a b : PesNamedSparseState String)
    (hs : cnfCommonStoreReserved used a) (x original : String → Bool)
    (hx : ∀ name∈used,x name=original name)
    (ha : pesNamedFiniteEnergy names a original=0) (hb : pesNamedFiniteEnergy names b x=0) :
    pesNamedFiniteEnergy names (cnfSparseMerge a b) x=0 := by
  have hs' : ∀ u v,(a.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
    intro u v hn
    cases he : a.entries (u,v) with
    | none => simp [he] at hn
    | some value => exact hs u v value he
  rw [current_cnf_sparse_merge_energy,
    current_pes_named_initial_energy_frame names a used x original hs' hx,ha,hb]
  omega

theorem current_cnf_sparse_dictionary_merge_energy {N : Nat} (names : Fin N → String)
    (a b : PesNamedSparseState String) (keys : List (String × String))
    (hc : cnfSparseCanonical a.entries) (hn : keys.Nodup)
    (hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key)
    (hd : ∀ key,key∉keys → (b.entries key).getD 0=0)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfSparseDictionaryMerge a b keys) x=
      pesNamedFiniteEnergy names a x+pesNamedFiniteEnergy names b x := by
  rw [current_cnf_sparse_dictionary_merge a b keys hc hn hk hd,current_cnf_sparse_merge_energy]

end CryptoQUBO
