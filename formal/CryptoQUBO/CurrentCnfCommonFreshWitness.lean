module
public import CryptoQUBO.CurrentCnfCommonGroupSparse
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonFreshWitness (original : String → Bool) (aux a b : String)
    (column : Fin 10) : String → Bool :=
  Function.update original aux (cnfCommonAuxSub column (original a) (original b))

theorem current_cnf_common_fresh_witness_aux (original : String → Bool) (aux a b : String)
    (column : Fin 10) : cnfCommonFreshWitness original aux a b column aux=
      cnfCommonAuxSub column (original a) (original b) := by
  simp [cnfCommonFreshWitness]

theorem current_cnf_common_fresh_witness_used (original : String → Bool) (aux a b : String)
    (column : Fin 10) (used : List String) (hf : aux∉used) (name : String) (hn : name∈used) :
    cnfCommonFreshWitness original aux a b column name=original name := by
  have hne : name≠aux := by intro he; subst name; exact hf hn
  simp [cnfCommonFreshWitness,hne]

theorem current_cnf_common_fresh_witness_equation (original : String → Bool) (aux a b : String)
    (column : Fin 10) (used : List String) (hf : aux∉used) (ha : a∈used) (hb : b∈used) :
    let x := cnfCommonFreshWitness original aux a b column
    x aux=cnfCommonAuxSub column (x a) (x b) := by
  dsimp only
  rw [current_cnf_common_fresh_witness_aux,
    current_cnf_common_fresh_witness_used original aux a b column used hf a ha,
    current_cnf_common_fresh_witness_used original aux a b column used hf b hb]

theorem current_cnf_common_fresh_witness_initial {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (used : List String) (original : String → Bool)
    (aux a b : String) (column : Fin 10) (hf : aux∉used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) :
    pesNamedFiniteEnergy names initial (cnfCommonFreshWitness original aux a b column)=
      pesNamedFiniteEnergy names initial original := by
  apply current_pes_named_initial_energy_frame names initial used _ original hs
  exact fun name hn => current_cnf_common_fresh_witness_used original aux a b column used hf name hn

theorem current_cnf_common_group_truth_frame {N : Nat} (names : Fin N → String)
    (rows : List (Fin 8 × Fin N)) (a b : Fin N) (used : List String)
    (ha : names a∈used) (hb : names b∈used) (hr : ∀ row∈rows,names row.2∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    (∀ row∈rows,cnfCommonAuxTruth row.1 (x (names a)) (x (names b)) (x (names row.2))=true) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 (original (names a)) (original (names b))
        (original (names row.2))=true := by
  constructor <;> intro h row hm
  · simpa only [hx _ ha,hx _ hb,hx _ (hr row hm)] using h row hm
  · simpa only [hx _ ha,hx _ hb,hx _ (hr row hm)] using h row hm

end CryptoQUBO
