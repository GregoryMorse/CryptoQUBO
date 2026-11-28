module
public import CryptoQUBO.CurrentCnfCommonFreshWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_group_extension_nonnegative {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    0≤pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x-
        pesNamedFiniteEnergy names initial original := by
  have hn := current_cnf_common_group_selected_nonnegative names rows column hc a b s initial x
  rw [current_pes_named_initial_energy_frame names initial used x original hs hx] at hn
  exact hn

theorem current_cnf_common_group_extension_zero_truth {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (ha : names a∈used) (hb : names b∈used) (hr : ∀ row∈rows,names row.2∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name)
    (hz : pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
        pesNamedFiniteEnergy names initial original) :
    ∀ row∈rows,cnfCommonAuxTruth row.1 (original (names a)) (original (names b))
      (original (names row.2))=true := by
  have hi := current_pes_named_initial_energy_frame names initial used x original hs hx
  have hzero : pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
        pesNamedFiniteEnergy names initial x := hz.trans hi.symm
  exact (current_cnf_common_group_truth_frame names rows a b used ha hb hr x original hx).mp
    (current_cnf_common_group_selected_zero_truth names rows column hc a b s initial x hzero)

theorem current_cnf_common_group_fresh_witness_zero {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (hf : names s∉used) (ha : names a∈used) (hb : names b∈used)
    (hr : ∀ row∈rows,names row.2∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool)
    (ht : ∀ row∈rows,cnfCommonAuxTruth row.1 (original (names a)) (original (names b))
      (original (names row.2))=true) :
    let x := cnfCommonFreshWitness original (names s) (names a) (names b) column
    pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
        pesNamedFiniteEnergy names initial original := by
  let x := cnfCommonFreshWitness original (names s) (names a) (names b) column
  have hx : ∀ name∈used,x name=original name := fun name hn =>
    current_cnf_common_fresh_witness_used original (names s) (names a) (names b) column used hf name hn
  have htruth := (current_cnf_common_group_truth_frame names rows a b used ha hb hr x original hx).mpr ht
  have hw : x (names s)=cnfCommonAuxSub column (x (names a)) (x (names b)) :=
    current_cnf_common_fresh_witness_equation original (names s) (names a) (names b) column used hf ha hb
  have he := current_cnf_common_group_selected_prescribed_zero names rows column hc a b s initial x hw htruth
  exact he.trans (current_pes_named_initial_energy_frame names initial used x original hs hx)

theorem current_cnf_common_group_fresh_zero_set {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (hf : names s∉used) (ha : names a∈used) (hb : names b∈used)
    (hr : ∀ row∈rows,names row.2∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
        (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 (original (names a)) (original (names b))
        (original (names row.2))=true := by
  constructor
  · rintro ⟨x,hx,hz⟩
    exact current_cnf_common_group_extension_zero_truth names rows column hc a b s initial used ha hb hr hs x original hx hz
  · intro ht
    refine ⟨cnfCommonFreshWitness original (names s) (names a) (names b) column,?_,?_⟩
    · exact fun name hn => current_cnf_common_fresh_witness_used original (names s) (names a) (names b) column used hf name hn
    · exact current_cnf_common_group_fresh_witness_zero names rows column hc a b s initial used hf ha hb hr hs original ht

end CryptoQUBO
