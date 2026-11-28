module
public import CryptoQUBO.CurrentCnfCommonFreshZeroSet
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source nary_func_to_num for two arguments, bit index2*a+b.
def cnfCommonSubMask (column : Fin 10) : Nat :=
  (if cnfCommonAuxSub column false false then 1 else 0)+
  (if cnfCommonAuxSub column false true then 2 else 0)+
  (if cnfCommonAuxSub column true false then 4 else 0)+
  (if cnfCommonAuxSub column true true then 8 else 0)

def cnfCommonSubmapUpdate (old : String → Option ((String × String) × Nat))
    (aux a b : String) (column : Fin 10) : String → Option ((String × String) × Nat) :=
  Function.update old aux (some ((a,b),cnfCommonSubMask column))

theorem current_cnf_common_submask_decode (column : Fin 10) (a b : Bool) :
    (cnfCommonSubMask column / 2^(2*a.toNat+b.toNat))%2=1 ↔ cnfCommonAuxSub column a b=true := by
  have h : ∀ j : Fin 10,∀ a b : Bool,
      (cnfCommonSubMask j / 2^(2*a.toNat+b.toNat))%2=1 ↔ cnfCommonAuxSub j a b=true := by decide
  exact h column a b

theorem current_cnf_common_submap_lookup (old : String → Option ((String × String) × Nat))
    (aux a b : String) (column : Fin 10) :
    cnfCommonSubmapUpdate old aux a b column aux=some ((a,b),cnfCommonSubMask column) := by
  simp [cnfCommonSubmapUpdate]

theorem current_cnf_common_submap_frame (old : String → Option ((String × String) × Nat))
    (aux a b name : String) (column : Fin 10) (hne : name≠aux) :
    cnfCommonSubmapUpdate old aux a b column name=old name := by
  simp [cnfCommonSubmapUpdate,hne]

theorem current_cnf_common_fresh_metadata_witness (original : String → Bool)
    (aux a b : String) (column : Fin 10) (used : List String)
    (hf : aux∉used) (ha : a∈used) (hb : b∈used) :
    let x := cnfCommonFreshWitness original aux a b column
    ((cnfCommonSubMask column / 2^(2*(x a).toNat+(x b).toNat))%2=1 ↔ x aux=true) := by
  dsimp only
  rw [current_cnf_common_submask_decode,
    current_cnf_common_fresh_witness_equation original aux a b column used hf ha hb]

theorem current_cnf_common_allocated_zero_set {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (candidate : String) (halloc : names s=pesFreshName used candidate)
    (ha : names a∈used) (hb : names b∈used) (hr : ∀ row∈rows,names row.2∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
        (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,cnfCommonAuxTruth row.1 (original (names a)) (original (names b))
        (original (names row.2))=true := by
  have hf : names s∉used := by rw [halloc]; exact current_pes_fresh_unused used candidate
  exact current_cnf_common_group_fresh_zero_set names rows column hc a b s initial used hf ha hb hr hs original

end CryptoQUBO
