module
public import CryptoQUBO.CurrentCnfCommonTraceInventory
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonPhysicalEvent {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b : Fin m → Fin N) (j : Fin m) : CnfCommonCoupledEvent :=
  (((names (a j),names (b j)),(rows j).map (fun row => (row.1,names row.2))),columns j)

theorem current_cnf_common_named_group_physical {N : Nat} (names : Fin N → String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10) (a b s : Fin N)
    (initial : PesNamedSparseState String) :
    cnfCommonNamedGroupRun (names a) (names b) (names s)
      (rows.map (fun row => (row.1,names row.2))) column initial=
      cnfCommonGroupSparseRun names rows (fun kind => cnfCommonAuxPacketAt kind column) a b s initial := by
  induction rows generalizing initial with
  | nil => rfl
  | cons row rest ih => exact ih _

theorem current_cnf_common_allocated_store_physical {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (order : List (Fin m)) (initial : PesNamedSparseState String) :
    cnfCommonAllocatedStoreRun (order.map (cnfCommonPhysicalEvent names rows columns a b))
      (order.map (fun j => names (s j))) initial=
      cnfCommonFamilyRun names rows columns a b s order initial := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change cnfCommonAllocatedStoreRun (rest.map (cnfCommonPhysicalEvent names rows columns a b))
      (rest.map (fun k => names (s k)))
      (cnfCommonNamedGroupRun (names (a j)) (names (b j)) (names (s j))
        ((rows j).map (fun row => (row.1,names row.2))) (columns j) initial)=_
    rw [current_cnf_common_named_group_physical]
    exact ih _

theorem current_cnf_common_allocated_metadata_physical {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (order : List (Fin m))
    (initial : String → Option ((String × String) × Nat)) :
    cnfCommonAllocatedMetadataRun (order.map (cnfCommonPhysicalEvent names rows columns a b))
      (order.map (fun j => names (s j))) initial=
      cnfCommonMetadataFamily (fun j => names (s j)) (fun j => names (a j))
        (fun j => names (b j)) columns order initial := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih => exact ih _

theorem current_cnf_common_allocation_labels_ofFn (used : List String) (start count : Nat) :
    List.ofFn (pesFreshAuxLabels used (fun j : Fin count => "s" ++ toString (start+j.val)))=
      cnfCommonAllocationLabels used start count := by
  apply List.ext_getElem
  · simp [current_cnf_common_allocation_labels_length]
  · intro i hi hj
    rw [List.getElem_ofFn]
    exact (current_cnf_common_allocation_labels_at used start count
      ⟨i,by simpa only [List.length_ofFn] using hi⟩).symm

theorem current_cnf_common_coupled_physical_store {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (base : Nat) (initial : CnfCommonCoupledState)
    (halloc : ∀ j,names (s j)=pesFreshAuxLabels initial.2.1
      (fun k : Fin m => "s" ++ toString (initial.1+k.val)) j) :
    (cnfCommonCoupledRun base initial (List.ofFn (cnfCommonPhysicalEvent names rows columns a b))).2.2.2.2=
      cnfCommonFamilyRun names rows columns a b s (List.finRange m) initial.2.2.2.2 := by
  rw [current_cnf_common_coupled_run_store_exact,List.length_ofFn,
    ←current_cnf_common_allocation_labels_ofFn]
  have hl : (pesFreshAuxLabels initial.2.1 (fun k : Fin m => "s" ++ toString (initial.1+k.val)))=
      (fun j => names (s j)) := funext (fun j => (halloc j).symm)
  rw [hl,List.ofFn_eq_map,List.ofFn_eq_map]
  exact current_cnf_common_allocated_store_physical names rows columns a b s _ _

theorem current_cnf_common_coupled_physical_metadata {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (base : Nat) (initial : CnfCommonCoupledState)
    (halloc : ∀ j,names (s j)=pesFreshAuxLabels initial.2.1
      (fun k : Fin m => "s" ++ toString (initial.1+k.val)) j) :
    (cnfCommonCoupledRun base initial (List.ofFn (cnfCommonPhysicalEvent names rows columns a b))).2.2.2.1=
      cnfCommonMetadataFamily (fun j => names (s j)) (fun j => names (a j))
        (fun j => names (b j)) columns (List.finRange m) initial.2.2.2.1 := by
  rw [current_cnf_common_coupled_run_metadata_exact,List.length_ofFn,
    ←current_cnf_common_allocation_labels_ofFn]
  have hl : (pesFreshAuxLabels initial.2.1 (fun k : Fin m => "s" ++ toString (initial.1+k.val)))=
      (fun j => names (s j)) := funext (fun j => (halloc j).symm)
  rw [hl,List.ofFn_eq_map,List.ofFn_eq_map]
  exact current_cnf_common_allocated_metadata_physical names rows columns a b s _ _

end CryptoQUBO
