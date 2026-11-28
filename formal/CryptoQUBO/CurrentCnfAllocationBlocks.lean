module
public import CryptoQUBO.CurrentCnfNormalizationRepresentation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_allocation_labels_append (used : List String) (start m n : Nat) :
    cnfCommonAllocationLabels used start (m+n)=
      cnfCommonAllocationLabels used start m ++
        cnfCommonAllocationLabels ((cnfCommonAllocationLabels used start m).reverse++used) (start+m) n := by
  induction m generalizing used start with
  | zero => simp [cnfCommonAllocationLabels]
  | succ m ih =>
    rw [Nat.succ_add]
    simp only [cnfCommonAllocationLabels]
    rw [ih]
    simp only [List.reverse_cons,List.append_assoc,List.singleton_append]
    simp only [Nat.add_assoc,Nat.add_left_comm,Nat.add_comm,List.cons_append]

theorem current_cnf_allocation_labels_nodup (used : List String) (start count : Nat) :
    (cnfCommonAllocationLabels used start count).Nodup := by
  rw [current_cnf_common_allocation_labels_block]
  exact current_pes_fresh_block_nodup _ _

theorem current_cnf_allocation_labels_disjoint (used : List String) (start count : Nat) :
    ∀ name∈cnfCommonAllocationLabels used start count,name∉used := by
  rw [current_cnf_common_allocation_labels_block]
  exact current_pes_fresh_block_disjoint _ _

theorem current_cnf_allocation_varmap_append (base start : Nat) (vm : Nat → Option String)
    (first rest : List String) :
    cnfCommonAllocationVarMap base start vm (first++rest)=
      cnfCommonAllocationVarMap base (start+first.length)
        (cnfCommonAllocationVarMap base start vm first) rest := by
  induction first generalizing start vm with
  | nil => simp [cnfCommonAllocationVarMap]
  | cons name tail ih =>
    simp only [List.cons_append,cnfCommonAllocationVarMap]
    rw [ih]
    congr 1 <;> simp only [List.length_cons] <;> omega

end CryptoQUBO
