module
public import CryptoQUBO.CurrentCnfNussleinLongWidth
public import CryptoQUBO.CurrentCnfAllocationBlocks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongCandidates (start count : Nat) : Fin count → String :=
  fun j => "a" ++ toString (start+j.val)

def cnfNussleinLongLabels (used : List String) (start count : Nat) : List String :=
  pesFreshNameBlock used (List.ofFn (cnfNussleinLongCandidates start count))

def cnfNussleinLongAux (used : List String) (start count : Nat) : Fin count → String :=
  pesFreshAuxLabels used (cnfNussleinLongCandidates start count)

theorem current_cnf_nusslein_long_labels_length (used : List String) (start count : Nat) :
    (cnfNussleinLongLabels used start count).length=count := by
  simp [cnfNussleinLongLabels,current_pes_fresh_block_length]

theorem current_cnf_nusslein_long_labels_get (used : List String) (start count : Nat) (j : Fin count) :
    (cnfNussleinLongLabels used start count).get
      ⟨j.val,by rw [current_cnf_nusslein_long_labels_length];exact j.isLt⟩=
      cnfNussleinLongAux used start count j := rfl

theorem current_cnf_nusslein_long_labels_nodup (used : List String) (start count : Nat) :
    (cnfNussleinLongLabels used start count).Nodup := current_pes_fresh_block_nodup _ _

theorem current_cnf_nusslein_long_aux_disjoint (used : List String) (start count : Nat) (j : Fin count) :
    cnfNussleinLongAux used start count j∉used := current_pes_fresh_aux_disjoint _ _ _

theorem current_cnf_nusslein_long_varmap_lookup (base start count : Nat)
    (vm : Nat → Option String) (used : List String) (j : Fin count) :
    cnfCommonAllocationVarMap base start vm (cnfNussleinLongLabels used start count)
      (base+start+1+j.val)=some (cnfNussleinLongAux used start count j) := by
  have h := current_cnf_common_allocation_varmap_lookup base start vm
    (cnfNussleinLongLabels used start count)
    ⟨j.val,by rw [current_cnf_nusslein_long_labels_length];exact j.isLt⟩
  simpa only [current_cnf_nusslein_long_labels_get,cnfCommonAllocationKey,
    Nat.add_right_comm] using h

def cnfNussleinLongInventory (used : List String) (start count : Nat) : Finset String :=
  insert "" (used.toFinset ∪ (cnfNussleinLongLabels used start count).toFinset)

noncomputable def cnfNussleinLongNames (used : List String) (start count : Nat) :
    Fin (cnfNussleinLongInventory used start count).card ↪o String :=
  (cnfNussleinLongInventory used start count).orderEmbOfFin rfl

theorem current_cnf_nusslein_long_inventory_covers (used : List String) (start count : Nat)
    (name : String) (hm : name∈cnfNussleinLongInventory used start count) :
    ∃ i,cnfNussleinLongNames used start count i=name := by
  have hr : name∈Set.range (cnfNussleinLongNames used start count) := by
    simpa only [cnfNussleinLongNames,Finset.range_orderEmbOfFin,Finset.mem_coe] using hm
  exact hr

noncomputable def cnfNussleinLongIndex (used : List String) (start count : Nat) (name : String) :
    Fin (cnfNussleinLongInventory used start count).card :=
  if h : name∈cnfNussleinLongInventory used start count then
    Classical.choose (current_cnf_nusslein_long_inventory_covers used start count name h)
  else Classical.choose (current_cnf_nusslein_long_inventory_covers used start count ""
    (Finset.mem_insert_self _ _))

theorem current_cnf_nusslein_long_index_spec (used : List String) (start count : Nat)
    (name : String) (hm : name∈cnfNussleinLongInventory used start count) :
    cnfNussleinLongNames used start count (cnfNussleinLongIndex used start count name)=name := by
  simp only [cnfNussleinLongIndex,dite_eq_left hm]
  exact Classical.choose_spec (current_cnf_nusslein_long_inventory_covers used start count name hm)

theorem current_cnf_nusslein_long_index_used (used : List String) (start count : Nat)
    (name : String) (hm : name∈used) :
    cnfNussleinLongNames used start count (cnfNussleinLongIndex used start count name)=name := by
  apply current_cnf_nusslein_long_index_spec
  simp [cnfNussleinLongInventory,hm]

theorem current_cnf_nusslein_long_index_aux (used : List String) (start count : Nat) (j : Fin count) :
    cnfNussleinLongNames used start count
      (cnfNussleinLongIndex used start count (cnfNussleinLongAux used start count j))=
      cnfNussleinLongAux used start count j := by
  apply current_cnf_nusslein_long_index_spec
  have hm : cnfNussleinLongAux used start count j∈cnfNussleinLongLabels used start count := by
    rw [←current_cnf_nusslein_long_labels_get used start count j]
    exact List.get_mem _ _
  simp [cnfNussleinLongInventory,hm]

end CryptoQUBO
