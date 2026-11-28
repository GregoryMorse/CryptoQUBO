module
public import CryptoQUBO.CurrentCnfFormmapFinder
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFormmapGroupVars (group : List (List Int)) : Finset Nat :=
  (group.flatMap (fun row => row.map Int.natAbs)).toFinset

def cnfFormmapGroupOrder (group : List (List Int)) : List Nat :=
  (cnfFormmapGroupVars group).sort (· ≤ ·)

def cnfFormmapGroupIndex (group : List (List Int)) (key : Nat) :
    Option (Fin (cnfFormmapGroupOrder group).length) :=
  if h : (cnfFormmapGroupOrder group).idxOf key < (cnfFormmapGroupOrder group).length
  then some ⟨(cnfFormmapGroupOrder group).idxOf key,h⟩ else none

theorem current_cnf_formmap_group_vars (group : List (List Int)) (key : Nat) :
    key∈cnfFormmapGroupVars group ↔ ∃ row∈group,∃ lit∈row,lit.natAbs=key := by
  simp [cnfFormmapGroupVars]

theorem current_cnf_formmap_group_order (group : List (List Int)) :
    (cnfFormmapGroupOrder group).Nodup ∧
      (cnfFormmapGroupOrder group).toFinset=cnfFormmapGroupVars group := by
  exact ⟨Finset.sort_nodup _ _,Finset.sort_toFinset _ _⟩

theorem current_cnf_formmap_group_access (group : List (List Int))
    (key : Nat) (hk : key∈cnfFormmapGroupVars group) :
    ∃ i,cnfFormmapGroupIndex group key=some i ∧
      (cnfFormmapGroupOrder group).get i=key := by
  have hm : key∈cnfFormmapGroupOrder group := (Finset.mem_sort _).mpr hk
  have hb := List.idxOf_lt_length_of_mem hm
  refine ⟨⟨_,hb⟩,?_,?_⟩
  · simp only [cnfFormmapGroupIndex,dite_eq_left hb]
  · exact List.getElem_idxOf hb

theorem current_cnf_formmap_group_index_sound (group : List (List Int))
    (key : Nat) (i : Fin (cnfFormmapGroupOrder group).length)
    (hi : cnfFormmapGroupIndex group key=some i) :
    (cnfFormmapGroupOrder group).get i=key := by
  unfold cnfFormmapGroupIndex at hi
  split at hi
  next h => cases hi; exact List.getElem_idxOf h
  next h => contradiction

theorem current_cnf_formmap_group_index_inverse (group : List (List Int))
    (i : Fin (cnfFormmapGroupOrder group).length) :
    cnfFormmapGroupIndex group ((cnfFormmapGroupOrder group).get i)=some i := by
  have he := (current_cnf_formmap_group_order group).1.idxOf_getElem i.val i.isLt
  simp only [List.get_eq_getElem] at *
  simp only [cnfFormmapGroupIndex,he,dite_eq_left i.isLt]

theorem current_cnf_formmap_group_literal_access (group : List (List Int))
    (row : List Int) (hr : row∈group) (lit : Int) (hl : lit∈row) :
    ∃ i,cnfFormmapGroupIndex group lit.natAbs=some i ∧
      (cnfFormmapGroupOrder group).get i=lit.natAbs := by
  exact current_cnf_formmap_group_access group _
    ((current_cnf_formmap_group_vars group _).mpr ⟨row,hr,lit,hl,rfl⟩)

end CryptoQUBO
