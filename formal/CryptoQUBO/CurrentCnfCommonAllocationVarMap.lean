module
public import CryptoQUBO.CurrentCnfCommonAllocationSchedule
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonAllocationVarMap (base start : Nat) (initial : Nat → Option String) :
    List String → Nat → Option String
  | [] => initial
  | name::rest => cnfCommonAllocationVarMap base (start+1)
      (Function.update initial (cnfCommonAllocationKey base start 0) (some name)) rest

theorem current_cnf_common_allocation_varmap_below (base start : Nat)
    (initial : Nat → Option String) (labels : List String) (k : Nat)
    (hk : k<cnfCommonAllocationKey base start 0) :
    cnfCommonAllocationVarMap base start initial labels k=initial k := by
  induction labels generalizing start initial with
  | nil => rfl
  | cons name rest ih =>
    rw [cnfCommonAllocationVarMap,ih]
    · exact Function.update_of_ne (by omega) _ _
    · unfold cnfCommonAllocationKey at *;omega

theorem current_cnf_common_allocation_varmap_lookup (base start : Nat)
    (initial : Nat → Option String) (labels : List String) (j : Fin labels.length) :
    cnfCommonAllocationVarMap base start initial labels (cnfCommonAllocationKey base start j.val)=
      some (labels.get j) := by
  induction labels generalizing start initial with
  | nil => exact Fin.elim0 j
  | cons name rest ih =>
    cases j using Fin.cases with
    | zero =>
      change cnfCommonAllocationVarMap base (start+1)
        (Function.update initial (cnfCommonAllocationKey base start 0) (some name)) rest
        (cnfCommonAllocationKey base start 0)=some name
      rw [current_cnf_common_allocation_varmap_below]
      · simp
      · unfold cnfCommonAllocationKey;omega
    | succ j =>
      simp only [cnfCommonAllocationVarMap,List.get_eq_getElem,Fin.val_succ,List.getElem_cons_succ]
      have hkey : cnfCommonAllocationKey base start (j.val+1)=
          cnfCommonAllocationKey base (start+1) j.val := by
        unfold cnfCommonAllocationKey;omega
      rw [hkey]
      simpa only [List.get_eq_getElem] using
        ih (start+1) (Function.update initial (cnfCommonAllocationKey base start 0) (some name)) j

theorem current_cnf_common_allocation_varmap_original_frame (base start : Nat)
    (initial : Nat → Option String) (labels : List String)
    (hb : ∀ k,initial k≠none → k≤base) :
    ∀ k,initial k≠none → cnfCommonAllocationVarMap base start initial labels k=initial k := by
  intro k hk
  apply current_cnf_common_allocation_varmap_below
  have h := hb k hk
  have ha := current_cnf_common_allocation_key_above base start 0
  omega

theorem current_cnf_common_allocation_varmap_fresh_labels (base start count : Nat)
    (initial : Nat → Option String) (used : List String) (j : Fin count) :
    cnfCommonAllocationVarMap base start initial (cnfCommonAllocationLabels used start count)
      (cnfCommonAllocationKey base start j.val)=
      some (pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j) := by
  have h := current_cnf_common_allocation_varmap_lookup base start initial
    (cnfCommonAllocationLabels used start count)
    ⟨j.val,by rw [current_cnf_common_allocation_labels_length];exact j.isLt⟩
  simpa only [current_cnf_common_allocation_labels_at] using h

end CryptoQUBO
