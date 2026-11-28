module
public import CryptoQUBO.CurrentCnfNussleinLongSupport
public import CryptoQUBO.CurrentCnfNussleinLongMapFrames
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongWellFormed (base : Nat) (state : CnfNussleinLongState) : Prop :=
  (∀ key name,state.2.2.1 key=some name → key≤base+state.1) ∧
  (∀ key name,state.2.2.1 key=some name → name∈state.2.1) ∧
  (∀ name value,state.2.2.2.1 name=some value → name∈state.2.1 ∧ ∀ input∈value.1,input∈state.2.1) ∧
  (∀ u v,(state.2.2.2.2.entries (u,v)).getD 0≠0 → u∈state.2.1 ∧ v∈state.2.1)

theorem current_cnf_nusslein_long_used_mono {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (name : String) (hn : name∈initial.2.1) :
    name∈(cnfNussleinLongStateStep base flags keys initial).2.1 :=
  List.mem_append_right _ hn

theorem current_cnf_nusslein_long_aux_reserved {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (j : Fin (cnfNussleinLongWidth n)) :
    cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j∈
      (cnfNussleinLongStateStep base flags keys initial).2.1 := by
  apply List.mem_append_left
  apply List.mem_reverse.mpr
  rw [←current_cnf_nusslein_long_labels_get initial.2.1 initial.1 (cnfNussleinLongWidth n) j]
  exact List.get_mem _ _

theorem current_cnf_nusslein_long_step_well_formed {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1) :
    cnfNussleinLongWellFormed base (cnfNussleinLongStateStep base flags keys initial) := by
  rcases hw with ⟨hbound,hmap,hmeta,hstore⟩
  let enlarged := (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)).reverse++initial.2.1
  have old (name : String) (hn : name∈initial.2.1) : name∈enlarged := List.mem_append_right _ hn
  have fresh (j : Fin (cnfNussleinLongWidth n)) :
      cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j∈enlarged :=
    current_cnf_nusslein_long_aux_reserved base flags keys initial j
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  dsimp only [cnfNussleinLongWellFormed]
  refine ⟨?_,?_,?_,?_⟩
  · intro key name hv
    have h := current_cnf_nusslein_long_map_bound base initial.1
      (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)) initial.2.2.1 hbound key name hv
    rw [current_cnf_nusslein_long_labels_length] at h
    omega
  · apply current_cnf_nusslein_long_map_image base initial.1 _ initial.2.2.1 (fun name => name∈enlarged)
    · intro key name hv;exact old name (hmap key name hv)
    · intro name hn
      exact List.mem_append_left _ (List.mem_reverse.mpr hn)
  · apply current_cnf_nusslein_long_metadata_invariant
    · intro name value hv
      have h := hmeta name value hv
      exact ⟨old name h.1,fun input hin => old input (h.2 input hin)⟩
    · intro p hp
      obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
      refine ⟨fresh j,?_⟩
      intro input hin
      change input∈List.ofFn (fun i => (initial.2.2.1 (keys i)).getD "") at hin
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hin
      exact old _ (hi i)
  · apply current_cnf_nusslein_long_physical_support enlarged flags _ _
    · intro i;exact old _ (hi i)
    · exact fresh
    · intro u v hv
      have h := hstore u v hv
      exact ⟨old u h.1,old v h.2⟩

def cnfNussleinLongReplacementKeys (base start n : Nat) : Fin (cnfNussleinLongWidth n) → Nat :=
  fun j => base+start+1+j.val

theorem current_cnf_nusslein_long_replacement_bound {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (j : Fin (cnfNussleinLongWidth n)) :
    cnfNussleinLongReplacementKeys base initial.1 n j≤
      base+(cnfNussleinLongStateStep base flags keys initial).1 := by
  change base+initial.1+1+j.val≤base+(initial.1+cnfNussleinLongWidth n)
  omega

theorem current_cnf_nusslein_long_replacement_reserved {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (j : Fin (cnfNussleinLongWidth n)) :
    ((cnfNussleinLongStateStep base flags keys initial).2.2.1
      (cnfNussleinLongReplacementKeys base initial.1 n j)).getD ""∈
        (cnfNussleinLongStateStep base flags keys initial).2.1 := by
  rw [cnfNussleinLongReplacementKeys,current_cnf_nusslein_long_state_numeric]
  exact current_cnf_nusslein_long_aux_reserved base flags keys initial j

end CryptoQUBO
