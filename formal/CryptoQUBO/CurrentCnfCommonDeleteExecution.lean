module
public import CryptoQUBO.CurrentCnfCommonDeleteInvariant
public import CryptoQUBO.CurrentCnfCommonInitialization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonDeleteStep {K V : Type} [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (key : K) (row : V)
    (excluded : K) : (K → List V) × (K → Nat) × (Nat → List K) :=
  if key=excluded then state else
    (cnfDeleteBucket state.1 key row,cnfDeleteCount state.2.1 key,
      cnfReverseEraseMove state.2.2 (state.2.1 key) key)

def cnfCommonDeleteEntries {K V : Type} [DecidableEq K] [DecidableEq V]
    (entries : List (K × V)) (excluded : K)
    (initial : (K → List V) × (K → Nat) × (Nat → List K)) :
    (K → List V) × (K → Nat) × (Nat → List K) :=
  entries.foldl (fun state entry => cnfCommonDeleteStep state entry.1 entry.2 excluded) initial

def cnfCommonDeletionInvariant {K V : Type}
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) : Prop :=
  (∀ key,state.2.1 key=(state.1 key).length) ∧
  cnfReverseTracks state.2.2 state.2.1 active ∧
  (∀ key,(state.1 key).Nodup) ∧ (∀ count,(state.2.2 count).Nodup) ∧
  (∀ key,active key → 0<state.2.1 key)

def cnfCommonDeleteActiveStep {K V : Type} [DecidableEq K]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (key excluded : K) : K → Prop :=
  if key=excluded then active else cnfDeleteActive active state.2.1 key

theorem current_cnf_common_delete_step_excluded {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (key : K) (row : V) :
    cnfCommonDeleteStep state key row key=state := by simp [cnfCommonDeleteStep]

theorem current_cnf_common_delete_step_frame {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (key excluded : K) (row : V) :
    (cnfCommonDeleteStep state key row excluded).1 excluded=state.1 excluded ∧
    (cnfCommonDeleteStep state key row excluded).2.1 excluded=state.2.1 excluded := by
  by_cases he : key=excluded
  · simp [cnfCommonDeleteStep,he]
  · simp [cnfCommonDeleteStep,cnfDeleteBucket,cnfDeleteCount,he,Ne.symm he]

theorem current_cnf_common_delete_entries_frame {K V : Type}
    [DecidableEq K] [DecidableEq V] (entries : List (K × V)) (excluded : K)
    (initial : (K → List V) × (K → Nat) × (Nat → List K)) :
    (cnfCommonDeleteEntries entries excluded initial).1 excluded=initial.1 excluded ∧
    (cnfCommonDeleteEntries entries excluded initial).2.1 excluded=initial.2.1 excluded := by
  induction entries generalizing initial with
  | nil => exact ⟨rfl,rfl⟩
  | cons entry entries ih =>
    have h := ih (cnfCommonDeleteStep initial entry.1 entry.2 excluded)
    have hf := current_cnf_common_delete_step_frame initial entry.1 excluded entry.2
    exact ⟨h.1.trans hf.1,h.2.trans hf.2⟩

theorem current_cnf_common_delete_step_invariant {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (key excluded : K) (row : V) (hi : cnfCommonDeletionInvariant state active)
    (hs : key≠excluded → active key ∧ row∈state.1 key) :
    cnfCommonDeletionInvariant (cnfCommonDeleteStep state key row excluded)
      (cnfCommonDeleteActiveStep state active key excluded) := by
  by_cases he : key=excluded
  · simpa [cnfCommonDeleteStep,cnfCommonDeleteActiveStep,he] using hi
  · obtain ⟨hc,hv,hb,hd,hp⟩ := hi
    obtain ⟨ha,hr⟩ := hs he
    obtain ⟨hc',hv',hb',hd',hp',_⟩ :=
      current_cnf_delete_invariant state.1 state.2.1 state.2.2 active key row hc hv hb hd hp ha hr
    exact ⟨by simpa [cnfCommonDeleteStep,he] using hc',
      by simpa [cnfCommonDeleteStep,cnfCommonDeleteActiveStep,he] using hv',
      by simpa [cnfCommonDeleteStep,he] using hb',
      by simpa [cnfCommonDeleteStep,he] using hd',
      by simpa [cnfCommonDeleteStep,cnfCommonDeleteActiveStep,he] using hp'⟩

def cnfCommonDeleteClause (selected : Nat × Nat)
    (state : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat)))
    (row : List Int) :=
  cnfCommonDeleteEntries ((cnfCommonRowKeys row).map (fun key => (key,row))) selected state

def cnfCommonDeleteGroup (group : List (List Int)) (selected : Nat × Nat)
    (initial : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat))) :=
  group.foldl (cnfCommonDeleteClause selected) initial

theorem current_cnf_common_delete_clause_frame (selected : Nat × Nat)
    (state : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat)))
    (row : List Int) :
    (cnfCommonDeleteClause selected state row).1 selected=state.1 selected ∧
    (cnfCommonDeleteClause selected state row).2.1 selected=state.2.1 selected :=
  current_cnf_common_delete_entries_frame _ selected state

theorem current_cnf_common_delete_group_frame (group : List (List Int)) (selected : Nat × Nat)
    (initial : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat))) :
    (cnfCommonDeleteGroup group selected initial).1 selected=initial.1 selected ∧
    (cnfCommonDeleteGroup group selected initial).2.1 selected=initial.2.1 selected := by
  induction group generalizing initial with
  | nil => exact ⟨rfl,rfl⟩
  | cons row group ih =>
    have h := ih (cnfCommonDeleteClause selected initial row)
    have hf := current_cnf_common_delete_clause_frame selected initial row
    exact ⟨h.1.trans hf.1,h.2.trans hf.2⟩

end CryptoQUBO
