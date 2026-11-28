module
public import CryptoQUBO.CurrentCnfSparsePairKeys
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSparseEventKeys : List (PesNamedEmissionEvent String) → List (String × String)
  | [] => []
  | .inl _ :: rest => cnfSparseEventKeys rest
  | .inr (v,a,b) :: rest => pesNamedSparseKey a b :: cnfSparseEventKeys rest

def cnfSparseFiniteKeys (store : (String × String) → Option Int) : Prop :=
  ∃ keys : List (String × String),∀ key,store key≠none → key∈keys

def cnfSparseDictionaryReady (store : (String × String) → Option Int) : Prop :=
  cnfSparsePairKeys store ∧ cnfSparseFiniteKeys store

theorem current_cnf_sparse_add_support (store : (String × String) → Option Int)
    (a b : String) (v : Int) (key : String × String)
    (h : pesNamedSparseAdd store a b v key≠none) :
    store key≠none ∨ key=pesNamedSparseKey a b := by
  by_cases he : key=pesNamedSparseKey a b
  · exact Or.inr he
  · exact Or.inl (by simpa [pesNamedSparseAdd,Function.update_apply,he] using h)

theorem current_cnf_sparse_events_support (state : PesNamedSparseState String)
    (events : List (PesNamedEmissionEvent String)) (key : String × String)
    (h : (pesNamedEmissionEventRun state events).entries key≠none) :
    state.entries key≠none ∨ key∈cnfSparseEventKeys events := by
  induction events generalizing state with
  | nil => exact Or.inl h
  | cons e rest ih =>
    rcases ih (pesNamedEmissionEventStep state e) h with hs | hr
    · cases e with
      | inl v => exact Or.inl hs
      | inr p =>
        rcases current_cnf_sparse_add_support state.entries p.2.1 p.2.2 p.1 key hs with ho | he
        · exact Or.inl ho
        · exact Or.inr (by simp [cnfSparseEventKeys,he])
    · exact Or.inr (by cases e <;> simp_all [cnfSparseEventKeys])

theorem current_cnf_sparse_events_finite (state : PesNamedSparseState String)
    (h : cnfSparseFiniteKeys state.entries) (events : List (PesNamedEmissionEvent String)) :
    cnfSparseFiniteKeys (pesNamedEmissionEventRun state events).entries := by
  obtain ⟨keys,hk⟩ := h
  refine ⟨keys++cnfSparseEventKeys events,?_⟩
  intro key hm
  rcases current_cnf_sparse_events_support state events key hm with ho | he
  · exact List.mem_append_left _ (hk key ho)
  · exact List.mem_append_right _ he

theorem current_cnf_sparse_empty_ready : cnfSparseDictionaryReady (fun _ => none) := by
  refine ⟨current_cnf_sparse_empty_pair_keys,[],?_⟩
  intro key h
  exact False.elim (h rfl)

theorem current_cnf_sparse_events_ready (state : PesNamedSparseState String)
    (h : cnfSparseDictionaryReady state.entries) (events : List (PesNamedEmissionEvent String)) :
    cnfSparseDictionaryReady (pesNamedEmissionEventRun state events).entries :=
  ⟨current_cnf_sparse_events_pair_keys state h.1 events,current_cnf_sparse_events_finite state h.2 events⟩

theorem current_cnf_sparse_finite_exact_domain (store : (String × String) → Option Int)
    (h : cnfSparseFiniteKeys store) :
    ∃ keys : List (String × String),keys.Nodup ∧ ∀ key,key∈keys ↔ store key≠none := by
  obtain ⟨support,hs⟩ := h
  refine ⟨support.dedup.filter (fun key => decide (store key≠none)),?_,?_⟩
  · exact (List.nodup_dedup support).filter _
  · intro key
    simp only [List.mem_filter,List.mem_dedup,decide_eq_true_eq]
    exact ⟨fun h => h.2,fun h => ⟨hs key h,h⟩⟩

end CryptoQUBO
