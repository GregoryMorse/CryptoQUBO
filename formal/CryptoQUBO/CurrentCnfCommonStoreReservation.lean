module
public import CryptoQUBO.CurrentCnfCommonAllocationMetadata
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonStoreReserved (used : List String) (store : PesNamedSparseState String) : Prop :=
  ∀ a b value,store.entries (a,b)=some value → a∈used ∧ b∈used

theorem current_cnf_common_store_reserved_mono (used larger : List String)
    (store : PesNamedSparseState String) (hsub : ∀ name∈used,name∈larger)
    (h : cnfCommonStoreReserved used store) : cnfCommonStoreReserved larger store := by
  intro a b value hm
  exact ⟨hsub a (h a b value hm).1,hsub b (h a b value hm).2⟩

theorem current_cnf_common_sparse_add_reserved (used : List String)
    (store : (String × String) → Option Int)
    (h : ∀ a b value,store (a,b)=some value → a∈used ∧ b∈used)
    (a b : String) (value : Int) (ha : a∈used) (hb : b∈used) :
    ∀ u v total,pesNamedSparseAdd store a b value (u,v)=some total → u∈used ∧ v∈used := by
  intro u v total ht
  by_cases he : (u,v)=pesNamedSparseKey a b
  · have hp : u∈used ∧ v∈used := by
      unfold pesNamedSparseKey at he
      split at he
      · obtain ⟨hu,hv⟩ := Prod.mk.inj he
        exact ⟨hu.symm ▸ ha,hv.symm ▸ hb⟩
      · obtain ⟨hu,hv⟩ := Prod.mk.inj he
        exact ⟨hu.symm ▸ hb,hv.symm ▸ ha⟩
    exact hp
  · have ho : store (u,v)=some total := by
      simpa only [pesNamedSparseAdd,Function.update_of_ne he] using ht
    exact h u v total ho

theorem current_cnf_common_named_event_reserved (used : List String)
    (store : PesNamedSparseState String) (h : cnfCommonStoreReserved used store)
    (event : PesNamedEmissionEvent String)
    (he : match event with | .inl _ => True | .inr (_,a,b) => a∈used ∧ b∈used) :
    cnfCommonStoreReserved used (pesNamedEmissionEventStep store event) := by
  cases event with
  | inl value => exact h
  | inr term =>
    obtain ⟨value,a,b⟩ := term
    exact current_cnf_common_sparse_add_reserved used store.entries h a b value he.1 he.2

theorem current_cnf_common_named_run_reserved (used : List String)
    (store : PesNamedSparseState String) (h : cnfCommonStoreReserved used store)
    (events : List (PesNamedEmissionEvent String))
    (he : ∀ event∈events,match event with | .inl _ => True | .inr (_,a,b) => a∈used ∧ b∈used) :
    cnfCommonStoreReserved used (pesNamedEmissionEventRun store events) := by
  induction events generalizing store with
  | nil => exact h
  | cons event rest ih =>
    exact ih _ (current_cnf_common_named_event_reserved used store h event (he event (by simp)))
      (fun e hm => he e (List.mem_cons_of_mem event hm))

def cnfCommonNamedGroupRun (a b aux : String) (rows : List (Fin 8 × String))
    (column : Fin 10) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  rows.foldl (fun store row => pesNamedEmissionEventRun store
    (cnfCommonAuxEvents (cnfCommonAuxPacketAt row.1 column) a b row.2 aux)) initial

theorem current_cnf_common_named_group_reserved (used : List String)
    (a b aux : String) (rows : List (Fin 8 × String)) (column : Fin 10)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial)
    (ha : a∈used) (hb : b∈used) (hs : aux∈used) (hr : ∀ row∈rows,row.2∈used) :
    cnfCommonStoreReserved used (cnfCommonNamedGroupRun a b aux rows column initial) := by
  induction rows generalizing initial with
  | nil => exact hi
  | cons row rest ih =>
    apply ih
    · apply current_cnf_common_named_run_reserved used initial hi
      intro event hm
      unfold cnfCommonAuxEvents at hm
      rcases List.mem_cons.mp hm with rfl|hm
      · exact trivial
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,ha⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,hb⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,hr row (by simp)⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hb,hb⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hb,hr row (by simp)⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hr row (by simp),hr row (by simp)⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,hs⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hb,hs⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hr row (by simp),hs⟩
      have heq := List.mem_singleton.mp hm
      subst event
      exact ⟨hs,hs⟩
    · intro r hm
      exact hr r (List.mem_cons_of_mem row hm)

end CryptoQUBO
