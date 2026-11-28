module
public import CryptoQUBO.CurrentCnfIteratorGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Typed frozen objects retain their identity and immutable iteration. Equality
-- in the source outer set uses contents, not object identity or iteration order.
inductive CnfPythonFrozenClause where
  | mk : Nat → List Int → CnfPythonFrozenClause
  deriving DecidableEq

def CnfPythonFrozenClause.identity : CnfPythonFrozenClause → Nat
  | .mk identity _ => identity

def CnfPythonFrozenClause.iteration : CnfPythonFrozenClause → List Int
  | .mk _ iteration => iteration

def cnfPythonFrozenKey (object : CnfPythonFrozenClause) : Finset Int :=
  object.iteration.toFinset

def cnfPythonFrozenKeys (objects : List CnfPythonFrozenClause) : List (Finset Int) :=
  objects.map cnfPythonFrozenKey

-- Existing equal-content objects are retained unchanged. A new object is added
-- only on the missing-key branch of the set-comprehension insertion.
def cnfPythonFrozenInsert (object : CnfPythonFrozenClause)
    (objects : List CnfPythonFrozenClause) : List CnfPythonFrozenClause :=
  if cnfPythonFrozenKey object ∈ cnfPythonFrozenKeys objects then objects
  else objects ++ [object]

def cnfPythonFrozenBuild : List CnfPythonFrozenClause →
    List CnfPythonFrozenClause → List CnfPythonFrozenClause
  | [], objects => objects
  | object :: rest, objects =>
      cnfPythonFrozenBuild rest (cnfPythonFrozenInsert object objects)

-- The first sort chooses outer-set iteration by immutable allocation labels;
-- the second is the source's cardinality/lexicographic clause_sort_key. Neither
-- changes a retained frozen object or its own iteration.
def cnfPythonNormalizeFrozen (outerOrder : LinearOrder Nat)
    (input : List CnfPythonFrozenClause) : List CnfPythonFrozenClause :=
  letI : LinearOrder Nat := outerOrder
  letI : LE Nat := outerOrder.toLE
  letI : LT Nat := outerOrder.toLT
  let objects := cnfPythonFrozenBuild input []
  (objects.mergeSort (fun a b => decide (a.identity ≤ b.identity))).mergeSort
    (fun a b => cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b))

theorem current_cnf_python_frozen_insert_keys (object : CnfPythonFrozenClause)
    (objects : List CnfPythonFrozenClause) :
    cnfPythonFrozenKeys (cnfPythonFrozenInsert object objects) =
      if cnfPythonFrozenKey object ∈ cnfPythonFrozenKeys objects then
        cnfPythonFrozenKeys objects else cnfPythonFrozenKeys objects ++ [cnfPythonFrozenKey object] := by
  by_cases present : cnfPythonFrozenKey object ∈ cnfPythonFrozenKeys objects
  · unfold cnfPythonFrozenInsert
    rw [ite_eq_left present,ite_eq_left present]
  · unfold cnfPythonFrozenInsert
    rw [ite_eq_right present,ite_eq_right present]
    simp only [cnfPythonFrozenKeys,List.map_append,List.map_cons,List.map_nil]

theorem current_cnf_python_frozen_insert_nodup (object : CnfPythonFrozenClause)
    (objects : List CnfPythonFrozenClause) (distinct : (cnfPythonFrozenKeys objects).Nodup) :
    (cnfPythonFrozenKeys (cnfPythonFrozenInsert object objects)).Nodup := by
  rw [current_cnf_python_frozen_insert_keys]
  split
  · exact distinct
  · rename_i missing
    simp_all [List.nodup_append]
    intro key member same
    subst key
    exact missing member

theorem current_cnf_python_frozen_build_nodup (input objects : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys objects).Nodup) :
    (cnfPythonFrozenKeys (cnfPythonFrozenBuild input objects)).Nodup := by
  induction input generalizing objects with
  | nil => exact distinct
  | cons object rest ih =>
      exact ih _ (current_cnf_python_frozen_insert_nodup object objects distinct)

theorem current_cnf_python_frozen_build_keys (input objects : List CnfPythonFrozenClause)
    (key : Finset Int) :
    key ∈ cnfPythonFrozenKeys (cnfPythonFrozenBuild input objects) ↔
      key ∈ cnfPythonFrozenKeys objects ∨ key ∈ cnfPythonFrozenKeys input := by
  induction input generalizing objects with
  | nil => simp [cnfPythonFrozenBuild,cnfPythonFrozenKeys]
  | cons object rest ih =>
      rw [cnfPythonFrozenBuild,ih,current_cnf_python_frozen_insert_keys]
      by_cases present : cnfPythonFrozenKey object ∈ cnfPythonFrozenKeys objects
      · rw [ite_eq_left present]
        simp only [cnfPythonFrozenKeys,List.map_cons,List.mem_cons]
        constructor
        · intro h; rcases h with h | h
          · exact Or.inl h
          · exact Or.inr (Or.inr h)
        · intro h; rcases h with h | h
          · exact Or.inl h
          · rcases h with rfl | h
            · exact Or.inl present
            · exact Or.inr h
      · rw [ite_eq_right present]
        simp only [List.mem_append,
          cnfPythonFrozenKeys,List.map_cons,List.mem_cons]
        tauto

theorem current_cnf_python_frozen_build_objects (input objects : List CnfPythonFrozenClause) :
    ∀ object ∈ cnfPythonFrozenBuild input objects, object ∈ objects ∨ object ∈ input := by
  induction input generalizing objects with
  | nil => simp [cnfPythonFrozenBuild]
  | cons first rest ih =>
      intro object member
      rcases ih _ object member with old | remaining
      · by_cases present : cnfPythonFrozenKey first ∈ cnfPythonFrozenKeys objects
        · exact Or.inl (by simpa only [cnfPythonFrozenInsert,ite_eq_left present] using old)
        · simp only [cnfPythonFrozenInsert,ite_eq_right present,List.mem_append,List.mem_singleton] at old
          rcases old with old | rfl
          · exact Or.inl old
          · exact Or.inr (by simp)
      · exact Or.inr (List.mem_cons_of_mem first remaining)

theorem current_cnf_python_normalize_frozen_perm (outerOrder : LinearOrder Nat)
    (input : List CnfPythonFrozenClause) :
    (cnfPythonNormalizeFrozen outerOrder input).Perm (cnfPythonFrozenBuild input []) := by
  unfold cnfPythonNormalizeFrozen
  exact (List.mergeSort_perm _ _).trans (List.mergeSort_perm _ _)

theorem current_cnf_python_normalize_frozen_inventory (outerOrder : LinearOrder Nat)
    (input : List CnfPythonFrozenClause) :
    (cnfPythonFrozenKeys (cnfPythonNormalizeFrozen outerOrder input)).Perm
      (cnfNormalizationKeys (input.map CnfPythonFrozenClause.iteration)) ∧
    (∀ object ∈ cnfPythonNormalizeFrozen outerOrder input, object ∈ input) := by
  have sorted := current_cnf_python_normalize_frozen_perm outerOrder input
  have distinct : (cnfPythonFrozenKeys (cnfPythonNormalizeFrozen outerOrder input)).Nodup :=
    (sorted.map cnfPythonFrozenKey).nodup_iff.mpr
      (current_cnf_python_frozen_build_nodup input [] (by simp [cnfPythonFrozenKeys]))
  constructor
  · apply (List.perm_ext_iff_of_nodup distinct
      (current_cnf_normalization_keys_nodup _)).mpr
    intro key
    change key ∈ (cnfPythonNormalizeFrozen outerOrder input).map cnfPythonFrozenKey ↔ _
    rw [(sorted.map cnfPythonFrozenKey).mem_iff]
    change key ∈ cnfPythonFrozenKeys (cnfPythonFrozenBuild input []) ↔ _
    rw [current_cnf_python_frozen_build_keys]
    simp [cnfPythonFrozenKeys,cnfPythonFrozenKey,cnfNormalizationKeys,List.map_map]
  · intro object member
    have built := sorted.mem_iff.mp member
    exact (current_cnf_python_frozen_build_objects input [] object built).resolve_left (by simp)

end CryptoQUBO
