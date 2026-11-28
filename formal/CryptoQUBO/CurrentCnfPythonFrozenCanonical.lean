module
public import CryptoQUBO.CurrentCnfSourceClauseOrdering
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPythonFrozenSourceSort (objects : List CnfPythonFrozenClause) :
    List CnfPythonFrozenClause :=
  objects.mergeSort (fun a b => cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b))

theorem current_cnf_python_frozen_source_sorted (objects : List CnfPythonFrozenClause) :
    (cnfPythonFrozenSourceSort objects).Pairwise
      (fun a b => cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b) = true) := by
  exact List.pairwise_mergeSort
    (le := fun a b : CnfPythonFrozenClause =>
      cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b))
    (fun a b c => current_cnf_source_clause_compare_trans
      (cnfPythonFrozenKey a) (cnfPythonFrozenKey b) (cnfPythonFrozenKey c))
    (fun a b => by simpa only [Bool.or_eq_true] using
      current_cnf_source_clause_compare_total (cnfPythonFrozenKey a) (cnfPythonFrozenKey b)) objects

theorem current_cnf_python_frozen_source_sort_unique (objects other : List CnfPythonFrozenClause)
    (same : objects.Perm other) (distinct : (cnfPythonFrozenKeys objects).Nodup) :
    cnfPythonFrozenSourceSort objects = cnfPythonFrozenSourceSort other := by
  have leftPerm : (cnfPythonFrozenSourceSort objects).Perm objects := List.mergeSort_perm _ _
  have rightPerm : (cnfPythonFrozenSourceSort other).Perm other := List.mergeSort_perm _ _
  have permutation := leftPerm.trans (same.trans rightPerm.symm)
  refine List.Perm.eq_of_pairwise ?_ (current_cnf_python_frozen_source_sorted objects)
    (current_cnf_python_frozen_source_sorted other) permutation
  intro a b ha hb ab ba
  exact ((List.nodup_map_iff_inj_on distinct.of_map).mp distinct)
    a (leftPerm.mem_iff.mp ha) b (same.mem_iff.mpr (rightPerm.mem_iff.mp hb))
    (current_cnf_source_clause_compare_antisymm _ _ ab ba)

theorem current_cnf_python_frozen_build_disjoint (input objects : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys input).Nodup)
    (fresh : ∀ object ∈ input, cnfPythonFrozenKey object ∉ cnfPythonFrozenKeys objects) :
    cnfPythonFrozenBuild input objects = objects ++ input := by
  induction input generalizing objects with
  | nil => simp [cnfPythonFrozenBuild]
  | cons first rest ih =>
      have headDistinct : cnfPythonFrozenKey first ∉ cnfPythonFrozenKeys rest ∧
          (cnfPythonFrozenKeys rest).Nodup := List.nodup_cons.mp distinct
      have missing := fresh first (by simp)
      have restFresh : ∀ object ∈ rest,
          cnfPythonFrozenKey object ∉ cnfPythonFrozenKeys (objects ++ [first]) := by
        intro object member collision
        simp only [cnfPythonFrozenKeys,List.map_append,List.map_cons,List.map_nil,
          List.mem_append,List.mem_singleton] at collision
        rcases collision with old | equal
        · exact fresh object (List.mem_cons_of_mem first member) old
        · apply headDistinct.1
          rw [←equal]
          exact List.mem_map.mpr ⟨object,member,rfl⟩
      rw [cnfPythonFrozenBuild,cnfPythonFrozenInsert,ite_eq_right missing,
        ih _ headDistinct.2 restFresh]
      simp only [List.append_assoc,List.singleton_append]

theorem current_cnf_python_frozen_build_distinct (input : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys input).Nodup) :
    cnfPythonFrozenBuild input [] = input := by
  simpa only [List.nil_append] using current_cnf_python_frozen_build_disjoint input [] distinct
    (by simp [cnfPythonFrozenKeys])

theorem current_cnf_python_frozen_normalized_sorted (outerOrder : LinearOrder Nat)
    (input : List CnfPythonFrozenClause) :
    (cnfPythonNormalizeFrozen outerOrder input).Pairwise
      (fun a b => cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b) = true) := by
  unfold cnfPythonNormalizeFrozen
  exact current_cnf_python_frozen_source_sorted _

theorem current_cnf_python_frozen_outer_order_independent
    (first second : LinearOrder Nat) (input : List CnfPythonFrozenClause) :
    cnfPythonNormalizeFrozen first input = cnfPythonNormalizeFrozen second input := by
  unfold cnfPythonNormalizeFrozen
  change cnfPythonFrozenSourceSort _ = cnfPythonFrozenSourceSort _
  apply current_cnf_python_frozen_source_sort_unique
  · exact (List.mergeSort_perm _ _).trans (List.mergeSort_perm _ _).symm
  · exact ((List.mergeSort_perm _ _).map cnfPythonFrozenKey).nodup_iff.mpr
      (current_cnf_python_frozen_build_nodup input [] (by simp [cnfPythonFrozenKeys]))

theorem current_cnf_python_frozen_normalize_fixed (outerOrder : LinearOrder Nat)
    (input : List CnfPythonFrozenClause) (distinct : (cnfPythonFrozenKeys input).Nodup)
    (sorted : input.Pairwise
      (fun a b => cnfSourceClauseLessEq (cnfPythonFrozenKey a) (cnfPythonFrozenKey b) = true)) :
    cnfPythonNormalizeFrozen outerOrder input = input := by
  unfold cnfPythonNormalizeFrozen
  rw [current_cnf_python_frozen_build_distinct input distinct]
  change cnfPythonFrozenSourceSort _ = input
  refine (current_cnf_python_frozen_source_sort_unique _ input (List.mergeSort_perm _ _) ?_).trans ?_
  · exact ((List.mergeSort_perm _ _).map cnfPythonFrozenKey).nodup_iff.mpr distinct
  · exact List.mergeSort_of_pairwise sorted

theorem current_cnf_python_frozen_normalize_idempotent
    (first second : LinearOrder Nat) (input : List CnfPythonFrozenClause) :
    cnfPythonNormalizeFrozen second (cnfPythonNormalizeFrozen first input) =
      cnfPythonNormalizeFrozen first input := by
  apply current_cnf_python_frozen_normalize_fixed
  · exact (current_cnf_python_normalize_frozen_inventory first input).1.nodup_iff.mpr
      (current_cnf_normalization_keys_nodup _)
  · exact current_cnf_python_frozen_normalized_sorted first input

end CryptoQUBO
