module
public import CryptoQUBO.CurrentCnfPythonFrozenBuckets
public import CryptoQUBO.CurrentCnfPythonIntegerNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPythonFrozenBucketBuild : List CnfPythonFrozenClause →
    List CnfPythonFrozenBucket → List CnfPythonFrozenBucket
  | [], buckets => buckets
  | object :: rest, buckets =>
      cnfPythonFrozenBucketBuild rest (cnfPythonFrozenBucketInsert object buckets)

theorem current_cnf_python_frozen_bucket_raw_fresh (object : CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket)
    (fresh : cnfPythonFrozenKey object ∉
      cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects buckets)) :
    object.iteration ∉ cnfFormmapBucketRows (cnfPythonFrozenBucketDecode buckets) := by
  rw [current_cnf_python_frozen_bucket_decode_rows]
  intro member
  obtain ⟨other, member, same⟩ := List.mem_map.mp member
  exact fresh (List.mem_map.mpr ⟨other, member, congrArg List.toFinset same⟩)

theorem current_cnf_python_frozen_bucket_insert_keys (object : CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket)
    (fresh : cnfPythonFrozenKey object ∉
      cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects buckets)) :
    (cnfPythonFrozenKeys
      (cnfPythonFrozenBucketObjects (cnfPythonFrozenBucketInsert object buckets))).Perm
      (cnfPythonFrozenKey object :: cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects buckets)) := by
  have permutation := current_cnf_formmap_bucket_insert_perm object.iteration
    (cnfPythonFrozenBucketDecode buckets)
    (current_cnf_python_frozen_bucket_raw_fresh object buckets fresh)
  rw [←current_cnf_python_frozen_bucket_insert_decode object buckets fresh,
    current_cnf_python_frozen_bucket_decode_rows,
    current_cnf_python_frozen_bucket_decode_rows] at permutation
  change ((cnfPythonFrozenBucketObjects (cnfPythonFrozenBucketInsert object buckets)).map
    (fun x => x.iteration.toFinset)).Perm
    (object.iteration.toFinset :: (cnfPythonFrozenBucketObjects buckets).map
      (fun x => x.iteration.toFinset))
  simpa only [List.map_map,
    Function.comp_def, List.map_cons] using permutation.map List.toFinset

-- The induction derives each insertion's freshness from input distinctness
-- and the exact preceding store inventory. No per-step oracle is supplied.
theorem current_cnf_python_frozen_bucket_build_decode (input : List CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket)
    (distinct : (cnfPythonFrozenKeys input).Nodup)
    (fresh : ∀ object ∈ input, cnfPythonFrozenKey object ∉
      cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects buckets)) :
    cnfPythonFrozenBucketDecode (cnfPythonFrozenBucketBuild input buckets) =
      cnfFormmapBucketBuild (input.map CnfPythonFrozenClause.iteration)
        (cnfPythonFrozenBucketDecode buckets) := by
  induction input generalizing buckets with
  | nil => rfl
  | cons object rest ih =>
      have missing := fresh object (by simp)
      have separated : cnfPythonFrozenKey object ∉ cnfPythonFrozenKeys rest ∧
          (cnfPythonFrozenKeys rest).Nodup := List.nodup_cons.mp distinct
      have inventory := current_cnf_python_frozen_bucket_insert_keys object buckets missing
      have restFresh : ∀ other ∈ rest, cnfPythonFrozenKey other ∉
          cnfPythonFrozenKeys
            (cnfPythonFrozenBucketObjects (cnfPythonFrozenBucketInsert object buckets)) := by
        intro other member collision
        rcases List.mem_cons.mp (inventory.mem_iff.mp collision) with same | old
        · apply separated.1
          rw [←same]
          exact List.mem_map.mpr ⟨other, member, rfl⟩
        · exact fresh other (List.mem_cons_of_mem object member) old
      rw [cnfPythonFrozenBucketBuild, List.map_cons, cnfFormmapBucketBuild,
        ih _ separated.2 restFresh,
        current_cnf_python_frozen_bucket_insert_decode object buckets missing]

theorem current_cnf_python_normalized_bucket_build (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (raw : List (List Int)) :
    cnfPythonFrozenBucketDecode
      (cnfPythonFrozenBucketBuild (cnfPythonNormalizeIntegers orders outerOrder raw) []) =
    cnfFormmapBucketBuild
      ((cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration) [] := by
  apply current_cnf_python_frozen_bucket_build_decode
  · exact (current_cnf_python_integer_normalization_inventory orders outerOrder raw).1.nodup_iff.mpr
      (current_cnf_normalization_keys_nodup raw)
  · intro object _
    change cnfPythonFrozenKey object ∉ ([] : List (Finset Int))
    exact List.not_mem_nil

end CryptoQUBO
