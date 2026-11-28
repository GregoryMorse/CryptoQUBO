module
public import CryptoQUBO.CurrentCnfPythonFrozenCanonical
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The fallback's ordered list of (absolute-variable key, mutable clause set).
-- Frozen clauses keep the SAME immutable objects; set equality uses contents.
def CnfPythonFrozenBucket := Finset Nat × List CnfPythonFrozenClause

def cnfPythonFrozenBucketObjects (buckets : List CnfPythonFrozenBucket) :
    List CnfPythonFrozenClause := buckets.flatMap Prod.snd

def cnfPythonFrozenBucketDecode (buckets : List CnfPythonFrozenBucket) :
    List CnfFormmapBucket :=
  buckets.map (fun bucket => (bucket.1,bucket.2.map CnfPythonFrozenClause.iteration))

def cnfPythonFrozenBucketInsert (object : CnfPythonFrozenClause) :
    List CnfPythonFrozenBucket → List CnfPythonFrozenBucket
  | [] => [(cnfFormmapClauseKey object.iteration,[object])]
  | bucket :: rest =>
      if bucket.1 = cnfFormmapClauseKey object.iteration then
        (bucket.1,cnfPythonFrozenInsert object bucket.2) :: rest
      else bucket :: cnfPythonFrozenBucketInsert object rest

theorem current_cnf_python_frozen_bucket_decode_rows (buckets : List CnfPythonFrozenBucket) :
    cnfFormmapBucketRows (cnfPythonFrozenBucketDecode buckets) =
      (cnfPythonFrozenBucketObjects buckets).map CnfPythonFrozenClause.iteration := by
  induction buckets with
  | nil => rfl
  | cons bucket rest ih =>
      rcases bucket with ⟨key,clauses⟩
      change clauses.map CnfPythonFrozenClause.iteration ++
          cnfFormmapBucketRows (cnfPythonFrozenBucketDecode rest) =
        (clauses ++ cnfPythonFrozenBucketObjects rest).map CnfPythonFrozenClause.iteration
      rw [List.map_append,ih]

-- Normalization derives this fresh content key for EVERY successive source
-- insertion. It is stronger than raw-list inequality, so different frozen
-- iteration orders cannot accidentally become distinct mathematical clauses.
theorem current_cnf_python_frozen_bucket_insert_decode (object : CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket)
    (fresh : cnfPythonFrozenKey object ∉ cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects buckets)) :
    cnfPythonFrozenBucketDecode (cnfPythonFrozenBucketInsert object buckets) =
      cnfFormmapBucketInsert object.iteration (cnfPythonFrozenBucketDecode buckets) := by
  induction buckets with
  | nil => rfl
  | cons bucket rest ih =>
      rcases bucket with ⟨key,clauses⟩
      have splitFresh : cnfPythonFrozenKey object ∉
          cnfPythonFrozenKeys clauses ++ cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects rest) := by
        change cnfPythonFrozenKey object ∉
          (clauses ++ cnfPythonFrozenBucketObjects rest).map cnfPythonFrozenKey at fresh
        rw [List.map_append] at fresh
        exact fresh
      have headFresh : cnfPythonFrozenKey object ∉ cnfPythonFrozenKeys clauses :=
        fun member => splitFresh (List.mem_append.mpr (Or.inl member))
      have tailFresh : cnfPythonFrozenKey object ∉
          cnfPythonFrozenKeys (cnfPythonFrozenBucketObjects rest) :=
        fun member => splitFresh (List.mem_append.mpr (Or.inr member))
      have rawFresh : object.iteration ∉ clauses.map CnfPythonFrozenClause.iteration := by
        intro member
        obtain ⟨other,otherMember,same⟩ := List.mem_map.mp member
        apply headFresh
        apply List.mem_map.mpr
        refine ⟨other,otherMember,?_⟩
        change other.iteration.toFinset = object.iteration.toFinset
        exact congrArg List.toFinset same
      by_cases same : key = cnfFormmapClauseKey object.iteration
      · rw [cnfPythonFrozenBucketInsert.eq_def]
        dsimp only [CnfPythonFrozenBucket]
        rw [ite_eq_left same]
        change (key,(cnfPythonFrozenInsert object clauses).map CnfPythonFrozenClause.iteration) ::
            cnfPythonFrozenBucketDecode rest =
          cnfFormmapBucketInsert object.iteration
            ((key,clauses.map CnfPythonFrozenClause.iteration) :: cnfPythonFrozenBucketDecode rest)
        rw [cnfPythonFrozenInsert,ite_eq_right headFresh,cnfFormmapBucketInsert,
          ite_eq_left same,ite_eq_right rawFresh,List.map_append]
        rfl
      · rw [cnfPythonFrozenBucketInsert.eq_def]
        dsimp only [CnfPythonFrozenBucket]
        rw [ite_eq_right same]
        change (key,clauses.map CnfPythonFrozenClause.iteration) ::
            cnfPythonFrozenBucketDecode (cnfPythonFrozenBucketInsert object rest) =
          cnfFormmapBucketInsert object.iteration
            ((key,clauses.map CnfPythonFrozenClause.iteration) :: cnfPythonFrozenBucketDecode rest)
        erw [cnfFormmapBucketInsert,ite_eq_right same,ih tailFresh]

end CryptoQUBO
