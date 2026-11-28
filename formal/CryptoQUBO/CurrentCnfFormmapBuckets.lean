module
public import CryptoQUBO.CurrentCnfFormmapRemoval
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

@[reducible]
def CnfFormmapBucket := Finset Nat × List (List Int)
def cnfFormmapClauseKey (row : List Int) : Finset Nat := (row.map Int.natAbs).toFinset
def cnfFormmapBucketRows (buckets : List CnfFormmapBucket) : List (List Int) := buckets.flatMap Prod.snd

-- First matching key; idempotent set insertion. Inner list order is retained as
-- a representation, then the finder separately sorts clauses before emission.
def cnfFormmapBucketInsert (row : List Int) : List CnfFormmapBucket → List CnfFormmapBucket
  | [] => [(cnfFormmapClauseKey row,[row])]
  | bucket::rest =>
    if bucket.1=cnfFormmapClauseKey row then
      (bucket.1,if row∈bucket.2 then bucket.2 else bucket.2++[row])::rest
    else bucket::cnfFormmapBucketInsert row rest

def cnfFormmapBucketBuild : List (List Int) → List CnfFormmapBucket → List CnfFormmapBucket
  | [],buckets => buckets
  | row::rows,buckets => cnfFormmapBucketBuild rows (cnfFormmapBucketInsert row buckets)

@[reducible]
def CnfFormmapBucketsShaped (buckets : List CnfFormmapBucket) : Prop :=
  ∀ bucket∈buckets,∀ row∈bucket.2,cnfFormmapClauseKey row=bucket.1

theorem current_cnf_formmap_move_front (row : List Int) (before after : List (List Int)) :
    (before++row::after).Perm (row::before++after) := by
  simpa only [List.append_assoc,List.singleton_append,List.cons_append,List.nil_append] using
    List.Perm.append_right after (List.perm_append_singleton row before)

theorem current_cnf_formmap_bucket_insert_perm (row : List Int) (buckets : List CnfFormmapBucket)
    (hf : row∉cnfFormmapBucketRows buckets) :
    (cnfFormmapBucketRows (cnfFormmapBucketInsert row buckets)).Perm (row::cnfFormmapBucketRows buckets) := by
  induction buckets with
  | nil => exact List.Perm.refl _
  | cons bucket rest ih =>
    have hn : row∉bucket.2 := fun hm => hf (List.mem_flatMap.mpr ⟨bucket,by simp,hm⟩)
    have hr : row∉cnfFormmapBucketRows rest := fun hm => hf (List.mem_flatMap.mpr
      (by obtain ⟨b,hb,hm⟩ := List.mem_flatMap.mp hm;exact ⟨b,List.mem_cons_of_mem bucket hb,hm⟩))
    by_cases he : bucket.1=cnfFormmapClauseKey row
    · simp only [cnfFormmapBucketInsert,ite_eq_left he,ite_eq_right hn,cnfFormmapBucketRows,List.flatMap_cons]
      simpa only [cnfFormmapBucketRows,List.append_assoc,List.singleton_append,List.cons_append,List.nil_append] using current_cnf_formmap_move_front row bucket.2 (cnfFormmapBucketRows rest)
    · simp only [cnfFormmapBucketInsert,ite_eq_right he,cnfFormmapBucketRows,List.flatMap_cons]
      exact (List.Perm.append_left bucket.2 (ih hr)).trans (current_cnf_formmap_move_front row bucket.2 _)

theorem current_cnf_formmap_bucket_insert_shape (row : List Int) (buckets : List CnfFormmapBucket)
    (hs : CnfFormmapBucketsShaped buckets) :
    CnfFormmapBucketsShaped (cnfFormmapBucketInsert row buckets) := by
  induction buckets with
  | nil =>
    intro b hb r hr
    simp only [cnfFormmapBucketInsert,List.mem_singleton] at hb
    subst b
    have he : r=row := by simpa only [List.mem_singleton] using hr
    exact congrArg cnfFormmapClauseKey he
  | cons bucket rest ih =>
    have hhead := hs bucket (by simp)
    have hrest : CnfFormmapBucketsShaped rest := fun b hb => hs b (List.mem_cons_of_mem bucket hb)
    by_cases he : bucket.1=cnfFormmapClauseKey row
    · intro b hb r hr
      simp only [cnfFormmapBucketInsert,ite_eq_left he,List.mem_cons] at hb
      rcases hb with rfl | hb
      · by_cases hm : row∈bucket.2
        · exact hhead r (by simpa only [ite_eq_left hm] using hr)
        · simp only [ite_eq_right hm,List.mem_append,List.mem_singleton] at hr
          rcases hr with hr | rfl
          · exact hhead r hr
          · exact he.symm
      · exact hrest b hb r hr
    · intro b hb r hr
      simp only [cnfFormmapBucketInsert,ite_eq_right he,List.mem_cons] at hb
      rcases hb with rfl | hb
      · exact hhead r hr
      · exact ih hrest b hb r hr

theorem current_cnf_formmap_bucket_build_perm (rows : List (List Int)) (buckets : List CnfFormmapBucket)
    (hd : rows.Nodup) (hf : ∀ row∈rows,row∉cnfFormmapBucketRows buckets) :
    (cnfFormmapBucketRows (cnfFormmapBucketBuild rows buckets)).Perm (rows++cnfFormmapBucketRows buckets) := by
  induction rows generalizing buckets with
  | nil => exact List.Perm.refl _
  | cons row rows ih =>
    have hp := current_cnf_formmap_bucket_insert_perm row buckets (hf row (by simp))
    have hrest : ∀ r∈rows,r∉cnfFormmapBucketRows (cnfFormmapBucketInsert row buckets) := by
      intro r hr hm
      rcases List.mem_cons.mp (hp.mem_iff.mp hm) with he | hm
      · exact (List.nodup_cons.mp hd).1 (he ▸ hr)
      · exact hf r (List.mem_cons_of_mem row hr) hm
    exact (ih _ hd.tail hrest).trans ((List.Perm.append_left rows hp).trans
      (current_cnf_formmap_move_front row rows (cnfFormmapBucketRows buckets)))

theorem current_cnf_formmap_bucket_build_shape (rows : List (List Int)) (buckets : List CnfFormmapBucket)
    (hs : CnfFormmapBucketsShaped buckets) : CnfFormmapBucketsShaped (cnfFormmapBucketBuild rows buckets) := by
  induction rows generalizing buckets with
  | nil => exact hs
  | cons row rows ih => exact ih _ (current_cnf_formmap_bucket_insert_shape row buckets hs)

theorem current_cnf_formmap_initial_buckets (rows : List (List Int)) (hd : rows.Nodup) :
    (cnfFormmapBucketRows (cnfFormmapBucketBuild rows [])).Perm rows ∧
      CnfFormmapBucketsShaped (cnfFormmapBucketBuild rows []) := by
  exact ⟨by simpa only [cnfFormmapBucketRows,List.flatMap_nil,List.append_nil] using
    current_cnf_formmap_bucket_build_perm rows [] hd (by simp [cnfFormmapBucketRows]),
    current_cnf_formmap_bucket_build_shape rows [] (by intro b hb;cases hb)⟩

end CryptoQUBO
