module
public import CryptoQUBO.CurrentCnfFormmapBuckets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFormmapBucketSelected (formmap : Finset Nat) (bucket : CnfFormmapBucket) : Bool :=
  decide (bucket.1⊆formmap)

theorem current_cnf_formmap_bucket_filter_perm (buckets : List CnfFormmapBucket) (p : CnfFormmapBucket → Bool) :
    buckets.Perm (buckets.filter p++buckets.filter (fun b => !p b)) := by
  exact (List.filter_append_perm p buckets).symm

def cnfFormmapBucketFind (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (sortRows : List (List Int) → List (List Int)) :
    List (Finset Nat) → List CnfFormmapBucket → List (List (List Int)) × List CnfFormmapBucket
  | [],buckets => ([],buckets)
  | formmap::formmaps,buckets =>
    let selected := buckets.filter (cnfFormmapBucketSelected formmap)
    let kept := buckets.filter (fun b => !cnfFormmapBucketSelected formmap b)
    let group := (order formmap selected).flatMap (fun b => sortRows b.2)
    let later := cnfFormmapBucketFind order sortRows formmaps kept
    (group::later.1,later.2)

theorem current_cnf_formmap_selected_group_perm
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmap : Finset Nat) (buckets : List CnfFormmapBucket) :
    (cnfFormmapBucketRows buckets).Perm
      ((order formmap (buckets.filter (cnfFormmapBucketSelected formmap))).flatMap (fun b => sortRows b.2)++
        cnfFormmapBucketRows (buckets.filter (fun b => !cnfFormmapBucketSelected formmap b))) := by
  have hp := (current_cnf_formmap_bucket_filter_perm buckets (cnfFormmapBucketSelected formmap)).flatMap_right Prod.snd
  have hg := (ho formmap (buckets.filter (cnfFormmapBucketSelected formmap))).flatMap
    (fun b _ => hr b.2)
  have hsplit : (cnfFormmapBucketRows buckets).Perm
      (cnfFormmapBucketRows (buckets.filter (cnfFormmapBucketSelected formmap))++
        cnfFormmapBucketRows (buckets.filter (fun b => !cnfFormmapBucketSelected formmap b))) := by
    simpa only [cnfFormmapBucketRows,List.flatMap_append] using hp
  exact hsplit.trans (List.Perm.append_right _ hg.symm)

theorem current_cnf_formmap_bucket_find_perm
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmaps : List (Finset Nat)) (buckets : List CnfFormmapBucket) :
    (cnfFormmapBucketRows buckets).Perm
      ((cnfFormmapBucketFind order sortRows formmaps buckets).1.flatten++
        cnfFormmapBucketRows (cnfFormmapBucketFind order sortRows formmaps buckets).2) := by
  induction formmaps generalizing buckets with
  | nil => exact List.Perm.refl _
  | cons fm rest ih =>
    have hp := current_cnf_formmap_selected_group_perm order ho sortRows hr fm buckets
    have ht := ih (buckets.filter (fun b => !cnfFormmapBucketSelected fm b))
    simpa only [cnfFormmapBucketFind,List.flatten_cons,List.append_assoc] using
      hp.trans (List.Perm.append_left _ ht)

theorem current_cnf_formmap_selected_group_keys
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hr : ∀ rows,(sortRows rows).Perm rows)
    (formmap : Finset Nat) (buckets : List CnfFormmapBucket) (hs : CnfFormmapBucketsShaped buckets) :
    ∀ row∈(order formmap (buckets.filter (cnfFormmapBucketSelected formmap))).flatMap (fun b => sortRows b.2),
      cnfFormmapClauseKey row⊆formmap := by
  intro row hm
  obtain ⟨b,hb,hrow⟩ := List.mem_flatMap.mp hm
  have hb' := List.mem_filter.mp ((ho formmap _).mem_iff.mp hb)
  rw [hs b hb'.1 row ((hr b.2).mem_iff.mp hrow)]
  exact of_decide_eq_true hb'.2

end CryptoQUBO
