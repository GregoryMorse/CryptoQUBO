module
public import CryptoQUBO.CurrentCnfBinaryBuckets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfBucketInsert {K V : Type} [DecidableEq K]
    (buckets : K → List V) (entry : K × V) : K → List V :=
  fun key => if key=entry.1 then buckets key++[entry.2] else buckets key

def cnfBucketRun {K V : Type} [DecidableEq K] (entries : List (K × V)) : K → List V :=
  entries.foldl cnfBucketInsert (fun _ => [])

theorem current_cnf_bucket_fold_lookup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (initial : K → List V) (key : K) :
    entries.foldl cnfBucketInsert initial key=initial key++
      (entries.filter (fun e => decide (key=e.1))).map Prod.snd := by
  induction entries generalizing initial with
  | nil => simp
  | cons entry entries ih =>
    rw [List.foldl_cons,ih]
    by_cases h : key=entry.1 <;> simp [cnfBucketInsert,h,List.append_assoc]

theorem current_cnf_bucket_lookup {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (key : K) :
    cnfBucketRun entries key=(entries.filter (fun e => decide (key=e.1))).map Prod.snd := by
  simpa [cnfBucketRun] using current_cnf_bucket_fold_lookup entries (fun _ => []) key

theorem current_cnf_bucket_member {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (key : K) (value : V) :
    value∈cnfBucketRun entries key ↔ (key,value)∈entries := by
  rw [current_cnf_bucket_lookup]
  simp only [List.mem_map,List.mem_filter,decide_eq_true_eq]
  constructor
  · rintro ⟨⟨k,v⟩,⟨hm,hk⟩,rfl⟩; simpa [hk] using hm
  · intro hm; exact ⟨(key,value),⟨hm,rfl⟩,rfl⟩

def cnfCountInsert {K V : Type} [DecidableEq K]
    (counts : K → Nat) (entry : K × V) : K → Nat :=
  fun key => if key=entry.1 then counts key+1 else counts key

def cnfCountRun {K V : Type} [DecidableEq K] (entries : List (K × V)) : K → Nat :=
  entries.foldl cnfCountInsert (fun _ => 0)

theorem current_cnf_count_bucket_fold {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (initial : K → List V) :
    entries.foldl cnfCountInsert (fun key => (initial key).length)=
      fun key => (entries.foldl cnfBucketInsert initial key).length := by
  induction entries generalizing initial with
  | nil => rfl
  | cons entry entries ih =>
    rw [List.foldl_cons,List.foldl_cons]
    have he : cnfCountInsert (fun key => (initial key).length) entry=
        fun key => (cnfBucketInsert initial entry key).length := by
      funext key; by_cases h : key=entry.1 <;> simp [cnfCountInsert,cnfBucketInsert,h]
    rw [he,ih]

theorem current_cnf_count_bucket_length {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (key : K) :
    cnfCountRun entries key=(cnfBucketRun entries key).length := by
  have h := congrFun (current_cnf_count_bucket_fold entries (fun _ => [])) key
  simpa [cnfCountRun,cnfBucketRun] using h

-- Python dictionary insertion order is the order of first key occurrence.
def cnfBucketKeyOrder {K V : Type} [DecidableEq K] (entries : List (K × V)) : List K :=
  (entries.map Prod.fst).eraseDups

def cnfReverseCountEntries {K V : Type} [DecidableEq K]
    (entries : List (K × V)) : List (Nat × K) :=
  (cnfBucketKeyOrder entries).map (fun key => (cnfCountRun entries key,key))

def cnfReverseCountInit {K V : Type} [DecidableEq K]
    (entries : List (K × V)) : Nat → List K := cnfBucketRun (cnfReverseCountEntries entries)

theorem current_cnf_bucket_key_order_member {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (key : K) :
    key∈cnfBucketKeyOrder entries ↔ ∃ value,(key,value)∈entries := by
  simp only [cnfBucketKeyOrder,List.mem_eraseDups,List.mem_map]
  constructor
  · rintro ⟨⟨k,v⟩,hm,rfl⟩; exact ⟨v,hm⟩
  · rintro ⟨v,hm⟩; exact ⟨(key,v),hm,rfl⟩

theorem current_cnf_reverse_count_member {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (count : Nat) (key : K) :
    key∈cnfReverseCountInit entries count ↔
      key∈cnfBucketKeyOrder entries ∧ count=(cnfBucketRun entries key).length := by
  rw [cnfReverseCountInit,current_cnf_bucket_member]
  simp only [cnfReverseCountEntries,List.mem_map,Prod.mk.injEq]
  constructor
  · rintro ⟨k,hk,hc,rfl⟩
    exact ⟨hk,hc.symm.trans (current_cnf_count_bucket_length entries k)⟩
  · rintro ⟨hk,hc⟩
    exact ⟨key,hk,by rw [current_cnf_count_bucket_length,hc],rfl⟩

theorem current_cnf_reverse_count_positive {K V : Type} [DecidableEq K]
    (entries : List (K × V)) (count : Nat) (key : K)
    (hm : key∈cnfReverseCountInit entries count) : 0<count := by
  obtain ⟨hk,hc⟩ := (current_cnf_reverse_count_member entries count key).mp hm
  obtain ⟨v,hv⟩ := (current_cnf_bucket_key_order_member entries key).mp hk
  have hp := List.length_pos_of_mem ((current_cnf_bucket_member entries key v).mpr hv)
  omega

end CryptoQUBO
