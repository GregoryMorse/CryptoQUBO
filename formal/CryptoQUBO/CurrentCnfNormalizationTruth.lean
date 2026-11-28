module
public import CryptoQUBO.CurrentCnfNussleinGroupTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Set predicates use no chosen frozenset iteration order.
def cnfClauseSetSatisfied (clause : Finset Int) (x : Nat → Bool) : Prop :=
  ∃ lit∈clause,Bool.xor (x lit.natAbs) (decide (lit<0))=true

def cnfNormalizationKeys (rows : List (List Int)) : List (Finset Int) :=
  (rows.map List.toFinset).dedup

theorem current_cnf_signed_truth_set (row : List Int) (x : Nat → Bool) :
    cnfSignedTruth row x=true ↔ cnfClauseSetSatisfied row.toFinset x := by
  simp only [cnfSignedTruth,List.any_eq_true,cnfClauseSetSatisfied,List.mem_toFinset]

theorem current_cnf_signed_truth_set_eq (row other : List Int) (he : row.toFinset=other.toFinset)
    (x : Nat → Bool) : cnfSignedTruth row x=cnfSignedTruth other x := by
  have h : cnfSignedTruth row x=true ↔ cnfSignedTruth other x=true := by
    rw [current_cnf_signed_truth_set,current_cnf_signed_truth_set,he]
  cases hr : cnfSignedTruth row x <;> cases ho : cnfSignedTruth other x <;> simp_all

theorem current_cnf_normalization_key_member (rows : List (List Int)) (key : Finset Int) :
    key∈cnfNormalizationKeys rows ↔ ∃ row∈rows,row.toFinset=key := by
  simp [cnfNormalizationKeys]

theorem current_cnf_normalization_keys_nodup (rows : List (List Int)) :
    (cnfNormalizationKeys rows).Nodup := List.nodup_dedup _

theorem current_cnf_normalization_keys_truth (rows : List (List Int)) (x : Nat → Bool) :
    (∀ key∈cnfNormalizationKeys rows,cnfClauseSetSatisfied key x) ↔
      ∀ row∈rows,cnfSignedTruth row x=true := by
  constructor
  · intro h row hm
    apply (current_cnf_signed_truth_set row x).mpr
    exact h _ ((current_cnf_normalization_key_member rows row.toFinset).mpr ⟨row,hm,rfl⟩)
  · intro h key hm
    obtain ⟨row,hr,rfl⟩ := (current_cnf_normalization_key_member rows key).mp hm
    exact (current_cnf_signed_truth_set row x).mp (h row hr)

theorem current_cnf_normalization_outer_order_truth (rows : List (List Int))
    (keys : List (Finset Int)) (hp : keys.Perm (cnfNormalizationKeys rows)) (x : Nat → Bool) :
    (∀ key∈keys,cnfClauseSetSatisfied key x) ↔ ∀ row∈rows,cnfSignedTruth row x=true := by
  rw [←current_cnf_normalization_keys_truth rows x]
  exact ⟨fun h key hm => h key (hp.mem_iff.mpr hm),fun h key hm => h key (hp.mem_iff.mp hm)⟩

end CryptoQUBO
