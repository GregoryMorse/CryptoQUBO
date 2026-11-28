module
public import CryptoQUBO.CurrentCnfBinaryBuckets
public import CryptoQUBO.CurrentCnfGroupIncidence
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Zero is not a signed complementary pair; no DIMACS terminator is erased.
def cnfSignedTautology (row : List Int) : Bool :=
  row.any (fun lit => decide (lit≠0) && row.contains (-lit))

def cnfSignedTruth (row : List Int) (x : Nat → Bool) : Bool :=
  row.any (fun lit => Bool.xor (x lit.natAbs) (decide (lit<0)))

def cnfRemoveTautologies (rows : List (List Int)) : List (List Int) :=
  rows.filter (fun row => !cnfSignedTautology row)

theorem current_cnf_signed_tautology_pair (row : List Int) :
    cnfSignedTautology row=true ↔ ∃ lit∈row,lit≠0 ∧ -lit∈row := by
  simp [cnfSignedTautology]

theorem current_cnf_signed_opposite (lit : Int) (hn : lit≠0) (v : Bool) :
    Bool.xor v (decide (lit<0))=true ∨ Bool.xor v (decide (-lit<0))=true := by
  cases v <;> by_cases hl : lit<0 <;> simp [hl] <;> omega

theorem current_cnf_signed_tautology_truth (row : List Int) (x : Nat → Bool)
    (ht : cnfSignedTautology row=true) : cnfSignedTruth row x=true := by
  obtain ⟨lit,hl,hn,hneg⟩ := (current_cnf_signed_tautology_pair row).mp ht
  rcases current_cnf_signed_opposite lit hn (x lit.natAbs) with h|h
  · exact List.any_eq_true.mpr ⟨lit,hl,h⟩
  · exact List.any_eq_true.mpr ⟨-lit,hneg,by simpa using h⟩

theorem current_cnf_remove_tautologies_member (rows : List (List Int)) (row : List Int) :
    row∈cnfRemoveTautologies rows ↔ row∈rows ∧ cnfSignedTautology row=false := by
  simp [cnfRemoveTautologies]

theorem current_cnf_remove_tautologies_truth (rows : List (List Int)) (x : Nat → Bool) :
    (∀ row∈cnfRemoveTautologies rows,cnfSignedTruth row x=true) ↔
      ∀ row∈rows,cnfSignedTruth row x=true := by
  constructor
  · intro h row hr
    cases ht : cnfSignedTautology row with
    | false => exact h row ((current_cnf_remove_tautologies_member rows row).mpr ⟨hr,ht⟩)
    | true => exact current_cnf_signed_tautology_truth row x ht
  · intro h row hr
    exact h row ((current_cnf_remove_tautologies_member rows row).mp hr).1

theorem current_cnf_kept_abs_injective (row : List Int)
    (ht : cnfSignedTautology row=false) (a b : Int) (ha : a∈row) (hb : b∈row)
    (he : a.natAbs=b.natAbs) : a=b := by
  rcases Int.natAbs_eq_natAbs_iff.mp he with h|h
  · exact h
  · by_cases hz : a=0
    · omega
    · have hh : cnfSignedTautology row=true :=
        (current_cnf_signed_tautology_pair row).mpr ⟨a,ha,hz,by simpa [h] using hb⟩
      simp [ht] at hh

theorem current_cnf_kept_abs_nodup (row : List Int)
    (ht : cnfSignedTautology row=false) (hd : row.Nodup) :
    (row.map Int.natAbs).Nodup :=
  List.Nodup.map_on (fun a ha b hb he => current_cnf_kept_abs_injective row ht a b ha hb he) hd

theorem current_cnf_remove_tautologies_invariant (rows : List (List Int))
    (P : List Int → Prop) (h : ∀ row∈rows,P row) :
    ∀ row∈cnfRemoveTautologies rows,P row := by
  intro row hr
  exact h row ((current_cnf_remove_tautologies_member rows row).mp hr).1

theorem current_cnf_alias_finder_mask_requires_auxiliary :
    ternaryNeedsAuxiliary (cnfGroupMask
      ((cnfBinaryThreeGroup [[1,2],[1,2,-1]] 1 2 (-1)).map
        (cnfGroupIncidenceRow ![1,2,1]))) := by decide

end CryptoQUBO
