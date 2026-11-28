module
public import CryptoQUBO.CurrentCnfShortReturnJoint
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_signed_truth_lookup_frame (vm wm : Nat → Option String)
    (row : List Int) (x : String → Bool)
    (h : ∀ lit∈row,vm lit.natAbs=wm lit.natAbs) :
    cnfSignedTruth row (fun key => x ((vm key).getD ""))=
      cnfSignedTruth row (fun key => x ((wm key).getD "")) := by
  unfold cnfSignedTruth
  induction row with
  | nil => rfl
  | cons lit rest ih =>
    simp only [List.any_cons]
    rw [h lit (by simp),ih (fun k hk => h k (List.mem_cons_of_mem lit hk))]

theorem current_mixed_source_cnf_short_input_boundary (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (hb : ∀ row∈longRows,∀ lit∈row,lit.natAbs≤base)
    (hvm : ∀ key name,vm key=some name → key≤base ∧ name∈used)
    (hi : ∀ row∈shortRows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    (∀ key name,long.2 key=some name → name∈long.1.1.used) ∧
    (∀ row∈shortRows,∀ lit∈row,∃ name,long.2 lit.natAbs=some name) ∧
    (∀ x original : String → Bool,(∀ name∈used,x name=original name) →
      ∀ row∈shortRows,
      cnfSignedTruth row (fun key => x ((long.2 key).getD ""))=
        cnfSignedTruth row (fun key => original ((vm key).getD ""))) := by
  intro long
  have hm := current_mixed_source_cnf_numeric_map_invariants base limit hl used vm operations longRows hb hvm
  refine ⟨fun key name he => (hm.1 key name he).2,?_,?_⟩
  · intro row hr lit ht
    obtain ⟨name,he,hu⟩ := hi row hr lit ht
    exact ⟨name,(hm.2 lit.natAbs (hvm _ _ he).1).trans he⟩
  · intro x original hx row hr
    have hf : ∀ lit∈row,(long.2 lit.natAbs).getD ""∈used := by
      intro lit ht
      obtain ⟨name,he,hu⟩ := hi row hr lit ht
      rw [hm.2 lit.natAbs (hvm _ _ he).1,he]
      exact hu
    rw [current_cnf_signed_truth_frame (fun key => (long.2 key).getD "") row used x original hf hx]
    apply current_cnf_signed_truth_lookup_frame
    intro lit ht
    obtain ⟨name,he,_⟩ := hi row hr lit ht
    rw [hm.2 lit.natAbs (hvm _ _ he).1]

end CryptoQUBO
