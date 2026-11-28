module
public import CryptoQUBO.OlderPackedParameterObjective
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Executable exact integer post-validation, separate from backend status or
-- numerical tolerance. Wrong-length vectors are rejected before acceptance.
def olderPackedCandidateVector {n m : Nat} (values : List Int) :
    Fin (olderPackedPhysicalWidths n m).sum → Int := fun i=>(values[i.val]?).getD 0

def olderPackedCandidateEq (rows : List OlderPackedEmittedConstraint) (values : List Int) : Bool :=
  rows.all (fun rb=>decide (olderPackedListDot rb.1 values=rb.2))

def olderPackedCandidateLe (rows : List OlderPackedEmittedConstraint) (values : List Int) : Bool :=
  rows.all (fun rb=>decide (olderPackedListDot rb.1 values≤rb.2))

def olderPackedCandidateBounds (n m : Nat) (C : Int) (values : List Int) : Bool :=
  (List.finRange (olderPackedPhysicalWidths n m).sum).all (fun i=>
    let b := ((olderPackedLiteralDefaultBounds n m C)[i.val]?).getD (0,0)
    let z := (values[i.val]?).getD 0
    decide (b.1≤z ∧ z≤b.2))

def olderPackedCandidateCheck {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int) : Bool :=
  decide (values.length=(olderPackedPhysicalWidths n m).sum) && olderPackedCandidateBounds n m C values &&
    olderPackedCandidateEq (olderPackedModeEq (m:=m) coeff known subs f) values &&
    olderPackedCandidateLe (olderPackedModeLe (m:=m) C coeff known strong f) values

theorem older_packed_candidate_vector_ofFn {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedCandidateVector (List.ofFn v)=v := by
  funext i
  unfold olderPackedCandidateVector
  have hi : i.val<(List.ofFn v).length := by simp
  rw [List.getElem?_eq_getElem hi,List.getElem_ofFn]
  rfl

theorem older_packed_candidate_vector_list {n m : Nat} (values : List Int)
    (h : values.length=(olderPackedPhysicalWidths n m).sum) :
    List.ofFn (olderPackedCandidateVector (n:=n) (m:=m) values)=values := by
  have he : olderPackedCandidateVector (n:=n) (m:=m) values=
      fun i=>values.get (i.cast h.symm) := by
    funext i
    unfold olderPackedCandidateVector
    have hi : i.val<values.length := by omega
    rw [List.getElem?_eq_getElem hi]
    rfl
  rw [he]
  rw [← List.ofFn_congr h values.get]
  exact List.ofFn_get values

theorem older_packed_candidate_eq_exact {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedCandidateEq rows (List.ofFn v)=true ↔ olderPackedEmittedAllEq rows v := by
  simp [olderPackedCandidateEq,List.all_eq_true,olderPackedEmittedAllEq]

theorem older_packed_candidate_le_exact {n m : Nat} (rows : List OlderPackedEmittedConstraint)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedCandidateLe rows (List.ofFn v)=true ↔ olderPackedEmittedAllLe rows v := by
  simp [olderPackedCandidateLe,List.all_eq_true,olderPackedEmittedAllLe]

theorem older_packed_candidate_bound_coordinate (n m : Nat) (C : Int)
    (i : Fin (olderPackedPhysicalWidths n m).sum) :
    ((olderPackedLiteralDefaultBounds n m C)[i.val]?).getD (0,0)=
      (olderPackedRawLower C (olderPackedRawEquiv n m i),olderPackedRawUpper C (olderPackedRawEquiv n m i)) := by
  rw [older_packed_literal_default_bounds_exact,older_packed_emitted_bounds_array]
  have hi : i.val<(List.ofFn (fun k : Fin (olderPackedPhysicalWidths n m).sum=>
    (olderPackedRawLower C (olderPackedRawEquiv n m k),olderPackedRawUpper C (olderPackedRawEquiv n m k)))).length := by simp
  rw [List.getElem?_eq_getElem hi,List.getElem_ofFn]
  rfl

theorem older_packed_candidate_bounds_exact {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedCandidateBounds n m C (List.ofFn v)=true ↔ olderPackedRawBounds C (olderPackedRawUnpack v) := by
  have hv (i : Fin (olderPackedPhysicalWidths n m).sum) : ((List.ofFn v)[i.val]?).getD 0=v i := by
    exact congrFun (older_packed_candidate_vector_ofFn v) i
  simp only [olderPackedCandidateBounds,List.all_eq_true,List.mem_finRange,forall_true_left,
    decide_eq_true_eq,older_packed_candidate_bound_coordinate,hv]
  unfold olderPackedRawBounds olderPackedRawUnpack
  constructor
  · intro h s
    simpa only [Equiv.apply_symm_apply] using h ((olderPackedRawEquiv n m).symm s)
  · intro h i
    simpa only [Equiv.symm_apply_apply] using h (olderPackedRawEquiv n m i)

theorem older_packed_candidate_check_ofFn {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f (List.ofFn v)=true ↔
      olderPackedModeFeasible C coeff known strong subs f v := by
  simp only [olderPackedCandidateCheck,List.length_ofFn,decide_eq_true_eq,Bool.and_eq_true,
    older_packed_candidate_bounds_exact,eq_self,true_and,older_packed_candidate_eq_exact,older_packed_candidate_le_exact,
    olderPackedModeFeasible]
  tauto

theorem older_packed_candidate_check_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true ↔
      values.length=(olderPackedPhysicalWidths n m).sum ∧
        olderPackedModeFeasible C coeff known strong subs f (olderPackedCandidateVector (n:=n) (m:=m) values) := by
  by_cases h : values.length=(olderPackedPhysicalWidths n m).sum
  · have he := older_packed_candidate_vector_list values h
    rw [← he,older_packed_candidate_check_ofFn]
    simp only [List.length_ofFn,older_packed_candidate_vector_ofFn,true_and]
  · simp [olderPackedCandidateCheck,h]

theorem older_packed_candidate_check_representation {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true ↔
      ∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,List.ofFn v=values ∧ olderPackedModeFeasible C coeff known strong subs f v := by
  rw [older_packed_candidate_check_exact]
  constructor
  · rintro ⟨h,hv⟩
    exact ⟨_,older_packed_candidate_vector_list values h,hv⟩
  · rintro ⟨v,he,hv⟩
    subst values
    simp only [List.length_ofFn,older_packed_candidate_vector_ofFn,true_and]
    exact hv

theorem older_packed_candidate_wrong_length {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int)
    (h : values.length≠(olderPackedPhysicalWidths n m).sum) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=false := by
  simp [olderPackedCandidateCheck,h]

theorem older_packed_candidate_check_contract {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true) :
    olderPackedModeQuadraticContract C coeff known strong subs f
      (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
      (olderPackedRawG (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))) :=
  (older_packed_mode_program_decode C coeff known strong subs f _
    ((older_packed_candidate_check_exact C coeff known strong subs f values).mp h).2).1

theorem older_packed_candidate_check_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    Encodes (fun x s=>(olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))).eval
      (olderSynthesisJoin x s)) (fun x=>f x=true) :=
  older_packed_mode_positive_feasible_encodes C coeff known strong subs f _
    ((older_packed_candidate_check_exact C coeff known strong subs f values).mp h).2 hc hk

end CryptoQUBO
