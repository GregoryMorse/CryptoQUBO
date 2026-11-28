module
public import CryptoQUBO.OlderPackedPythonRounding
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The first function preserves the original symbolic return predicate. The
-- second is a formal companion that validates every rounded integer slot.
def olderPackedPythonRawReturn (status : OlderPackedBackendStatus) (solutions : Nat)
    (candidate : Option (List ℚ)) : Option (List Int) :=
  if olderPackedOriginalReturnAllowed status solutions then
    candidate.map olderPackedPythonRoundedCandidate else none

def olderPackedPythonCheckedReturn {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List ℚ)) : Option (List Int × List Int) :=
  olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions
    (candidate.map olderPackedPythonRoundedCandidate)

theorem older_packed_python_near_check {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (values : Fin (olderPackedPhysicalWidths n m).sum → ℚ)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (h : ∀ i,|values i-(v i : ℚ)|<1/2) :
    olderPackedCandidateCheck (m:=m) C coeff known strong subs f
      (olderPackedPythonRoundedCandidate (List.ofFn values))=true ↔
        olderPackedBackendExactModel C coeff known strong subs f v := by
  rw [older_packed_python_rounded_near_vector values v h,older_packed_candidate_check_ofFn,
    older_packed_backend_model_exact]

theorem older_packed_python_checked_return_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List ℚ)) (result : List Int × List Int) :
    olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result ↔
      ∃ values,candidate=some values ∧ olderPackedOriginalReturnAllowed status solutions=true ∧ 0<solutions ∧
        olderPackedCandidateCheck (m:=m) C coeff known strong subs f (olderPackedPythonRoundedCandidate values)=true ∧
        olderPackedBackendReconstruct n m (olderPackedPythonRoundedCandidate values)=result := by
  unfold olderPackedPythonCheckedReturn
  rw [older_packed_backend_checked_return_exact]
  constructor
  · rintro ⟨ints,hc,hs,hn,hk,hr⟩
    obtain ⟨values,hv,hi⟩ := Option.map_eq_some_iff.mp hc
    subst ints
    exact ⟨values,hv,hs,hn,hk,hr⟩
  · rintro ⟨values,hv,hs,hn,hk,hr⟩
    exact ⟨_,by rw [hv];rfl,hs,hn,hk,hr⟩

theorem older_packed_python_checked_return_contract {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List ℚ)) (result : List Int × List Int)
    (h : olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result) :
    ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,
      olderPackedModeQuadraticContract C coeff known strong subs f q g ∧
        result=(olderPackedCoefficientList q,(List.finRange m).map (fun j=>(olderSourceBaseNum (g j) : Int))) :=
  older_packed_backend_checked_return_contract C coeff known strong subs f status solutions _ result h

theorem older_packed_python_checked_return_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List ℚ)) (result : List Int × List Int)
    (h : olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,
      Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) ∧
        result=(olderPackedCoefficientList q,(List.finRange m).map (fun j=>(olderSourceBaseNum (g j) : Int))) :=
  older_packed_backend_checked_return_encodes C coeff known strong subs f status solutions _ result h hc hk

theorem older_packed_python_checked_return_near {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat)
    (values : Fin (olderPackedPhysicalWidths n m).sum → ℚ)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hn : ∀ i,|values i-(v i : ℚ)|<1/2)
    (hv : olderPackedBackendExactModel C coeff known strong subs f v)
    (hs : olderPackedOriginalReturnAllowed status solutions=true) (hc : 0<solutions) :
    olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status solutions (some (List.ofFn values))=
      some (olderPackedBackendReconstruct n m (List.ofFn v)) := by
  apply (older_packed_python_checked_return_exact C coeff known strong subs f status solutions _ _).mpr
  refine ⟨List.ofFn values,rfl,hs,hc,(older_packed_python_near_check C coeff known strong subs f values v hn).mpr hv,?_⟩
  rw [older_packed_python_rounded_near_vector values v hn]

theorem older_packed_python_checked_return_zero_rejected {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (candidate : Option (List ℚ)) :
    olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status 0 candidate=none := by
  unfold olderPackedPythonCheckedReturn olderPackedBackendCheckedReturn
  rw [older_packed_accept_no_solutions]
  rfl

theorem older_packed_python_raw_return_exact (status : OlderPackedBackendStatus) (solutions : Nat)
    (candidate : Option (List ℚ)) (result : List Int) :
    olderPackedPythonRawReturn status solutions candidate=some result ↔
      olderPackedOriginalReturnAllowed status solutions=true ∧
        ∃ values,candidate=some values ∧ olderPackedPythonRoundedCandidate values=result := by
  unfold olderPackedPythonRawReturn
  split_ifs with h
  · simp only [h,true_and,Option.map_eq_some_iff]
  · simp [h]

theorem older_packed_python_raw_zero_count_may_return :
    olderPackedPythonRawReturn .optimal 0 (some [1,-1])=some [1,-1] := by
  norm_num [olderPackedPythonRawReturn,olderPackedOriginalReturnAllowed,olderPackedPythonRoundedCandidate,
    olderPackedPythonRound]

theorem older_packed_python_raw_return_is_not_validation :
    olderPackedPythonRawReturn .optimal 1 (some [1/2,-1/2])=some [0,0] ∧
      olderPackedCandidateCheck (n:=1) (m:=0) 2 none [] [] none (fun x=>x 0) [0,0]=false ∧
        olderPackedPythonCheckedReturn (n:=1) (m:=0) 2 none [] [] none (fun x=>x 0)
          .optimal 1 (some [1/2,-1/2])=none := by
  have hh : olderPackedPythonRoundedCandidate [1/2,-1/2]=[0,0] := by
    simp only [olderPackedPythonRoundedCandidate,List.map_cons,List.map_nil,
      older_packed_python_round_half_examples.1,older_packed_python_round_half_examples.2.1]
  simp only [olderPackedPythonRawReturn,olderPackedOriginalReturnAllowed,↓reduceIte,
    olderPackedPythonCheckedReturn,Option.map_some,hh]
  decide

end CryptoQUBO
