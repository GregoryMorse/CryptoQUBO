module
public import CryptoQUBO.OlderPackedCandidateValidation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Symbolic GRB branches at pinned source lines310-316, independent of library
-- numeric status codes. This validates candidates, not the optimizer internally.
inductive OlderPackedBackendStatus where
  | optimal | solutionLimit | userObjLimit | interrupted | timeLimit | other
  deriving DecidableEq,BEq

def olderPackedOriginalReturnAllowed (status : OlderPackedBackendStatus) (solutions : Nat) : Bool :=
  match status with
  | .optimal | .solutionLimit | .userObjLimit | .interrupted => true
  | .timeLimit => decide (0<solutions)
  | .other => false

def olderPackedCandidateAvailable (status : OlderPackedBackendStatus) (solutions : Nat) : Bool :=
  olderPackedOriginalReturnAllowed status solutions && decide (0<solutions)

def olderPackedAcceptCandidate {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) : Option (List Int) :=
  match candidate with
  | none => none
  | some values => if olderPackedCandidateAvailable status solutions &&
      olderPackedCandidateCheck (m:=m) C coeff known strong subs f values then some values else none

theorem older_packed_candidate_available_exact (status : OlderPackedBackendStatus) (solutions : Nat) :
    olderPackedCandidateAvailable status solutions=true ↔
      olderPackedOriginalReturnAllowed status solutions=true ∧ 0<solutions := by
  simp [olderPackedCandidateAvailable]

theorem older_packed_candidate_zero_solutions (status : OlderPackedBackendStatus) :
    olderPackedCandidateAvailable status 0=false := by simp [olderPackedCandidateAvailable]

theorem older_packed_original_interrupted_no_solution :
    olderPackedOriginalReturnAllowed .interrupted 0=true ∧ olderPackedCandidateAvailable .interrupted 0=false := by
  constructor <;> rfl

theorem older_packed_accept_candidate_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (values : List Int) :
    olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate=some values ↔
      candidate=some values ∧ olderPackedOriginalReturnAllowed status solutions=true ∧ 0<solutions ∧
        olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true := by
  cases candidate with
  | none => simp [olderPackedAcceptCandidate]
  | some vs =>
    by_cases h : (olderPackedCandidateAvailable status solutions && olderPackedCandidateCheck (m:=m) C coeff known strong subs f vs)=true
    · simp only [olderPackedAcceptCandidate,h,↓reduceIte,Option.some.injEq]
      have ht : olderPackedCandidateAvailable status solutions=true ∧ olderPackedCandidateCheck (m:=m) C coeff known strong subs f vs=true := by simpa only [Bool.and_eq_true] using h
      obtain ⟨ha,hn⟩ := (older_packed_candidate_available_exact status solutions).mp ht.1
      constructor
      · intro he;subst values;exact ⟨rfl,ha,hn,ht.2⟩
      · exact fun he=>he.1
    · simp only [olderPackedAcceptCandidate,h]
      constructor
      · intro he;cases he
      · rintro ⟨he,ha,hn,hc⟩
        have eqv := Option.some.inj he
        subst values
        apply False.elim
        apply h
        simp only [Bool.and_eq_true]
        exact ⟨(older_packed_candidate_available_exact status solutions).mpr ⟨ha,hn⟩,hc⟩

theorem older_packed_accept_candidate_feasible {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (values : List Int)
    (h : olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate=some values) :
    values.length=(olderPackedPhysicalWidths n m).sum ∧
      olderPackedModeFeasible C coeff known strong subs f (olderPackedCandidateVector (n:=n) (m:=m) values) :=
  (older_packed_candidate_check_exact C coeff known strong subs f values).mp
    ((older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mp h).2.2.2

theorem older_packed_accept_candidate_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (values : List Int)
    (h : olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate=some values)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    Encodes (fun x s=>(olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))).eval
      (olderSynthesisJoin x s)) (fun x=>f x=true) :=
  older_packed_candidate_check_encodes C coeff known strong subs f values
    ((older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mp h).2.2.2 hc hk


theorem older_packed_accept_no_solutions {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (candidate : Option (List Int)) :
    olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status 0 candidate=none := by
  cases candidate <;> simp [olderPackedAcceptCandidate,older_packed_candidate_zero_solutions]

theorem older_packed_accept_invalid {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=false) :
    olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions (some values)=none := by
  simp [olderPackedAcceptCandidate,h]

theorem older_packed_accept_candidate_contract {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (values : List Int)
    (h : olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate=some values) :
    olderPackedModeQuadraticContract C coeff known strong subs f
      (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
      (olderPackedRawG (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))) :=
  older_packed_candidate_check_contract C coeff known strong subs f values
    ((older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mp h).2.2.2

end CryptoQUBO
