module
public import CryptoQUBO.OlderPackedBackendModel
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Literal unbounded integer output arithmetic of the pinned default caller.
def olderPackedBackendTableIndex {n m : Nat} (x : Assignment n) (j : Fin m) : Nat :=
  olderSynthesisSlotCount (n+m)+1+olderSourceBigValue n x*m+j.val

def olderPackedBackendOutputWord {n m : Nat} (values : List Int) (j : Fin m) : Int :=
  ((olderSourceIndexedFrom 0 (olderSourceAssignments n)).map (fun p=>
    ((values[olderPackedBackendTableIndex p.2 j]?).getD 0)*(2 : Int)^p.1)).sum

def olderPackedBackendReconstruct (n m : Nat) (values : List Int) : List Int × List Int :=
  (values.take (olderSynthesisSlotCount (n+m)+1),(List.finRange m).map (olderPackedBackendOutputWord (n:=n) values))

def olderPackedBackendCheckedReturn {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) : Option (List Int × List Int) :=
  (olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate).map
    (olderPackedBackendReconstruct n m)

theorem older_packed_backend_table_index_exact {n m : Nat} (x : Assignment n) (j : Fin m) :
    olderPackedBackendTableIndex x j=olderPackedRawRank (olderPackedTableSlot x j) :=
  older_packed_literal_address_exact (olderPackedTableSlot x j)

theorem older_packed_backend_table_getter {n m : Nat} (values : List Int) (x : Assignment n) (j : Fin m) :
    ((values[olderPackedBackendTableIndex x j]?).getD 0)=
      olderPackedRawTable (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)) x j := by
  rw [older_packed_backend_table_index_exact]
  rfl

theorem older_packed_backend_output_word_exact {n m : Nat} (values : List Int) (j : Fin m) :
    olderPackedBackendOutputWord (n:=n) values j=
      olderPackedModeReturnCode (olderPackedCandidateVector (n:=n) (m:=m) values) j := by
  simp only [olderPackedBackendOutputWord,olderPackedModeReturnCode,older_packed_backend_table_getter]

theorem older_packed_backend_reconstruct_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true) :
    olderPackedBackendReconstruct n m values=
      (olderPackedCoefficientList (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))),
        (List.finRange m).map (fun j=>(olderSourceBaseNum (olderPackedRawG (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)) j) : Int))) := by
  obtain ⟨hl,hv⟩ := (older_packed_candidate_check_exact C coeff known strong subs f values).mp h
  have hb := hv.1
  unfold olderPackedBackendReconstruct
  apply Prod.ext
  · change values.take (olderSynthesisSlotCount (n+m)+1)=_
    calc
      _=(List.ofFn (olderPackedCandidateVector (n:=n) (m:=m) values)).take (olderSynthesisSlotCount (n+m)+1) :=
        congrArg (List.take (olderSynthesisSlotCount (n+m)+1)) (older_packed_candidate_vector_list values hl).symm
      _=_ := older_packed_mode_coefficient_prefix C _ hb
  · apply List.map_congr_left
    intro j _
    rw [older_packed_backend_output_word_exact,older_packed_mode_return_code_exact C _ hb]

theorem older_packed_backend_checked_return_exact {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (result : List Int × List Int) :
    olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result ↔
      ∃ values,candidate=some values ∧ olderPackedOriginalReturnAllowed status solutions=true ∧
        0<solutions ∧ olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true ∧
        olderPackedBackendReconstruct n m values=result := by
  simp only [olderPackedBackendCheckedReturn,Option.map_eq_some_iff]
  constructor
  · rintro ⟨values,hv,hr⟩
    obtain ⟨hc,hs,hn,hk⟩ := (older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mp hv
    exact ⟨values,hc,hs,hn,hk,hr⟩
  · rintro ⟨values,hc,hs,hn,hk,hr⟩
    exact ⟨values,(older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mpr ⟨hc,hs,hn,hk⟩,hr⟩

theorem older_packed_backend_checked_return_contract {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (result : List Int × List Int)
    (h : olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result) :
    ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,
      olderPackedModeQuadraticContract C coeff known strong subs f q g ∧
        result=(olderPackedCoefficientList q,(List.finRange m).map (fun j=>(olderSourceBaseNum (g j) : Int))) := by
  obtain ⟨values,_,_,_,hk,hr⟩ := (older_packed_backend_checked_return_exact C coeff known strong subs f status solutions candidate result).mp h
  refine ⟨_,_,older_packed_candidate_check_contract C coeff known strong subs f values hk,?_⟩
  rw [← hr]
  exact older_packed_backend_reconstruct_exact C coeff known strong subs f values hk

theorem older_packed_backend_output_word_bits {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true) (j : Fin m) (x : Assignment n) :
    (olderPackedBackendOutputWord (n:=n) values j).toNat.testBit (olderSourceBigValue n x)=
      olderPackedRawG (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)) j x := by
  rw [older_packed_backend_output_word_exact]
  exact older_packed_mode_return_code_bit C _
    ((older_packed_candidate_check_exact C coeff known strong subs f values).mp h).2.1 j x


theorem older_packed_backend_checked_return_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (result : List Int × List Int)
    (h : olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,
      Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) ∧
        result=(olderPackedCoefficientList q,(List.finRange m).map (fun j=>(olderSourceBaseNum (g j) : Int))) := by
  obtain ⟨q,g,hq,hr⟩ := older_packed_backend_checked_return_contract C coeff known strong subs f status solutions candidate result h
  exact ⟨q,g,older_packed_mode_positive_encodes C coeff known strong subs f q g hq hc hk,hr⟩

end CryptoQUBO
