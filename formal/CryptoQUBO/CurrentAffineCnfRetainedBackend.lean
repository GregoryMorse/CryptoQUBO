module
public import CryptoQUBO.CurrentAffineCnfOptionalWireReturn
public import CryptoQUBO.CurrentIlpCheckedBackendProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The original function and the SAME checked backend reply are retained with
-- the concrete (coefficient-list, integer-code-list) marker payload.
inductive CurrentCnfRetainedBackendReply where
  | mk : (n m : Nat) → (Fin n → String) → Int → Option Int → List Int → List Int →
      Option (List (Assignment n → Bool)) → (Assignment n → Bool) →
      OlderPackedBackendStatus → Nat → Option (List Int) → (List Int × List Int) →
      CurrentCnfRetainedBackendReply

def CurrentCnfRetainedBackendAccepted : CurrentCnfRetainedBackendReply → Prop
  | .mk _ m _ C coeff known strong subs f status solutions candidate result =>
      olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result ∧
      0<olderPackedModeScale coeff ∧ (∀ j : Fin m,(j.val : Int)∉known)

def CurrentCnfRetainedBackendMatches : CurrentCnfRetainedBackendReply → MixedSourceMap → Prop
  | .mk n m inputs _ _ _ _ _ f _ _ _ result, map =>
      ∃ (q : Quadratic (n+m)) (codes : Fin m → Nat),
        map=.inr ⟨n,m,inputs,codes,q,(fun u => f u=true)⟩ ∧
        result=(olderPackedCoefficientList q,List.ofFn (fun j => Int.ofNat (codes j)))

def currentCnfRetainedBackendWires : CurrentCnfRetainedBackendReply → List String
  | .mk _ _ inputs _ _ _ _ _ _ _ _ _ _ => List.ofFn inputs

def CurrentCnfRetainedBackendTruth (value : String → Bool) : CurrentCnfRetainedBackendReply → Prop
  | .mk _ _ inputs _ _ _ _ _ f _ _ _ _ => f (value ∘ inputs)=true

theorem current_cnf_retained_backend_reply_provider (reply : CurrentCnfRetainedBackendReply)
    (accepted : CurrentCnfRetainedBackendAccepted reply) :
    ∃ map,CurrentCnfRetainedBackendMatches reply map ∧ MixedSourceProvider map := by
  cases reply with
  | mk n m inputs C coeff known strong subs f status solutions candidate result =>
    obtain ⟨returned,positive,unknown⟩ := accepted
    obtain ⟨values,_,_,_,checked,reconstructed⟩ :=
      (older_packed_backend_checked_return_exact C coeff known strong subs f status solutions candidate result).mp returned
    have bounds := ((older_packed_candidate_check_exact C coeff known strong subs f values).mp checked).2.1
    let raw := olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)
    let q := olderPackedRawQ raw
    let codes := fun j : Fin m => olderSourceBaseNum (olderPackedRawG raw j)
    have codeEquality : (fun j : Fin m => (ilpAllsubsSourceCode n m values j).toNat)=codes := by
      funext j
      rw [current_ilp_backend_source_code,older_packed_backend_output_word_exact,
        older_packed_mode_return_code_exact C _ bounds,Int.toNat_natCast]
    have provider := current_ilp_checked_candidate_provider C coeff known strong subs f values checked positive unknown
    rw [codeEquality] at provider
    have payload : result=(olderPackedCoefficientList q,List.ofFn (fun j => Int.ofNat (codes j))) := by
      have exactPayload := reconstructed.symm.trans
        (older_packed_backend_reconstruct_exact C coeff known strong subs f values checked)
      simpa [q,codes,raw,List.ofFn_eq_map] using exactPayload
    refine ⟨.inr ⟨n,m,inputs,codes,q,(fun u => f u=true)⟩,?_,provider⟩
    exact ⟨q,codes,rfl,payload⟩

theorem current_cnf_retained_backend_matches_semantics (reply : CurrentCnfRetainedBackendReply)
    (map : MixedSourceMap) (matched : CurrentCnfRetainedBackendMatches reply map) :
    mixedSourceWires map=currentCnfRetainedBackendWires reply ∧
      ∀ value,MixedSourceSatisfied value map ↔ CurrentCnfRetainedBackendTruth value reply := by
  cases reply with
  | mk n m inputs C coeff known strong subs f status solutions candidate result =>
    obtain ⟨q,codes,rfl,_⟩ := matched
    exact ⟨rfl,fun _ => Iff.rfl⟩

theorem current_cnf_retained_backend_family_providers (replies : List CurrentCnfRetainedBackendReply)
    (accepted : ∀ reply∈replies,CurrentCnfRetainedBackendAccepted reply) :
    ∃ maps,List.Forall₂ CurrentCnfRetainedBackendMatches replies maps ∧
      ∀ map∈maps,MixedSourceProvider map := by
  induction replies with
  | nil => exact ⟨[],.nil,by simp⟩
  | cons reply replies ih =>
    obtain ⟨map,matched,provider⟩ := current_cnf_retained_backend_reply_provider reply
      (accepted reply (by simp))
    obtain ⟨maps,matching,providers⟩ := ih (fun item member => accepted item (List.mem_cons_of_mem reply member))
    refine ⟨map::maps,.cons matched matching,?_⟩
    intro item member
    rcases List.mem_cons.mp member with rfl | member
    · exact provider
    · exact providers item member

theorem current_cnf_retained_backend_family_semantics (replies : List CurrentCnfRetainedBackendReply)
    (maps : List MixedSourceMap) (matching : List.Forall₂ CurrentCnfRetainedBackendMatches replies maps) :
    maps.flatMap mixedSourceWires=replies.flatMap currentCnfRetainedBackendWires ∧
      ∀ value,(∀ map∈maps,MixedSourceSatisfied value map) ↔
        ∀ reply∈replies,CurrentCnfRetainedBackendTruth value reply := by
  induction matching with
  | nil => exact ⟨rfl,by simp⟩
  | @cons reply map replies maps matched matching ih =>
    have first := current_cnf_retained_backend_matches_semantics reply map matched
    constructor
    · simp only [List.flatMap_cons,first.1,ih.1]
    · intro value
      simp only [List.forall_mem_cons,first.2 value,ih.2 value]

end CryptoQUBO
