module
public import CryptoQUBO.CurrentIlpAcceptedBackendCodec
public import CryptoQUBO.OlderPackedNumericReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_checked_candidate_provider {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    IlpFunctionProvider
      (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
      (fun j => (ilpAllsubsSourceCode n m values j).toNat) (fun u => f u=true) := by
  have he := older_packed_candidate_check_encodes C coeff known strong subs f values h hc hk
  have hq := older_packed_candidate_check_contract C coeff known strong subs f values h
  refine ⟨he.nonnegative,?_,?_⟩
  · intro u z hz
    exact (he.zero_iff u).mp ⟨z,hz⟩
  · intro u hf
    rw [current_ilp_checked_candidate_bits C coeff known strong subs f values h]
    exact older_packed_mode_chosen_zero C coeff known strong subs f _ _ hq u hf

theorem current_ilp_checked_backend_provider {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (status : OlderPackedBackendStatus) (solutions : Nat)
    (candidate : Option (List Int)) (values : List Int)
    (h : olderPackedAcceptCandidate (m:=m) C coeff known strong subs f status solutions candidate=some values)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    IlpFunctionProvider
      (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
      (fun j => (ilpAllsubsSourceCode n m values j).toNat) (fun u => f u=true) := by
  exact current_ilp_checked_candidate_provider C coeff known strong subs f values
    ((older_packed_accept_candidate_exact C coeff known strong subs f status solutions candidate values).mp h).2.2.2 hc hk

theorem current_ilp_checked_backend_return {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (status : OlderPackedBackendStatus) (solutions : Nat)
    (candidate : Option (List Int)) (result : List Int × List Int)
    (h : olderPackedBackendCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    ∃ values,candidate=some values ∧
      result=(values.take ((n+m)*(n+m+1)/2+1),
        (List.finRange m).map (fun j => ilpAllsubsSourceCode n m values j)) ∧
      IlpFunctionProvider
        (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
        (fun j => (ilpAllsubsSourceCode n m values j).toNat) (fun u => f u=true) := by
  obtain ⟨values,hv,_,_,hcheck,hr⟩ :=
    (older_packed_backend_checked_return_exact C coeff known strong subs f status solutions candidate result).mp h
  refine ⟨values,hv,?_,current_ilp_checked_candidate_provider C coeff known strong subs f values hcheck hc hk⟩
  rw [←hr,current_ilp_backend_reconstruct]

theorem current_cnf_formmap_checked_backend_provider (group : List (List Int))
    (m : Nat) (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment (cnfFormmapGroupOrder group).length → Bool)))
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (status : OlderPackedBackendStatus) (solutions : Nat) (candidate : Option (List Int)) (values : List Int)
    (hkey : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (h : olderPackedAcceptCandidate (m:=m) C coeff known strong subs cached status solutions candidate=some values)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    let n := (cnfFormmapGroupOrder group).length
    IlpFunctionProvider
      (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
      (fun j => (ilpAllsubsSourceCode n m values j).toNat)
      (fun u => cnfFormmapSortedFunction group u=true) := by
  apply current_cnf_formmap_cache_provider _ _ cached _ hkey
  exact current_ilp_checked_backend_provider C coeff known strong subs cached status solutions candidate values h hc hk

theorem current_ilp_checked_rounded_return {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (status : OlderPackedBackendStatus) (solutions : Nat)
    (candidate : Option (List Rat)) (result : List Int × List Int)
    (h : olderPackedPythonCheckedReturn (m:=m) C coeff known strong subs f status solutions candidate=some result)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    ∃ raw,candidate=some raw ∧
      let values := olderPackedPythonRoundedCandidate raw
      result=(values.take ((n+m)*(n+m+1)/2+1),
        (List.finRange m).map (fun j => ilpAllsubsSourceCode n m values j)) ∧
      IlpFunctionProvider
        (olderPackedRawQ (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values)))
        (fun j => (ilpAllsubsSourceCode n m values j).toNat) (fun u => f u=true) := by
  obtain ⟨raw,hv,_,_,hcheck,hr⟩ :=
    (older_packed_python_checked_return_exact C coeff known strong subs f status solutions candidate result).mp h
  refine ⟨raw,hv,?_,current_ilp_checked_candidate_provider C coeff known strong subs f _ hcheck hc hk⟩
  rw [←hr,current_ilp_backend_reconstruct]

end CryptoQUBO
