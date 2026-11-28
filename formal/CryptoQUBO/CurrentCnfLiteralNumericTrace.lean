module
public import CryptoQUBO.CurrentMixedSourceCnfOptionalFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_counter_mono (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    cursor.1.counter≤(cnfLiteralNfStep cursor C nfCandidate).1.counter := by
  rw [current_cnf_literal_nf_counter]
  unfold cnfSourceNfCounter
  omega

theorem current_cnf_literal_head_counter_ge (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    cursor.1.counter+1≤(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.counter := by
  rw [current_cnf_literal_head_counter]
  unfold cnfSourceSplitCounter
  omega

theorem current_cnf_literal_execution_counter_mono (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) :
    cursor.1.counter≤(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.counter := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · have hh := current_cnf_literal_head_counter_ge cursor C limit eqCandidate nfCandidate
    have hr := current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
    omega
  · exact current_cnf_literal_nf_counter_mono cursor C nfCandidate
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

-- Numeric insertions occur only at equality allocations, before the head NF call.
def cnfLiteralNumericEntries (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) :
    List (Nat × String) :=
  if limit<C.length then
    (base+cursor.1.counter.toNat+1,pesFreshName cursor.1.used (eqCandidate cursor.1.counter))::
      cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate
        (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
        (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
  else []
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_numeric_entries_bounds (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hc : 0≤cursor.1.counter) :
    ∀ entry∈cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate cursor C,
      base+cursor.1.counter.toNat<entry.1 ∧
      entry.1≤base+(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.counter.toNat ∧
      entry.2∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used := by
  rw [cnfLiteralNumericEntries,cnfLiteralExecute]
  split_ifs with hloop
  · let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hh := current_cnf_literal_head_counter_ge cursor C limit eqCandidate nfCandidate
    have hn : 0≤next.1.counter := by dsimp only [next]; omega
    have hmono := current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate next residual
    intro entry he
    rcases List.mem_cons.mp he with he | he
    · subst entry
      refine ⟨by omega,?_,?_⟩
      · change base+cursor.1.counter.toNat+1≤base+(cnfLiteralExecute limit hl eqCandidate nfCandidate next residual).1.counter.toNat
        change cursor.1.counter+1≤next.1.counter at hh
        omega
      · apply current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate next residual
        change pesFreshName cursor.1.used (eqCandidate cursor.1.counter)∈next.1.used
        dsimp only [next]
        rw [current_cnf_literal_head_used]
        exact List.mem_append_left _ List.mem_cons_self
    · obtain ⟨hlo,hup,hres⟩ := current_cnf_literal_numeric_entries_bounds base limit hl eqCandidate nfCandidate next residual hn entry he
      refine ⟨?_,hup,hres⟩
      have hm : cursor.1.counter.toNat≤next.1.counter.toNat := Int.toNat_le_toNat (by dsimp only [next];omega)
      omega
  · simp
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_numeric_entries_no_split (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hC : C.length≤limit) :
    cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate cursor C=[] := by
  rw [cnfLiteralNumericEntries,if_neg (by omega)]

end CryptoQUBO
