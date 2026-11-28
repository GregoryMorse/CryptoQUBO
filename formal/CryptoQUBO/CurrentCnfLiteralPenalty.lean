module
public import CryptoQUBO.CurrentCnfBinaryLoopEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfLiteralNfPenalty (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) : Int :=
  cnfNfNamedPenalty cursor.1.used (nfCandidate C.length cursor.1.counter)
    (fun i => (C[i]).1) (fun i => (C[i]).2) x

def cnfLiteralHeadPenalty (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) : Int :=
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  cnfBinaryPenalty eqname (C.take (limit-1)) x+
    cnfLiteralNfPenalty (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter),cursor.2)
      ((true,eqname)::C.take (limit-1)) nfCandidate x

-- The sum follows the same concrete allocations as the executable sparse loop.
def cnfLiteralPenalty (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) : Int :=
  if limit<C.length then
    cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x+
      cnfLiteralPenalty limit hl eqCandidate nfCandidate
        (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
        (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate) x
  else cnfLiteralNfPenalty cursor C nfCandidate x
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_nf_penalty_nonnegative
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) (hn : 2≤C.length) : 0≤cnfLiteralNfPenalty cursor C nfCandidate x :=
  current_cnf_nf_penalty_nonnegative hn _ _ _ _ _

theorem current_cnf_literal_nf_penalty_sound
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) (hn : 2≤C.length) (hz : cnfLiteralNfPenalty cursor C nfCandidate x=0) :
    CnfSourceClause C x := by
  have hs := current_cnf_nf_penalty_zero_clause hn cursor.1.used (nfCandidate C.length cursor.1.counter)
    (fun i => (C[i]).1) (fun i => (C[i]).2) x hz
  change CnfSourceClause (List.ofFn C.get) x at hs
  simpa only [List.ofFn_get] using hs

theorem current_cnf_literal_head_penalty_nonnegative
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (hl : 3≤limit) (hloop : limit<C.length) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) : 0≤cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x := by
  apply add_nonneg (current_cnf_binary_penalty_nonnegative _ _ _)
  apply current_cnf_literal_nf_penalty_nonnegative
  simp only [List.length_cons,List.length_take]
  omega

theorem current_cnf_literal_penalty_nonnegative (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) (hn : 2≤C.length) : 0≤cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x := by
  rw [cnfLiteralPenalty]
  split_ifs with hloop
  · apply add_nonneg (current_cnf_literal_head_penalty_nonnegative cursor C limit hl hloop eqCandidate nfCandidate x)
    apply current_cnf_literal_penalty_nonnegative
    simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
    omega
  · exact current_cnf_literal_nf_penalty_nonnegative cursor C nfCandidate x hn
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_head_penalty_sound
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (hl : 3≤limit) (hloop : limit<C.length) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) (hz : cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x=0) :
    ∀ row∈cnfSourceSplitRows (C.take (limit-1)) (pesFreshName cursor.1.used (eqCandidate cursor.1.counter)),
      CnfSourceClause row x := by
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  have hb := current_cnf_binary_penalty_nonnegative eqname (C.take (limit-1)) x
  have hn : 2≤((true,eqname)::C.take (limit-1)).length := by
    simp only [List.length_cons,List.length_take];omega
  have hf := current_cnf_literal_nf_penalty_nonnegative
    (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter),cursor.2)
    ((true,eqname)::C.take (limit-1)) nfCandidate x hn
  change cnfBinaryPenalty eqname (C.take (limit-1)) x+
    cnfLiteralNfPenalty (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter),cursor.2)
      ((true,eqname)::C.take (limit-1)) nfCandidate x=0 at hz
  have hbinary : cnfBinaryPenalty eqname (C.take (limit-1)) x=0 := by omega
  have hnf : cnfLiteralNfPenalty
      (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter),cursor.2)
      ((true,eqname)::C.take (limit-1)) nfCandidate x=0 := by omega
  intro row hr
  rcases List.mem_append.mp hr with binary | nf
  · obtain ⟨p,hp,rfl⟩ := List.mem_map.mp binary
    exact (current_cnf_binary_penalty_zero eqname _ x).mp hbinary p hp
  · have he : row=(true,eqname)::C.take (limit-1) := by simpa using nf
    rw [he]
    exact current_cnf_literal_nf_penalty_sound _ _ _ _ hn hnf

theorem current_cnf_literal_penalty_sound (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) (hn : 2≤C.length)
    (hz : cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x=0) : CnfSourceClause C x := by
  rw [cnfLiteralPenalty] at hz
  split_ifs at hz with hloop
  · have hn' : 2≤(cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate).length := by
      simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton];omega
    have hh := current_cnf_literal_head_penalty_nonnegative cursor C limit hl hloop eqCandidate nfCandidate x
    have ht := current_cnf_literal_penalty_nonnegative limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate) x hn'
    have hhz : cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x=0 := by omega
    have htz : cnfLiteralPenalty limit hl eqCandidate nfCandidate
        (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
        (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate) x=0 := by omega
    have he := (current_cnf_source_split_rows _ _ x).mp
      (current_cnf_literal_head_penalty_sound cursor C limit hl hloop eqCandidate nfCandidate x hhz)
    have hs := current_cnf_literal_penalty_sound limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate) x hn' htz
    have hr := (current_cnf_source_split_residual (C.take (limit-1)) (C.drop (limit-1)) _ x he).mp hs
    simpa only [List.take_append_drop] using hr
  · exact current_cnf_literal_nf_penalty_sound cursor C nfCandidate x hn hz
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

end CryptoQUBO
