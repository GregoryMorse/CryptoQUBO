module
public import CryptoQUBO.CurrentCnfNumericPhysicalDecode
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNumericSourceLiteralRun (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List Int) : (PesTaggedCallerState × PesNamedSparseState String) × (Nat → Option String) :=
  if limit<C.length then
    cnfNumericSourceLiteralRun base limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor (cnfNumericPhysicalRow vm C) limit eqCandidate nfCandidate)
      (cnfNumericEqualityMap base cursor vm eqCandidate)
      (C.drop (limit-1)++[(cnfNumericEqualityKey base cursor : Int)])
  else (cnfLiteralNfStep cursor (cnfNumericPhysicalRow vm C) nfCandidate,vm)
termination_by C.length
decreasing_by
  simp only [List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_numeric_split_bounds (base limit : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) (C : List Int)
    (hc : 0≤cursor.1.counter)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    let next := cnfLiteralSplitHead cursor (cnfNumericPhysicalRow vm C) limit eqCandidate nfCandidate
    0≤next.1.counter ∧ ∀ lit∈C.drop (limit-1)++[(cnfNumericEqualityKey base cursor : Int)],
      lit.natAbs≤base+next.1.counter.toNat := by
  intro next
  have hh := current_cnf_literal_head_counter_ge cursor (cnfNumericPhysicalRow vm C) limit eqCandidate nfCandidate
  change cursor.1.counter+1≤next.1.counter at hh
  refine ⟨by omega,?_⟩
  intro lit hm
  rcases List.mem_append.mp hm with old | fresh
  · have ho := hb lit (List.mem_of_mem_drop old)
    omega
  · have he : lit=(cnfNumericEqualityKey base cursor : Int) := by simpa using fresh
    subst lit
    simp only [Int.natAbs_natCast]
    unfold cnfNumericEqualityKey
    omega

theorem current_cnf_numeric_source_literal_refines (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List Int) (hc : 0≤cursor.1.counter)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericSourceLiteralRun base limit hl eqCandidate nfCandidate cursor vm C=
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor (cnfNumericPhysicalRow vm C),
       cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate cursor vm (cnfNumericPhysicalRow vm C)) := by
  rw [cnfNumericSourceLiteralRun,cnfLiteralExecute,current_cnf_literal_numeric_map_recursion]
  simp only [current_cnf_numeric_physical_length]
  split_ifs with hloop
  · obtain ⟨hcNext,hbNext⟩ := current_cnf_numeric_split_bounds base limit cursor vm eqCandidate nfCandidate C hc hb
    rw [current_cnf_numeric_source_literal_refines base limit hl eqCandidate nfCandidate _ _ _ hcNext hbNext]
    rw [current_cnf_numeric_split_residual_decode base limit cursor vm eqCandidate C hb]
    rfl
  · rfl
termination_by C.length
decreasing_by
  simp only [List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_numeric_split_lookup_reserved (base limit : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) (C : List Int)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat)
    (hi : ∀ lit∈C,lit≠0 ∧ ∃ name,vm lit.natAbs=some name ∧ name∈cursor.1.used) :
    let next := cnfLiteralSplitHead cursor (cnfNumericPhysicalRow vm C) limit eqCandidate nfCandidate
    let updated := cnfNumericEqualityMap base cursor vm eqCandidate
    ∀ lit∈C.drop (limit-1)++[(cnfNumericEqualityKey base cursor : Int)],
      lit≠0 ∧ ∃ name,updated lit.natAbs=some name ∧ name∈next.1.used := by
  intro next updated lit hm
  have hused : ∀ name∈cursor.1.used,name∈next.1.used := by
    intro name hn
    rw [current_cnf_literal_head_used]
    exact List.mem_append_left _ (List.mem_cons_of_mem _ hn)
  rcases List.mem_append.mp hm with old | fresh
  · have hC := List.mem_of_mem_drop old
    obtain ⟨hn,name,hvm,hu⟩ := hi lit hC
    refine ⟨hn,name,?_,hused name hu⟩
    exact (current_cnf_numeric_equality_map_frame base cursor vm eqCandidate lit.natAbs (hb lit hC)).trans hvm
  · have he : lit=(cnfNumericEqualityKey base cursor : Int) := by simpa using fresh
    subst lit
    refine ⟨?_,pesFreshName cursor.1.used (eqCandidate cursor.1.counter),?_,?_⟩
    · unfold cnfNumericEqualityKey;omega
    · simp [updated,cnfNumericEqualityMap]
    · rw [current_cnf_literal_head_used]
      exact List.mem_append_left _ List.mem_cons_self

end CryptoQUBO
