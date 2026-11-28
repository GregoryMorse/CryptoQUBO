module
public import CryptoQUBO.OlderCoveringSelection
public import CryptoQUBO.SignedGeneralClause
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Finset.Filter
public import Mathlib.Algebra.Order.Ring.Int
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Eq.(5) of the cited 2022 paper encodes the satisfied-literal count in binary.
def olderPriorBinaryCountSet (cap j : Nat) : Finset Nat :=
  (Finset.range (cap+1)).filter (fun c => Nat.testBit c j = true)

def olderPriorBinaryCountAssignment (cap h c : Nat) : Assignment h :=
  fun j => decide (c ∈ olderPriorBinaryCountSet cap j.val)

def olderPriorBinaryCountResidual {n h : Nat} (flags x : Assignment n)
    (s : Assignment h) : Int :=
  (population n (clauseLiteralAssignment flags x) : Int) -
    weightedSum h (binaryWeights h) s

theorem older_prior_binary_count_set_mem (cap j c : Nat) :
    c ∈ olderPriorBinaryCountSet cap j ↔ c ≤ cap ∧ Nat.testBit c j = true := by
  simp only [olderPriorBinaryCountSet,Finset.mem_filter,Finset.mem_range,Nat.lt_succ_iff]

theorem older_prior_binary_count_assignment_bits (cap h c : Nat) (hc : c ≤ cap) :
    olderPriorBinaryCountAssignment cap h c = coveringSourceBits h c := by
  funext j
  change decide (c ∈ olderPriorBinaryCountSet cap j.val) = Nat.testBit c j.val
  cases hb : Nat.testBit c j.val <;> simp [older_prior_binary_count_set_mem,hc,hb]

theorem older_prior_binary_count_exact (cap h c : Nat) (hc : c ≤ cap)
    (hcap : cap < 2^h) :
    binaryValue h (olderPriorBinaryCountAssignment cap h c) = c := by
  rw [older_prior_binary_count_assignment_bits cap h c hc]
  exact covering_binary_value_source_bits h c (by omega)

theorem older_prior_binary_count_unique (cap h c : Nat) (hc : c ≤ cap)
    (hcap : cap < 2^h) (s : Assignment h) :
    binaryValue h s = c ↔ s = olderPriorBinaryCountAssignment cap h c := by
  constructor
  · intro hs
    exact binaryValue_injective h s _
      (hs.trans (older_prior_binary_count_exact cap h c hc hcap).symm)
  · intro hs
    rw [hs]
    exact older_prior_binary_count_exact cap h c hc hcap

theorem older_prior_signed_binary_count_equation {n h : Nat}
    (flags x : Assignment n) (hn : n < 2^h) (s : Assignment h) :
    olderPriorBinaryCountResidual flags x s = 0 ↔
      s = olderPriorBinaryCountAssignment n h (population n (clauseLiteralAssignment flags x)) := by
  have hp := population_bound n (clauseLiteralAssignment flags x)
  have hz : olderPriorBinaryCountResidual flags x s = 0 ↔
      binaryValue h s = population n (clauseLiteralAssignment flags x) := by
    unfold olderPriorBinaryCountResidual
    rw [binary_weights_sum]
    omega
  exact hz.trans (older_prior_binary_count_unique n h _ hp hn s)

theorem older_prior_signed_binary_square_contract {n h : Nat}
    (flags x : Assignment n) (hn : n < 2^h) (s : Assignment h) :
    0 ≤ olderPriorBinaryCountResidual flags x s * olderPriorBinaryCountResidual flags x s ∧
    (olderPriorBinaryCountResidual flags x s * olderPriorBinaryCountResidual flags x s = 0 ↔
      s = olderPriorBinaryCountAssignment n h (population n (clauseLiteralAssignment flags x))) := by
  constructor
  · exact mul_self_nonneg _
  · rw [mul_eq_zero,or_self]
    exact older_prior_signed_binary_count_equation flags x hn s

theorem older_prior_binary_sets_are_not_single_intervals :
    (3 ∈ olderPriorBinaryCountSet 4 0 ∧ ¬(2^0 ≤ (3:Nat) ∧ 3 ≤ 2^(0+1))) ∧
    (2 ∉ olderPriorBinaryCountSet 4 0 ∧ (2^0 ≤ (2:Nat) ∧ 2 ≤ 2^(0+1))) := by
  simp only [older_prior_binary_count_set_mem]
  decide

theorem older_prior_binary_empty_count_sets (j : Nat) :
    olderPriorBinaryCountSet 0 j = ∅ := by
  apply Finset.ext
  intro c
  rw [older_prior_binary_count_set_mem]
  simp only [Finset.notMem_empty,iff_false]
  intro h
  have hc : c = 0 := by omega
  subst c
  have hh := h.2
  rw [Nat.zero_testBit] at hh
  cases hh

end CryptoQUBO
