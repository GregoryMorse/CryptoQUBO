module
public import CryptoQUBO.RealAuxiliaryDegree
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators
open Finset

theorem real_boolean_degree_sign_even (n : Nat) (x : Assignment n) :
    realBooleanDegreeSign x=1 ↔ parity n x=false := by
  constructor
  · intro hs
    by_cases hp : parity n x=false
    · exact hp
    · have ht : parity n x=true := by
        cases h : parity n x <;> simp_all
      have hn : realBooleanDegreeSign x= -1 :=
        (real_boolean_degree_sign_xor x).mpr
          ((real_boolean_degree_xor_parity n x).mpr ht)
      have hne : (1 : ℝ)≠ -1 :=
        (ne_of_lt (lt_trans (neg_neg_of_pos (zero_lt_one : (0 : ℝ)<1)) zero_lt_one)).symm
      exact False.elim (hne (hs.symm.trans hn))
  · intro hp
    rcases real_boolean_degree_sign_values x with hs|hs
    · exact hs
    · have ht : parity n x=true :=
        (real_boolean_degree_xor_parity n x).mp
          ((real_boolean_degree_sign_xor x).mp hs)
      rw [hp] at ht
      cases ht

theorem real_boolean_degree_flip_false_parity {n : Nat} (i : Fin n) :
    parity n (realBooleanDegreeFlip i (fun _ : Fin n => false))=true := by
  apply (real_boolean_degree_xor_parity n _).mp
  apply (real_boolean_degree_sign_xor _).mp
  rw [real_boolean_degree_sign_flip,real_boolean_degree_sign_false]

theorem real_boolean_even_parity_polynomial_degree_lower_bound {n : Nat}
    (p : MvPolynomial (Fin n) ℝ) (i : Fin n)
    (hnonneg : ∀ x : Assignment n,0≤MvPolynomial.eval (realBoolVector x) p)
    (hpositive : 0<MvPolynomial.eval
      (realBoolVector (realBooleanDegreeFlip i (fun _ : Fin n => false))) p)
    (hvanish : ∀ x : Assignment n,
      realBooleanDegreeSign x=1 → MvPolynomial.eval (realBoolVector x) p=0) :
    n≤p.totalDegree := by
  classical
  have hweighted : ∀ x ∈ (Finset.univ : Finset (Assignment n)),
      0≤(-realBooleanDegreeSign x)*MvPolynomial.eval (realBoolVector x) p := by
    intro x _
    rcases real_boolean_degree_sign_values x with hs|hs
    · rw [hvanish x hs,mul_zero]
    · rw [hs,neg_neg,one_mul]
      exact hnonneg x
  have hpositive_sum :
      0<∑ x : Assignment n,(-realBooleanDegreeSign x)*MvPolynomial.eval (realBoolVector x) p := by
    apply (Finset.sum_pos_iff_of_nonneg hweighted).mpr
    refine ⟨realBooleanDegreeFlip i (fun _ : Fin n => false),Finset.mem_univ _,?_⟩
    simpa only [real_boolean_degree_sign_flip,real_boolean_degree_sign_false,
      neg_neg,one_mul] using hpositive
  have heq :
      (∑ x : Assignment n,(-realBooleanDegreeSign x)*MvPolynomial.eval (realBoolVector x) p)=
      -realBooleanAlternating p := by
    simp only [realBooleanAlternating,neg_mul,Finset.sum_neg_distrib]
  by_contra h
  have hd : p.totalDegree<n := Nat.lt_of_not_ge h
  rw [heq,real_boolean_polynomial_alternating_zero p hd,neg_zero] at hpositive_sum
  exact (lt_irrefl (0 : ℝ)) hpositive_sum

theorem real_even_XOR_arbitrary_real_auxiliary_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hnonneg : ∀ (x : Assignment n) (a : Assignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      parity n x=false) :
    n≤2^(m+1) := by
  classical
  by_cases hn : n=0
  · subst n
    exact Nat.zero_le _
  let i : Fin n := ⟨0,Nat.pos_of_ne_zero hn⟩
  have hpositive :
      0<MvPolynomial.eval
        (realBoolVector (realBooleanDegreeFlip i (fun _ : Fin n => false)))
        (realAuxiliaryProduct c Q) := by
    apply real_auxiliary_product_positive
    intro a
    have hne :
        c+realBoolMatrixEnergy Q
          (realBooleanDegreeJoin (realBooleanDegreeFlip i (fun _ : Fin n => false)) a)≠0 := by
      intro ha
      have hf:=(hencoding _).mp ⟨a,ha⟩
      rw [real_boolean_degree_flip_false_parity] at hf
      cases hf
    exact lt_of_le_of_ne (hnonneg _ a) (Ne.symm hne)
  have hvanish : ∀ x : Assignment n,realBooleanDegreeSign x=1 →
      MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=0 := by
    intro x hx
    rw [real_auxiliary_product_eval]
    obtain ⟨a,ha⟩:=(hencoding x).mpr ((real_boolean_degree_sign_even n x).mp hx)
    exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_even_parity_polynomial_degree_lower_bound _ i
    (fun x => real_auxiliary_product_nonnegative c Q x (hnonneg x))
    hpositive hvanish).trans (real_auxiliary_product_degree c Q)

theorem real_even_XOR_arbitrary_real_auxiliary_log_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hnonneg : ∀ (x : Assignment n) (a : Assignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      parity n x=false) :
    (n-1).log2≤m := by
  apply real_auxiliary_log_lower_of_degree_capacity
  exact real_even_XOR_arbitrary_real_auxiliary_lower_bound c Q hnonneg hencoding

theorem real_XOR_phase_arbitrary_real_auxiliary_log_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (phase : Bool)
    (hnonneg : ∀ (x : Assignment n) (a : Assignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      parity n x=phase) :
    (n-1).log2≤m := by
  cases phase
  · exact real_even_XOR_arbitrary_real_auxiliary_log_lower_bound c Q hnonneg hencoding
  · exact real_XOR_arbitrary_real_auxiliary_log_lower_bound c Q hnonneg hencoding

theorem real_XOR_strong_equivalence_even_parity (n : Nat) (x : Assignment (n+1)) :
    parity (n+1) x=false ↔ x 0=parity n (fun i => x i.succ) := by
  simp only [parity]
  cases hr : x 0 <;> cases ht : parity n (fun i => x i.succ) <;> decide

theorem real_XOR_strong_equivalence_real_auxiliary_log_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+1+m) → Fin (n+1+m) → ℝ)
    (hnonneg : ∀ (x : Assignment (n+1)) (a : Assignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : Assignment (n+1),
      (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      x 0=parity n (fun i => x i.succ)) :
    n.log2≤m := by
  have h :
      ((n+1)-1).log2≤m := by
    apply real_even_XOR_arbitrary_real_auxiliary_log_lower_bound c Q hnonneg
    intro x
    exact (hencoding x).trans (real_XOR_strong_equivalence_even_parity n x).symm
  simpa using h

end CryptoQUBO
