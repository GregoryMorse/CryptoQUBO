module
public import CryptoQUBO.RealIntegerQubo
public import CryptoQUBO.PaperInverse34MetricCorrespondence
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Linarith
@[expose] public section
set_option autoImplicit false
noncomputable section
namespace CryptoQUBO

/-- The real symmetric Q matrix; the polynomial's constant remains separate. -/
def paperSymmetricRealMatrix {n : Nat} (q : Quadratic n)
    (i j : Fin n) : ℝ :=
  (1/2 : ℝ)*(realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)

/-- Twice an entry avoids rounding odd off-diagonal polynomial coefficients. -/
def paperTwiceSymmetricEntry {n : Nat} (q : Quadratic n) (i j : Fin n) : Int :=
  if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i

theorem paper_symmetric_real_matrix_energy {n : Nat} (q : Quadratic n)
    (x : Assignment n) :
    realIntegerQuadraticEnergy q x=(q.constant : ℝ)+
      realBoolMatrixEnergy (paperSymmetricRealMatrix q) x :=
  real_integer_quadratic_symmetric_matrix_energy q x

theorem paper_symmetric_real_matrix_symmetric {n : Nat} (q : Quadratic n)
    (i j : Fin n) : paperSymmetricRealMatrix q i j=paperSymmetricRealMatrix q j i := by
  unfold paperSymmetricRealMatrix
  rw [add_comm (realIntegerQuadraticMatrix q i j)]

theorem paper_symmetric_real_matrix_twice {n : Nat} (q : Quadratic n)
    (i j : Fin n) :
    2*paperSymmetricRealMatrix q i j=(paperTwiceSymmetricEntry q i j : ℝ) := by
  by_cases hij : i=j
  · subst j
    simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,realIntegerQuadraticMatrix]
    ring
  · have hji : j≠i := Ne.symm hij
    by_cases hlt : i<j
    · have hval : i.val<j.val := hlt
      have hn : ¬j<i := not_lt_of_ge (le_of_lt hlt)
      simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,
        realIntegerQuadraticMatrix,hij,hji,hlt,hn,hval]
    · have hgt : j<i := lt_of_le_of_ne (le_of_not_gt hlt) hji
      have hval : ¬i.val<j.val := hlt
      simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,
        realIntegerQuadraticMatrix,hij,hji,hlt,hgt,hval]

/-- A single algorithm-independent conversion of doubled integral bounds. -/
theorem paper_symmetric_real_matrix_bound {n : Nat} (q : Quadratic n) (M : Nat)
    (h : ∀ i j, (paperTwiceSymmetricEntry q i j).natAbs≤2*M) :
    ∀ i j, |paperSymmetricRealMatrix q i j|≤(M : ℝ) := by
  intro i j
  have hi : |paperTwiceSymmetricEntry q i j|≤((2*M : Nat) : Int) := by
    simpa only [Int.natCast_natAbs] using (Int.ofNat_le.mpr (h i j))
  have hr : |(paperTwiceSymmetricEntry q i j : ℝ)|≤2*(M : ℝ) := by
    exact_mod_cast hi
  rw [← paper_symmetric_real_matrix_twice,abs_mul] at hr
  norm_num only [abs_of_pos (show (0 : ℝ)<2 by norm_num)] at hr
  linarith

theorem paper_symmetric_real_matrix_attained {n : Nat} (q : Quadratic n) (M : Nat)
    (h : ∃ i, 2*q.linear i=2*(M : Int)) :
    ∃ i, paperSymmetricRealMatrix q i i=(M : ℝ) := by
  obtain ⟨i,hi⟩ := h
  refine ⟨i,?_⟩
  have ht := paper_symmetric_real_matrix_twice q i i
  simp only [paperTwiceSymmetricEntry,ite_true] at ht
  rw [hi] at ht
  push_cast at ht
  linarith

/-- The full selected cipher's actual undoubled symmetric maximum, all key sizes. -/
theorem paper_inverse34_cipher_real_symmetric_maximum (size : AesKeySize) :
    (∀ i j, |paperSymmetricRealMatrix (paperInverse34CipherQubo size) i j|≤234808) ∧
    (∃ i, paperSymmetricRealMatrix (paperInverse34CipherQubo size) i i=234808) := by
  obtain ⟨_,_,hb,ha⟩ := paper_inverse34_cipher_merged_metrics size
  exact ⟨paper_symmetric_real_matrix_bound _ 234808 hb,
    paper_symmetric_real_matrix_attained _ 234808 ha⟩

/-- The same conversion for the direct byte generator, with its named witness. -/
theorem paper_inverse34_program_real_symmetric_maximum :
    (∀ i j, |paperSymmetricRealMatrix paperInverse34ProgramQubo i j|≤234808) ∧
    paperSymmetricRealMatrix paperInverse34ProgramQubo 91 91=234808 := by
  obtain ⟨hb,ha⟩ := paper_inverse34_program_symmetric_maximum
  refine ⟨paper_symmetric_real_matrix_bound _ 234808 hb,?_⟩
  have ht := paper_symmetric_real_matrix_twice paperInverse34ProgramQubo 91 91
  simp only [paperTwiceSymmetricEntry,ite_true] at ht
  rw [ha] at ht
  norm_num at ht ⊢
  linarith

end CryptoQUBO
