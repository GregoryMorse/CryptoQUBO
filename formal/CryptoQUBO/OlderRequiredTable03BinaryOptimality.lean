module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
public import CryptoQUBO.OlderRequiredTable14BinaryOptimality
public import CryptoQUBO.OlderRequiredTable02BinaryOptimality
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable03Binary0Zeros : Finset (Fin 16) := {0, 4, 6, 10, 13}
def olderRequiredTable03Binary0False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 15)], [(-1, 4), (1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary0Chunk0_check :
    olderRequiredTable03Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False) = true := by decide
theorem olderRequiredTable03Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False olderRequiredTable03Binary0Chunk0 olderRequiredTable03Binary0Chunk0_check
def olderRequiredTable03Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 15)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary0Chunk1_check :
    olderRequiredTable03Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False) = true := by decide
theorem olderRequiredTable03Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False olderRequiredTable03Binary0Chunk1 olderRequiredTable03Binary0Chunk1_check
def olderRequiredTable03Binary0Certificates : List TableSupportCertificate := olderRequiredTable03Binary0Chunk0 ++ (olderRequiredTable03Binary0Chunk1)
theorem olderRequiredTable03Binary0_all_checked : ∀ c ∈ olderRequiredTable03Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False := by
  intro c hc
  simp only [olderRequiredTable03Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary0Chunk0_checked c h0
  · exact olderRequiredTable03Binary0Chunk1_checked c h1
theorem olderRequiredTable03Binary0_support_list_exact :
    olderRequiredTable03Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary0Certificates required107Support8List 8
    olderRequiredTable03Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary0Zeros olderRequiredTable03Binary0False
    olderRequiredTable03Binary0Certificates 8 (by decide) olderRequiredTable03Binary0_all_checked olderRequiredTable03Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary0_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary1Zeros : Finset (Fin 16) := {1, 5, 7, 11, 12}
def olderRequiredTable03Binary1False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 8), (1, 15)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 3), (1, 9), (1, 14)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 5), (-1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable03Binary1Chunk0_check :
    olderRequiredTable03Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False) = true := by decide
theorem olderRequiredTable03Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False olderRequiredTable03Binary1Chunk0 olderRequiredTable03Binary1Chunk0_check
def olderRequiredTable03Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(2, 3), (1, 9), (1, 14)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 3), (1, 9), (1, 14)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 9), (1, 14)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 1), (1, 5), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 9), (1, 14)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable03Binary1Chunk1_check :
    olderRequiredTable03Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False) = true := by decide
theorem olderRequiredTable03Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False olderRequiredTable03Binary1Chunk1 olderRequiredTable03Binary1Chunk1_check
def olderRequiredTable03Binary1Certificates : List TableSupportCertificate := olderRequiredTable03Binary1Chunk0 ++ (olderRequiredTable03Binary1Chunk1)
theorem olderRequiredTable03Binary1_all_checked : ∀ c ∈ olderRequiredTable03Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False := by
  intro c hc
  simp only [olderRequiredTable03Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary1Chunk0_checked c h0
  · exact olderRequiredTable03Binary1Chunk1_checked c h1
theorem olderRequiredTable03Binary1_support_list_exact :
    olderRequiredTable03Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary1Certificates required107Support8List 8
    olderRequiredTable03Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary1Zeros olderRequiredTable03Binary1False
    olderRequiredTable03Binary1Certificates 8 (by decide) olderRequiredTable03Binary1_all_checked olderRequiredTable03Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary1_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary2Zeros : Finset (Fin 16) := {0, 4, 6, 11, 12}
def olderRequiredTable03Binary2False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 9), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary2Chunk0_check :
    olderRequiredTable03Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False) = true := by decide
theorem olderRequiredTable03Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False olderRequiredTable03Binary2Chunk0 olderRequiredTable03Binary2Chunk0_check
def olderRequiredTable03Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 14)], [(-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary2Chunk1_check :
    olderRequiredTable03Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False) = true := by decide
theorem olderRequiredTable03Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False olderRequiredTable03Binary2Chunk1 olderRequiredTable03Binary2Chunk1_check
def olderRequiredTable03Binary2Certificates : List TableSupportCertificate := olderRequiredTable03Binary2Chunk0 ++ (olderRequiredTable03Binary2Chunk1)
theorem olderRequiredTable03Binary2_all_checked : ∀ c ∈ olderRequiredTable03Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False := by
  intro c hc
  simp only [olderRequiredTable03Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary2Chunk0_checked c h0
  · exact olderRequiredTable03Binary2Chunk1_checked c h1
theorem olderRequiredTable03Binary2_support_list_exact :
    olderRequiredTable03Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary2Certificates required107Support8List 8
    olderRequiredTable03Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary2Zeros olderRequiredTable03Binary2False
    olderRequiredTable03Binary2Certificates 8 (by decide) olderRequiredTable03Binary2_all_checked olderRequiredTable03Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary2_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary3Zeros : Finset (Fin 16) := {1, 5, 7, 10, 13}
def olderRequiredTable03Binary3False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 8), (1, 15)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 14)], [(1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable03Binary3Chunk0_check :
    olderRequiredTable03Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False) = true := by decide
theorem olderRequiredTable03Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False olderRequiredTable03Binary3Chunk0 olderRequiredTable03Binary3Chunk0_check
def olderRequiredTable03Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 14)], [(1, 1), (-1, 5), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(2, 1), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(2, 1), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 8), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 15)], [(-1, 5), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(2, 1), (-2, 5), (1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable03Binary3Chunk1_check :
    olderRequiredTable03Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False) = true := by decide
theorem olderRequiredTable03Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False olderRequiredTable03Binary3Chunk1 olderRequiredTable03Binary3Chunk1_check
def olderRequiredTable03Binary3Certificates : List TableSupportCertificate := olderRequiredTable03Binary3Chunk0 ++ (olderRequiredTable03Binary3Chunk1)
theorem olderRequiredTable03Binary3_all_checked : ∀ c ∈ olderRequiredTable03Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False := by
  intro c hc
  simp only [olderRequiredTable03Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary3Chunk0_checked c h0
  · exact olderRequiredTable03Binary3Chunk1_checked c h1
theorem olderRequiredTable03Binary3_support_list_exact :
    olderRequiredTable03Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary3Certificates required107Support8List 8
    olderRequiredTable03Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary3Zeros olderRequiredTable03Binary3False
    olderRequiredTable03Binary3Certificates 8 (by decide) olderRequiredTable03Binary3_all_checked olderRequiredTable03Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary3_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary4Zeros : Finset (Fin 16) := {0, 5, 7, 10, 12}
def olderRequiredTable03Binary4False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary4Chunk0_check :
    olderRequiredTable03Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False) = true := by decide
theorem olderRequiredTable03Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False olderRequiredTable03Binary4Chunk0 olderRequiredTable03Binary4Chunk0_check
def olderRequiredTable03Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 8), (1, 14)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 14)], [(-1, 5), (1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary4Chunk1_check :
    olderRequiredTable03Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False) = true := by decide
theorem olderRequiredTable03Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False olderRequiredTable03Binary4Chunk1 olderRequiredTable03Binary4Chunk1_check
def olderRequiredTable03Binary4Certificates : List TableSupportCertificate := olderRequiredTable03Binary4Chunk0 ++ (olderRequiredTable03Binary4Chunk1)
theorem olderRequiredTable03Binary4_all_checked : ∀ c ∈ olderRequiredTable03Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False := by
  intro c hc
  simp only [olderRequiredTable03Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary4Chunk0_checked c h0
  · exact olderRequiredTable03Binary4Chunk1_checked c h1
theorem olderRequiredTable03Binary4_support_list_exact :
    olderRequiredTable03Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary4Certificates required107Support8List 8
    olderRequiredTable03Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary4Zeros olderRequiredTable03Binary4False
    olderRequiredTable03Binary4Certificates 8 (by decide) olderRequiredTable03Binary4_all_checked olderRequiredTable03Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary4_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary5Zeros : Finset (Fin 16) := {1, 4, 6, 11, 13}
def olderRequiredTable03Binary5False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 5), (1, 9), (1, 15)], [(1, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 15)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩]
theorem olderRequiredTable03Binary5Chunk0_check :
    olderRequiredTable03Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False) = true := by decide
theorem olderRequiredTable03Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False olderRequiredTable03Binary5Chunk0 olderRequiredTable03Binary5Chunk0_check
def olderRequiredTable03Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 15)], [(-1, 1), (1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 5), (2, 9), (1, 14)], [(2, 1), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 1), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 9), (1, 15)], [(-1, 4), (1, 6), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 9), (1, 15)], [(1, 6), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable03Binary5Chunk1_check :
    olderRequiredTable03Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False) = true := by decide
theorem olderRequiredTable03Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False olderRequiredTable03Binary5Chunk1 olderRequiredTable03Binary5Chunk1_check
def olderRequiredTable03Binary5Certificates : List TableSupportCertificate := olderRequiredTable03Binary5Chunk0 ++ (olderRequiredTable03Binary5Chunk1)
theorem olderRequiredTable03Binary5_all_checked : ∀ c ∈ olderRequiredTable03Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False := by
  intro c hc
  simp only [olderRequiredTable03Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary5Chunk0_checked c h0
  · exact olderRequiredTable03Binary5Chunk1_checked c h1
theorem olderRequiredTable03Binary5_support_list_exact :
    olderRequiredTable03Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary5Certificates required107Support8List 8
    olderRequiredTable03Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary5Zeros olderRequiredTable03Binary5False
    olderRequiredTable03Binary5Certificates 8 (by decide) olderRequiredTable03Binary5_all_checked olderRequiredTable03Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary5_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary6Zeros : Finset (Fin 16) := {1, 4, 6, 10, 12}
def olderRequiredTable03Binary6False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 8), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 4), (1, 10), (-1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩]
theorem olderRequiredTable03Binary6Chunk0_check :
    olderRequiredTable03Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False) = true := by decide
theorem olderRequiredTable03Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False olderRequiredTable03Binary6Chunk0 olderRequiredTable03Binary6Chunk0_check
def olderRequiredTable03Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 8), (1, 14)], [(1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 4), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 8), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(-1, 4), (1, 6), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable03Binary6Chunk1_check :
    olderRequiredTable03Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False) = true := by decide
theorem olderRequiredTable03Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False olderRequiredTable03Binary6Chunk1 olderRequiredTable03Binary6Chunk1_check
def olderRequiredTable03Binary6Certificates : List TableSupportCertificate := olderRequiredTable03Binary6Chunk0 ++ (olderRequiredTable03Binary6Chunk1)
theorem olderRequiredTable03Binary6_all_checked : ∀ c ∈ olderRequiredTable03Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False := by
  intro c hc
  simp only [olderRequiredTable03Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary6Chunk0_checked c h0
  · exact olderRequiredTable03Binary6Chunk1_checked c h1
theorem olderRequiredTable03Binary6_support_list_exact :
    olderRequiredTable03Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary6Certificates required107Support8List 8
    olderRequiredTable03Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary6Zeros olderRequiredTable03Binary6False
    olderRequiredTable03Binary6Certificates 8 (by decide) olderRequiredTable03Binary6_all_checked olderRequiredTable03Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary6_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable03Binary7Zeros : Finset (Fin 16) := {0, 5, 7, 11, 13}
def olderRequiredTable03Binary7False : Finset (Fin 16) := {2, 3, 8, 9, 14, 15}
def olderRequiredTable03Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 5), (1, 11), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 9), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary7Chunk0_check :
    olderRequiredTable03Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False) = true := by decide
theorem olderRequiredTable03Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable03Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False olderRequiredTable03Binary7Chunk0 olderRequiredTable03Binary7Chunk0_check
def olderRequiredTable03Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 9), (1, 15)], [(1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 15)], [(-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 15)], [(-1, 5), (1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9), (1, 15)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable03Binary7Chunk1_check :
    olderRequiredTable03Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False) = true := by decide
theorem olderRequiredTable03Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable03Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False olderRequiredTable03Binary7Chunk1 olderRequiredTable03Binary7Chunk1_check
def olderRequiredTable03Binary7Certificates : List TableSupportCertificate := olderRequiredTable03Binary7Chunk0 ++ (olderRequiredTable03Binary7Chunk1)
theorem olderRequiredTable03Binary7_all_checked : ∀ c ∈ olderRequiredTable03Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False := by
  intro c hc
  simp only [olderRequiredTable03Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable03Binary7Chunk0_checked c h0
  · exact olderRequiredTable03Binary7Chunk1_checked c h1
theorem olderRequiredTable03Binary7_support_list_exact :
    olderRequiredTable03Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable03Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable03Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable03Binary7Certificates required107Support8List 8
    olderRequiredTable03Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable03Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable03Binary7Zeros olderRequiredTable03Binary7False
    olderRequiredTable03Binary7Certificates 8 (by decide) olderRequiredTable03Binary7_all_checked olderRequiredTable03Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable03Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable03Binary7_support_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable03_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable03Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable03Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable03Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he9 he14 he15 hz0 hz4 hz6 hz10 hz13
  omega
theorem olderRequiredTable03Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary0_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he15 hz0 hz4 hz6 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable03Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he8 he9 he14 he15 hz1 hz5 hz7 hz11 hz12
  omega
theorem olderRequiredTable03Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary1_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 2| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he9 he14 hz1 hz5 hz7 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable03Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he8 he9 he14 he15 hz0 hz4 hz6 hz11 hz12
  omega
theorem olderRequiredTable03Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he15 hz0 hz4 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable03Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 22 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he8 he9 he14 he15 hz1 hz5 hz7 hz10 hz13
  omega
theorem olderRequiredTable03Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he15 hz1 hz5 hz7 hz10 hz13
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable03Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he14 he15 hz0 hz7 hz10 hz12
  omega
theorem olderRequiredTable03Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary4_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he8 he15 hz0 hz7 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable03Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he9 he14 he15 hz1 hz4 hz6 hz11 hz13
  omega
theorem olderRequiredTable03Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 0| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable03Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 24 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he8 he9 he14 hz1 hz4 hz6 hz10 hz12
  omega
theorem olderRequiredTable03Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary6_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable03Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he8 he14 hz1 hz4 hz6 hz10 hz12
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable03Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    exact hn 4
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he9 he15 hz0 hz7 hz11 hz13
  omega
theorem olderRequiredTable03Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable03Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable03Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable03Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable03Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he8 he15 hz0 hz7 hz11 hz13
  have ha : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  omega
theorem olderRequiredTable03Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary0_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary0Zeros] at hi
      · simp [olderRequiredTable03Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simp [olderRequiredTable03Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary1_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
      · simp [olderRequiredTable03Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simp [olderRequiredTable03Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary2_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
      · simp [olderRequiredTable03Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simp [olderRequiredTable03Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary3_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary3Zeros] at hi
      · simp [olderRequiredTable03Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simp [olderRequiredTable03Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary4_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
      · simp [olderRequiredTable03Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simp [olderRequiredTable03Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary5_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary5Zeros] at hi
      · simp [olderRequiredTable03Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simp [olderRequiredTable03Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary6_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
      · simp [olderRequiredTable03Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simp [olderRequiredTable03Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable03Binary7_L1_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable03Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable03Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
    (by
      intro i
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (false, true, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, false, true) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, false) true
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) false
      · simpa [fixedTableAssignment, ternaryTableEnergy] using henc.nonnegative (true, true, true) true
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable03Binary7Zeros] at hi
      · simp [olderRequiredTable03Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc false false true true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true false false true (by decide)
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simp [olderRequiredTable03Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable03Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable03_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable03Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable03Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable03_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate))
    (hw : ∀ a b c, olderRequiredTable03Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable03Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable03Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable03SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness false true false a b
def olderRequiredTable03SelectedLiteral (a b c s : Bool) : Int := bit a + bit c + 3 * bit s - bit a * bit b + bit a * bit c - 3 * bit a * bit s - bit b * bit c + 3 * bit b * bit s - 3 * bit c * bit s
def olderRequiredTable03SelectedTerms : List (QTerm 4) := [.linear 1 0, .linear 1 2, .linear 3 3, .product (-1) 0 1, .product 1 0 2, .product (-3) 0 3, .product (-1) 1 2, .product 3 1 3, .product (-3) 2 3]
def olderRequiredTable03SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable03SelectedTerms
theorem olderRequiredTable03Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable03SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable03SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable03Selected_literal_certificate : TernaryTableCertificate olderRequiredTable03SelectedLiteral olderRequiredTable03Predicate olderRequiredTable03SelectedWitness := by decide
theorem olderRequiredTable03Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable03SelectedLiteral olderRequiredTable03Predicate olderRequiredTable03SelectedWitness := by decide
theorem olderRequiredTable03Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable03SelectedQubo)
    (fun x => if olderRequiredTable03Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable03Selected_literal_correct olderRequiredTable03Selected_unit_cost_certificate
theorem olderRequiredTable03Selected_metrics : quboSupportSize olderRequiredTable03SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable03SelectedQubo = 3 ∧
    olderRequiredTable03SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable03SelectedQubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable03_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable03Qubo (tableNonconstantIndex i)) = 19 := by decide
theorem olderRequiredTable03_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable03Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable03Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable03Literal olderRequiredTable03Predicate olderRequiredTable03Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable03Qubo) (fun x => if olderRequiredTable03Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable03Qubo = 9 ∧ quboCoefficientBound olderRequiredTable03Qubo = 3 ∧ olderRequiredTable03Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable03Qubo (tableNonconstantIndex i)) = 19 ∧
    ternaryMinimumOneAuxiliary 109 ∧
    (∀ a b c s, olderRequiredTable03SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable03SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable03SelectedLiteral olderRequiredTable03Predicate olderRequiredTable03SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable03SelectedQubo) (fun x => if olderRequiredTable03Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable03SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable03SelectedQubo = 3 ∧ olderRequiredTable03SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable03SelectedQubo (tableNonconstantIndex i)) = 17 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable03Predicate) →
      (∀ a b c, olderRequiredTable03Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable03Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable03SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable03SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable03SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable03_literal_correct, olderRequiredTable03_literal_certificate, olderRequiredTable03_realizes_unit_cost, olderRequiredTable03_coefficient_metrics.1,
    olderRequiredTable03_coefficient_metrics.2.1, olderRequiredTable03_coefficient_metrics.2.2, olderRequiredTable03_printed_L1, olderRequiredTable03_minimum_one_auxiliary,
    olderRequiredTable03Selected_literal_correct, olderRequiredTable03Selected_literal_certificate, olderRequiredTable03Selected_realizes_unit_cost,
    olderRequiredTable03Selected_metrics.1, olderRequiredTable03Selected_metrics.2.1, olderRequiredTable03Selected_metrics.2.2.1, olderRequiredTable03Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable03_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable03_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable03_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable03_coefficient_metrics.1, olderRequiredTable03Selected_metrics.1, olderRequiredTable03Selected_metrics.2.1, olderRequiredTable03Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
