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
def olderRequiredTable13Binary0Zeros : Finset (Fin 16) := {2, 4, 8, 10, 15}
def olderRequiredTable13Binary0False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 13)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable13Binary0Chunk0_check :
    olderRequiredTable13Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False) = true := by decide
theorem olderRequiredTable13Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False olderRequiredTable13Binary0Chunk0 olderRequiredTable13Binary0Chunk0_check
def olderRequiredTable13Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 13)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 2), (1, 4), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable13Binary0Chunk1_check :
    olderRequiredTable13Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False) = true := by decide
theorem olderRequiredTable13Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False olderRequiredTable13Binary0Chunk1 olderRequiredTable13Binary0Chunk1_check
def olderRequiredTable13Binary0Certificates : List TableSupportCertificate := olderRequiredTable13Binary0Chunk0 ++ (olderRequiredTable13Binary0Chunk1)
theorem olderRequiredTable13Binary0_all_checked : ∀ c ∈ olderRequiredTable13Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False := by
  intro c hc
  simp only [olderRequiredTable13Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary0Chunk0_checked c h0
  · exact olderRequiredTable13Binary0Chunk1_checked c h1
theorem olderRequiredTable13Binary0_support_list_exact :
    olderRequiredTable13Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary0Certificates required107Support8List 8
    olderRequiredTable13Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary0Zeros olderRequiredTable13Binary0False
    olderRequiredTable13Binary0Certificates 8 (by decide) olderRequiredTable13Binary0_all_checked olderRequiredTable13Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary1Zeros : Finset (Fin 16) := {3, 5, 9, 11, 14}
def olderRequiredTable13Binary1False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 7), (1, 12)], [(2, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable13Binary1Chunk0_check :
    olderRequiredTable13Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False) = true := by decide
theorem olderRequiredTable13Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False olderRequiredTable13Binary1Chunk0 olderRequiredTable13Binary1Chunk0_check
def olderRequiredTable13Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7), (1, 12)], [(2, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 12)], [(2, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 7), (1, 12)], [(2, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 12)], [(2, 3), (1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(2, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(2, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(-1, 3), (1, 5), (1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 6)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 6), (1, 13)], [(1, 3), (1, 5), (2, 9), (-1, 11), (1, 14)]⟩]
theorem olderRequiredTable13Binary1Chunk1_check :
    olderRequiredTable13Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False) = true := by decide
theorem olderRequiredTable13Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False olderRequiredTable13Binary1Chunk1 olderRequiredTable13Binary1Chunk1_check
def olderRequiredTable13Binary1Certificates : List TableSupportCertificate := olderRequiredTable13Binary1Chunk0 ++ (olderRequiredTable13Binary1Chunk1)
theorem olderRequiredTable13Binary1_all_checked : ∀ c ∈ olderRequiredTable13Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False := by
  intro c hc
  simp only [olderRequiredTable13Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary1Chunk0_checked c h0
  · exact olderRequiredTable13Binary1Chunk1_checked c h1
theorem olderRequiredTable13Binary1_support_list_exact :
    olderRequiredTable13Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary1Certificates required107Support8List 8
    olderRequiredTable13Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary1Zeros olderRequiredTable13Binary1False
    olderRequiredTable13Binary1Certificates 8 (by decide) olderRequiredTable13Binary1_all_checked olderRequiredTable13Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary2Zeros : Finset (Fin 16) := {2, 4, 9, 11, 14}
def olderRequiredTable13Binary2False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable13Binary2Chunk0_check :
    olderRequiredTable13Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False) = true := by decide
theorem olderRequiredTable13Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False olderRequiredTable13Binary2Chunk0 olderRequiredTable13Binary2Chunk0_check
def olderRequiredTable13Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 4), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable13Binary2Chunk1_check :
    olderRequiredTable13Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False) = true := by decide
theorem olderRequiredTable13Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False olderRequiredTable13Binary2Chunk1 olderRequiredTable13Binary2Chunk1_check
def olderRequiredTable13Binary2Certificates : List TableSupportCertificate := olderRequiredTable13Binary2Chunk0 ++ (olderRequiredTable13Binary2Chunk1)
theorem olderRequiredTable13Binary2_all_checked : ∀ c ∈ olderRequiredTable13Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False := by
  intro c hc
  simp only [olderRequiredTable13Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary2Chunk0_checked c h0
  · exact olderRequiredTable13Binary2Chunk1_checked c h1
theorem olderRequiredTable13Binary2_support_list_exact :
    olderRequiredTable13Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary2Certificates required107Support8List 8
    olderRequiredTable13Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary2Zeros olderRequiredTable13Binary2False
    olderRequiredTable13Binary2Certificates 8 (by decide) olderRequiredTable13Binary2_all_checked olderRequiredTable13Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary3Zeros : Finset (Fin 16) := {3, 5, 8, 10, 15}
def olderRequiredTable13Binary3False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩]
theorem olderRequiredTable13Binary3Chunk0_check :
    olderRequiredTable13Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False) = true := by decide
theorem olderRequiredTable13Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False olderRequiredTable13Binary3Chunk0 olderRequiredTable13Binary3Chunk0_check
def olderRequiredTable13Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 13)], [(1, 3), (1, 5), (1, 8), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable13Binary3Chunk1_check :
    olderRequiredTable13Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False) = true := by decide
theorem olderRequiredTable13Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False olderRequiredTable13Binary3Chunk1 olderRequiredTable13Binary3Chunk1_check
def olderRequiredTable13Binary3Certificates : List TableSupportCertificate := olderRequiredTable13Binary3Chunk0 ++ (olderRequiredTable13Binary3Chunk1)
theorem olderRequiredTable13Binary3_all_checked : ∀ c ∈ olderRequiredTable13Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False := by
  intro c hc
  simp only [olderRequiredTable13Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary3Chunk0_checked c h0
  · exact olderRequiredTable13Binary3Chunk1_checked c h1
theorem olderRequiredTable13Binary3_support_list_exact :
    olderRequiredTable13Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary3Certificates required107Support8List 8
    olderRequiredTable13Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary3Zeros olderRequiredTable13Binary3False
    olderRequiredTable13Binary3Certificates 8 (by decide) olderRequiredTable13Binary3_all_checked olderRequiredTable13Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary4Zeros : Finset (Fin 16) := {2, 5, 8, 10, 14}
def olderRequiredTable13Binary4False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 12)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 12)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable13Binary4Chunk0_check :
    olderRequiredTable13Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False) = true := by decide
theorem olderRequiredTable13Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False olderRequiredTable13Binary4Chunk0 olderRequiredTable13Binary4Chunk0_check
def olderRequiredTable13Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 12)], [(1, 2), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 5), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 2), (1, 8), (-1, 10), (1, 14)]⟩]
theorem olderRequiredTable13Binary4Chunk1_check :
    olderRequiredTable13Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False) = true := by decide
theorem olderRequiredTable13Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False olderRequiredTable13Binary4Chunk1 olderRequiredTable13Binary4Chunk1_check
def olderRequiredTable13Binary4Certificates : List TableSupportCertificate := olderRequiredTable13Binary4Chunk0 ++ (olderRequiredTable13Binary4Chunk1)
theorem olderRequiredTable13Binary4_all_checked : ∀ c ∈ olderRequiredTable13Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False := by
  intro c hc
  simp only [olderRequiredTable13Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary4Chunk0_checked c h0
  · exact olderRequiredTable13Binary4Chunk1_checked c h1
theorem olderRequiredTable13Binary4_support_list_exact :
    olderRequiredTable13Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary4Certificates required107Support8List 8
    olderRequiredTable13Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary4Zeros olderRequiredTable13Binary4False
    olderRequiredTable13Binary4Certificates 8 (by decide) olderRequiredTable13Binary4_all_checked olderRequiredTable13Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary5Zeros : Finset (Fin 16) := {3, 4, 9, 11, 15}
def olderRequiredTable13Binary5False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable13Binary5Chunk0_check :
    olderRequiredTable13Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False) = true := by decide
theorem olderRequiredTable13Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False olderRequiredTable13Binary5Chunk0 olderRequiredTable13Binary5Chunk0_check
def olderRequiredTable13Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 13)], [(1, 3), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 13)], [(1, 3), (1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 4), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable13Binary5Chunk1_check :
    olderRequiredTable13Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False) = true := by decide
theorem olderRequiredTable13Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False olderRequiredTable13Binary5Chunk1 olderRequiredTable13Binary5Chunk1_check
def olderRequiredTable13Binary5Certificates : List TableSupportCertificate := olderRequiredTable13Binary5Chunk0 ++ (olderRequiredTable13Binary5Chunk1)
theorem olderRequiredTable13Binary5_all_checked : ∀ c ∈ olderRequiredTable13Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False := by
  intro c hc
  simp only [olderRequiredTable13Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary5Chunk0_checked c h0
  · exact olderRequiredTable13Binary5Chunk1_checked c h1
theorem olderRequiredTable13Binary5_support_list_exact :
    olderRequiredTable13Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary5Certificates required107Support8List 8
    olderRequiredTable13Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary5Zeros olderRequiredTable13Binary5False
    olderRequiredTable13Binary5Certificates 8 (by decide) olderRequiredTable13Binary5_all_checked olderRequiredTable13Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary6Zeros : Finset (Fin 16) := {3, 4, 8, 10, 14}
def olderRequiredTable13Binary6False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 6), (1, 12)], [(1, 3), (1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 12)], [(1, 3), (1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 12)], [(1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable13Binary6Chunk0_check :
    olderRequiredTable13Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False) = true := by decide
theorem olderRequiredTable13Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False olderRequiredTable13Binary6Chunk0 olderRequiredTable13Binary6Chunk0_check
def olderRequiredTable13Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 10), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable13Binary6Chunk1_check :
    olderRequiredTable13Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False) = true := by decide
theorem olderRequiredTable13Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False olderRequiredTable13Binary6Chunk1 olderRequiredTable13Binary6Chunk1_check
def olderRequiredTable13Binary6Certificates : List TableSupportCertificate := olderRequiredTable13Binary6Chunk0 ++ (olderRequiredTable13Binary6Chunk1)
theorem olderRequiredTable13Binary6_all_checked : ∀ c ∈ olderRequiredTable13Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False := by
  intro c hc
  simp only [olderRequiredTable13Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary6Chunk0_checked c h0
  · exact olderRequiredTable13Binary6Chunk1_checked c h1
theorem olderRequiredTable13Binary6_support_list_exact :
    olderRequiredTable13Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary6Certificates required107Support8List 8
    olderRequiredTable13Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary6Zeros olderRequiredTable13Binary6False
    olderRequiredTable13Binary6Certificates 8 (by decide) olderRequiredTable13Binary6_all_checked olderRequiredTable13Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable13Binary7Zeros : Finset (Fin 16) := {2, 5, 9, 11, 15}
def olderRequiredTable13Binary7False : Finset (Fin 16) := {0, 1, 6, 7, 12, 13}
def olderRequiredTable13Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 7), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 13)], [(1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable13Binary7Chunk0_check :
    olderRequiredTable13Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False) = true := by decide
theorem olderRequiredTable13Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable13Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False olderRequiredTable13Binary7Chunk0 olderRequiredTable13Binary7Chunk0_check
def olderRequiredTable13Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 13)], [(1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 13)], [(1, 2), (1, 9), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable13Binary7Chunk1_check :
    olderRequiredTable13Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False) = true := by decide
theorem olderRequiredTable13Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable13Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False olderRequiredTable13Binary7Chunk1 olderRequiredTable13Binary7Chunk1_check
def olderRequiredTable13Binary7Certificates : List TableSupportCertificate := olderRequiredTable13Binary7Chunk0 ++ (olderRequiredTable13Binary7Chunk1)
theorem olderRequiredTable13Binary7_all_checked : ∀ c ∈ olderRequiredTable13Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False := by
  intro c hc
  simp only [olderRequiredTable13Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable13Binary7Chunk0_checked c h0
  · exact olderRequiredTable13Binary7Chunk1_checked c h1
theorem olderRequiredTable13Binary7_support_list_exact :
    olderRequiredTable13Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable13Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable13Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable13Binary7Certificates required107Support8List 8
    olderRequiredTable13Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable13Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable13Binary7Zeros olderRequiredTable13Binary7False
    olderRequiredTable13Binary7Certificates 8 (by decide) olderRequiredTable13Binary7_all_checked olderRequiredTable13Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable13Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable13Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable13_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable13Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable13Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable13Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  omega
theorem olderRequiredTable13Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary0_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable13Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable13Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 32 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable13Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable13Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable13Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he11 he12 he13 hz2 hz4 hz9 hz14
  omega
theorem olderRequiredTable13Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable13Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he13 hz2 hz4 hz9 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable13Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he11 he12 he13 hz3 hz5 hz8 hz10 hz15
  omega
theorem olderRequiredTable13Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable13Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz5 hz8 hz15
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable13Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he12 he13 hz2 hz5 hz8 hz10 hz14
  omega
theorem olderRequiredTable13Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable13Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he13 hz2 hz5 hz8 hz10 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable13Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he11 he12 he13 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable13Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable13Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz4 hz9 hz15
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable13Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 hz3 hz4 hz8 hz10 hz14
  omega
theorem olderRequiredTable13Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable13Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable13Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he12 hz3 hz4 hz8 hz10 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable13Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    exact hn 10
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable13Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable13Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable13Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable13Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable13Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz2 hz5 hz9 hz15
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable13Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
    )
  exact h
theorem olderRequiredTable13Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simp [olderRequiredTable13Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary0False] at hi
      · simp [olderRequiredTable13Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
    )
  exact h
theorem olderRequiredTable13Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simp [olderRequiredTable13Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary1False] at hi
      · simp [olderRequiredTable13Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
    )
  exact h
theorem olderRequiredTable13Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simp [olderRequiredTable13Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary2False] at hi
      · simp [olderRequiredTable13Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
    )
  exact h
theorem olderRequiredTable13Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simp [olderRequiredTable13Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary3False] at hi
      · simp [olderRequiredTable13Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
    )
  exact h
theorem olderRequiredTable13Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simp [olderRequiredTable13Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary4False] at hi
      · simp [olderRequiredTable13Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
    )
  exact h
theorem olderRequiredTable13Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simp [olderRequiredTable13Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary5False] at hi
      · simp [olderRequiredTable13Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
    )
  exact h
theorem olderRequiredTable13Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simp [olderRequiredTable13Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable13Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary6False] at hi
      · simp [olderRequiredTable13Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable13Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
    )
  exact h
theorem olderRequiredTable13Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable13Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simp [olderRequiredTable13Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false false false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc false true true true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable13Predicate henc true true false true (by decide)
      · simp [olderRequiredTable13Binary7False] at hi
      · simp [olderRequiredTable13Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable13_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable13Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable13Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable13_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate))
    (hw : ∀ a b c, olderRequiredTable13Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable13Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable13Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable13SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness true false false a b
def olderRequiredTable13SelectedLiteral (a b c s : Bool) : Int := (-1) * bit a + (2) * bit b + (-1) * bit c + (-1) * bit a * bit b + (1) * bit a * bit c + (3) * bit a * bit s + (-1) * bit b * bit c + (-3) * bit b * bit s + (3) * bit c * bit s + 1
def olderRequiredTable13SelectedTerms : List (QTerm 4) := [.linear (-1) 0, .linear (2) 1, .linear (-1) 2, .product (-1) 0 1, .product (1) 0 2, .product (3) 0 3, .product (-1) 1 2, .product (-3) 1 3, .product (3) 2 3, .constant 1]
def olderRequiredTable13SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable13SelectedTerms
theorem olderRequiredTable13Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable13SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable13SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable13Selected_literal_certificate : TernaryTableCertificate olderRequiredTable13SelectedLiteral olderRequiredTable13Predicate olderRequiredTable13SelectedWitness := by decide
theorem olderRequiredTable13Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable13SelectedLiteral olderRequiredTable13Predicate olderRequiredTable13SelectedWitness := by decide
theorem olderRequiredTable13Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable13SelectedQubo)
    (fun x => if olderRequiredTable13Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable13Selected_literal_correct olderRequiredTable13Selected_unit_cost_certificate
theorem olderRequiredTable13Selected_metrics : quboSupportSize olderRequiredTable13SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable13SelectedQubo = 3 ∧
    olderRequiredTable13SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable13SelectedQubo (tableNonconstantIndex i)) = 16 := by decide
theorem olderRequiredTable13_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable13Qubo (tableNonconstantIndex i)) = 19 := by decide
theorem olderRequiredTable13_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable13Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable13Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable13Literal olderRequiredTable13Predicate olderRequiredTable13Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable13Qubo) (fun x => if olderRequiredTable13Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable13Qubo = 9 ∧ quboCoefficientBound olderRequiredTable13Qubo = 3 ∧ olderRequiredTable13Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable13Qubo (tableNonconstantIndex i)) = 19 ∧
    ternaryMinimumOneAuxiliary 182 ∧
    (∀ a b c s, olderRequiredTable13SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable13SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable13SelectedLiteral olderRequiredTable13Predicate olderRequiredTable13SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable13SelectedQubo) (fun x => if olderRequiredTable13Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable13SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable13SelectedQubo = 3 ∧ olderRequiredTable13SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable13SelectedQubo (tableNonconstantIndex i)) = 16 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable13Predicate) →
      (∀ a b c, olderRequiredTable13Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable13Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable13SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable13SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable13SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable13_literal_correct, olderRequiredTable13_literal_certificate, olderRequiredTable13_realizes_unit_cost, olderRequiredTable13_coefficient_metrics.1,
    olderRequiredTable13_coefficient_metrics.2.1, olderRequiredTable13_coefficient_metrics.2.2, olderRequiredTable13_printed_L1, olderRequiredTable13_minimum_one_auxiliary,
    olderRequiredTable13Selected_literal_correct, olderRequiredTable13Selected_literal_certificate, olderRequiredTable13Selected_realizes_unit_cost,
    olderRequiredTable13Selected_metrics.1, olderRequiredTable13Selected_metrics.2.1, olderRequiredTable13Selected_metrics.2.2.1, olderRequiredTable13Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable13_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable13_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable13_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable13_coefficient_metrics.1, olderRequiredTable13Selected_metrics.1, olderRequiredTable13Selected_metrics.2.1, olderRequiredTable13Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
