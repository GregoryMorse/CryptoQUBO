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
def olderRequiredTable17Binary0Zeros : Finset (Fin 16) := {2, 4, 8, 13, 15}
def olderRequiredTable17Binary0False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 6), (1, 7), (1, 10), (1, 11)], [(2, 2), (1, 4), (1, 8), (-1, 13), (2, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable17Binary0Chunk0_check :
    olderRequiredTable17Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False) = true := by decide
theorem olderRequiredTable17Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False olderRequiredTable17Binary0Chunk0 olderRequiredTable17Binary0Chunk0_check
def olderRequiredTable17Binary0Chunk1 : List TableSupportCertificate := [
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
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable17Binary0Chunk1_check :
    olderRequiredTable17Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False) = true := by decide
theorem olderRequiredTable17Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False olderRequiredTable17Binary0Chunk1 olderRequiredTable17Binary0Chunk1_check
def olderRequiredTable17Binary0Certificates : List TableSupportCertificate := olderRequiredTable17Binary0Chunk0 ++ (olderRequiredTable17Binary0Chunk1)
theorem olderRequiredTable17Binary0_all_checked : ∀ c ∈ olderRequiredTable17Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False := by
  intro c hc
  simp only [olderRequiredTable17Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary0Chunk0_checked c h0
  · exact olderRequiredTable17Binary0Chunk1_checked c h1
theorem olderRequiredTable17Binary0_support_list_exact :
    olderRequiredTable17Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary0Certificates required107Support8List 8
    olderRequiredTable17Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary0Zeros olderRequiredTable17Binary0False
    olderRequiredTable17Binary0Certificates 8 (by decide) olderRequiredTable17Binary0_all_checked olderRequiredTable17Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary1Zeros : Finset (Fin 16) := {3, 5, 9, 12, 14}
def olderRequiredTable17Binary1False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 6), (1, 7), (1, 10), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (2, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable17Binary1Chunk0_check :
    olderRequiredTable17Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False) = true := by decide
theorem olderRequiredTable17Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False olderRequiredTable17Binary1Chunk0 olderRequiredTable17Binary1Chunk0_check
def olderRequiredTable17Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (2, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 11)], [(2, 3), (1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable17Binary1Chunk1_check :
    olderRequiredTable17Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False) = true := by decide
theorem olderRequiredTable17Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False olderRequiredTable17Binary1Chunk1 olderRequiredTable17Binary1Chunk1_check
def olderRequiredTable17Binary1Certificates : List TableSupportCertificate := olderRequiredTable17Binary1Chunk0 ++ (olderRequiredTable17Binary1Chunk1)
theorem olderRequiredTable17Binary1_all_checked : ∀ c ∈ olderRequiredTable17Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False := by
  intro c hc
  simp only [olderRequiredTable17Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary1Chunk0_checked c h0
  · exact olderRequiredTable17Binary1Chunk1_checked c h1
theorem olderRequiredTable17Binary1_support_list_exact :
    olderRequiredTable17Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary1Certificates required107Support8List 8
    olderRequiredTable17Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary1Zeros olderRequiredTable17Binary1False
    olderRequiredTable17Binary1Certificates 8 (by decide) olderRequiredTable17Binary1_all_checked olderRequiredTable17Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary2Zeros : Finset (Fin 16) := {2, 4, 9, 12, 14}
def olderRequiredTable17Binary2False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable17Binary2Chunk0_check :
    olderRequiredTable17Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False) = true := by decide
theorem olderRequiredTable17Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False olderRequiredTable17Binary2Chunk0 olderRequiredTable17Binary2Chunk0_check
def olderRequiredTable17Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable17Binary2Chunk1_check :
    olderRequiredTable17Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False) = true := by decide
theorem olderRequiredTable17Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False olderRequiredTable17Binary2Chunk1 olderRequiredTable17Binary2Chunk1_check
def olderRequiredTable17Binary2Certificates : List TableSupportCertificate := olderRequiredTable17Binary2Chunk0 ++ (olderRequiredTable17Binary2Chunk1)
theorem olderRequiredTable17Binary2_all_checked : ∀ c ∈ olderRequiredTable17Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False := by
  intro c hc
  simp only [olderRequiredTable17Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary2Chunk0_checked c h0
  · exact olderRequiredTable17Binary2Chunk1_checked c h1
theorem olderRequiredTable17Binary2_support_list_exact :
    olderRequiredTable17Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary2Certificates required107Support8List 8
    olderRequiredTable17Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary2Zeros olderRequiredTable17Binary2False
    olderRequiredTable17Binary2Certificates 8 (by decide) olderRequiredTable17Binary2_all_checked olderRequiredTable17Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary3Zeros : Finset (Fin 16) := {3, 5, 8, 13, 15}
def olderRequiredTable17Binary3False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩]
theorem olderRequiredTable17Binary3Chunk0_check :
    olderRequiredTable17Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False) = true := by decide
theorem olderRequiredTable17Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False olderRequiredTable17Binary3Chunk0 olderRequiredTable17Binary3Chunk0_check
def olderRequiredTable17Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable17Binary3Chunk1_check :
    olderRequiredTable17Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False) = true := by decide
theorem olderRequiredTable17Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False olderRequiredTable17Binary3Chunk1 olderRequiredTable17Binary3Chunk1_check
def olderRequiredTable17Binary3Certificates : List TableSupportCertificate := olderRequiredTable17Binary3Chunk0 ++ (olderRequiredTable17Binary3Chunk1)
theorem olderRequiredTable17Binary3_all_checked : ∀ c ∈ olderRequiredTable17Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False := by
  intro c hc
  simp only [olderRequiredTable17Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary3Chunk0_checked c h0
  · exact olderRequiredTable17Binary3Chunk1_checked c h1
theorem olderRequiredTable17Binary3_support_list_exact :
    olderRequiredTable17Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary3Certificates required107Support8List 8
    olderRequiredTable17Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary3Zeros olderRequiredTable17Binary3False
    olderRequiredTable17Binary3Certificates 8 (by decide) olderRequiredTable17Binary3_all_checked olderRequiredTable17Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary4Zeros : Finset (Fin 16) := {2, 5, 8, 12, 14}
def olderRequiredTable17Binary4False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable17Binary4Chunk0_check :
    olderRequiredTable17Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False) = true := by decide
theorem olderRequiredTable17Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False olderRequiredTable17Binary4Chunk0 olderRequiredTable17Binary4Chunk0_check
def olderRequiredTable17Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable17Binary4Chunk1_check :
    olderRequiredTable17Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False) = true := by decide
theorem olderRequiredTable17Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False olderRequiredTable17Binary4Chunk1 olderRequiredTable17Binary4Chunk1_check
def olderRequiredTable17Binary4Certificates : List TableSupportCertificate := olderRequiredTable17Binary4Chunk0 ++ (olderRequiredTable17Binary4Chunk1)
theorem olderRequiredTable17Binary4_all_checked : ∀ c ∈ olderRequiredTable17Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False := by
  intro c hc
  simp only [olderRequiredTable17Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary4Chunk0_checked c h0
  · exact olderRequiredTable17Binary4Chunk1_checked c h1
theorem olderRequiredTable17Binary4_support_list_exact :
    olderRequiredTable17Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary4Certificates required107Support8List 8
    olderRequiredTable17Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary4Zeros olderRequiredTable17Binary4False
    olderRequiredTable17Binary4Certificates 8 (by decide) olderRequiredTable17Binary4_all_checked olderRequiredTable17Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary5Zeros : Finset (Fin 16) := {3, 4, 9, 13, 15}
def olderRequiredTable17Binary5False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable17Binary5Chunk0_check :
    olderRequiredTable17Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False) = true := by decide
theorem olderRequiredTable17Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False olderRequiredTable17Binary5Chunk0 olderRequiredTable17Binary5Chunk0_check
def olderRequiredTable17Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable17Binary5Chunk1_check :
    olderRequiredTable17Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False) = true := by decide
theorem olderRequiredTable17Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False olderRequiredTable17Binary5Chunk1 olderRequiredTable17Binary5Chunk1_check
def olderRequiredTable17Binary5Certificates : List TableSupportCertificate := olderRequiredTable17Binary5Chunk0 ++ (olderRequiredTable17Binary5Chunk1)
theorem olderRequiredTable17Binary5_all_checked : ∀ c ∈ olderRequiredTable17Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False := by
  intro c hc
  simp only [olderRequiredTable17Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary5Chunk0_checked c h0
  · exact olderRequiredTable17Binary5Chunk1_checked c h1
theorem olderRequiredTable17Binary5_support_list_exact :
    olderRequiredTable17Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary5Certificates required107Support8List 8
    olderRequiredTable17Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary5Zeros olderRequiredTable17Binary5False
    olderRequiredTable17Binary5Certificates 8 (by decide) olderRequiredTable17Binary5_all_checked olderRequiredTable17Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary6Zeros : Finset (Fin 16) := {3, 4, 8, 12, 14}
def olderRequiredTable17Binary6False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable17Binary6Chunk0_check :
    olderRequiredTable17Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False) = true := by decide
theorem olderRequiredTable17Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False olderRequiredTable17Binary6Chunk0 olderRequiredTable17Binary6Chunk0_check
def olderRequiredTable17Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable17Binary6Chunk1_check :
    olderRequiredTable17Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False) = true := by decide
theorem olderRequiredTable17Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False olderRequiredTable17Binary6Chunk1 olderRequiredTable17Binary6Chunk1_check
def olderRequiredTable17Binary6Certificates : List TableSupportCertificate := olderRequiredTable17Binary6Chunk0 ++ (olderRequiredTable17Binary6Chunk1)
theorem olderRequiredTable17Binary6_all_checked : ∀ c ∈ olderRequiredTable17Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False := by
  intro c hc
  simp only [olderRequiredTable17Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary6Chunk0_checked c h0
  · exact olderRequiredTable17Binary6Chunk1_checked c h1
theorem olderRequiredTable17Binary6_support_list_exact :
    olderRequiredTable17Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary6Certificates required107Support8List 8
    olderRequiredTable17Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary6Zeros olderRequiredTable17Binary6False
    olderRequiredTable17Binary6Certificates 8 (by decide) olderRequiredTable17Binary6_all_checked olderRequiredTable17Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable17Binary7Zeros : Finset (Fin 16) := {2, 5, 9, 13, 15}
def olderRequiredTable17Binary7False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11}
def olderRequiredTable17Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable17Binary7Chunk0_check :
    olderRequiredTable17Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False) = true := by decide
theorem olderRequiredTable17Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable17Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False olderRequiredTable17Binary7Chunk0 olderRequiredTable17Binary7Chunk0_check
def olderRequiredTable17Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable17Binary7Chunk1_check :
    olderRequiredTable17Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False) = true := by decide
theorem olderRequiredTable17Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable17Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False olderRequiredTable17Binary7Chunk1 olderRequiredTable17Binary7Chunk1_check
def olderRequiredTable17Binary7Certificates : List TableSupportCertificate := olderRequiredTable17Binary7Chunk0 ++ (olderRequiredTable17Binary7Chunk1)
theorem olderRequiredTable17Binary7_all_checked : ∀ c ∈ olderRequiredTable17Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False := by
  intro c hc
  simp only [olderRequiredTable17Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable17Binary7Chunk0_checked c h0
  · exact olderRequiredTable17Binary7Chunk1_checked c h1
theorem olderRequiredTable17Binary7_support_list_exact :
    olderRequiredTable17Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable17Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable17Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable17Binary7Certificates required107Support8List 8
    olderRequiredTable17Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable17Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable17Binary7Zeros olderRequiredTable17Binary7False
    olderRequiredTable17Binary7Certificates 8 (by decide) olderRequiredTable17Binary7_all_checked olderRequiredTable17Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable17Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable17Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable17_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable17Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable17Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable17Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  omega
theorem olderRequiredTable17Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable17Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable17Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable17Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he11 he13 hz2 hz4 hz9 hz12 hz14
  omega
theorem olderRequiredTable17Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 hz2 hz4 hz9 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable17Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he10 he11 he12 he13 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable17Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz5 hz8 hz15
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable17Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he13 hz2 hz5 hz8 hz12 hz14
  omega
theorem olderRequiredTable17Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 hz2 hz5 hz8 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable17Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he11 he12 he13 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable17Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz4 hz9 hz15
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable17Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 hz3 hz4 hz8 hz12 hz14
  omega
theorem olderRequiredTable17Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable17Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 hz3 hz4 hz8 hz12 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable17Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable17Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable17Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable17Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable17Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable17Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he7 he10 he13 hz2 hz5 hz9 hz15
  have ha : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  omega
theorem olderRequiredTable17Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
    )
  exact h
theorem olderRequiredTable17Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
      · simp [olderRequiredTable17Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
    )
  exact h
theorem olderRequiredTable17Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
      · simp [olderRequiredTable17Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
    )
  exact h
theorem olderRequiredTable17Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
      · simp [olderRequiredTable17Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
    )
  exact h
theorem olderRequiredTable17Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
      · simp [olderRequiredTable17Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
    )
  exact h
theorem olderRequiredTable17Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
      · simp [olderRequiredTable17Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
    )
  exact h
theorem olderRequiredTable17Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
      · simp [olderRequiredTable17Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
    )
  exact h
theorem olderRequiredTable17Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable17Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
      · simp [olderRequiredTable17Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable17Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
    )
  exact h
theorem olderRequiredTable17Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable17Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable17Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false false false true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc false true true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable17Predicate henc true false true true (by decide)
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
      · simp [olderRequiredTable17Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable17_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable17Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable17Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable17_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate))
    (hw : ∀ a b c, olderRequiredTable17Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable17Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable17Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable17SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness true true false a b
def olderRequiredTable17SelectedLiteral (a b c s : Bool) : Int := (-1) * bit a + (-1) * bit b + (2) * bit c + (1) * bit a * bit b + (-1) * bit a * bit c + (3) * bit a * bit s + (-1) * bit b * bit c + (3) * bit b * bit s + (-3) * bit c * bit s + 1
def olderRequiredTable17SelectedTerms : List (QTerm 4) := [.linear (-1) 0, .linear (-1) 1, .linear (2) 2, .product (1) 0 1, .product (-1) 0 2, .product (3) 0 3, .product (-1) 1 2, .product (3) 1 3, .product (-3) 2 3, .constant 1]
def olderRequiredTable17SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable17SelectedTerms
theorem olderRequiredTable17Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable17SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable17SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable17Selected_literal_certificate : TernaryTableCertificate olderRequiredTable17SelectedLiteral olderRequiredTable17Predicate olderRequiredTable17SelectedWitness := by decide
theorem olderRequiredTable17Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable17SelectedLiteral olderRequiredTable17Predicate olderRequiredTable17SelectedWitness := by decide
theorem olderRequiredTable17Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable17SelectedQubo)
    (fun x => if olderRequiredTable17Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable17Selected_literal_correct olderRequiredTable17Selected_unit_cost_certificate
theorem olderRequiredTable17Selected_metrics : quboSupportSize olderRequiredTable17SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable17SelectedQubo = 3 ∧
    olderRequiredTable17SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable17SelectedQubo (tableNonconstantIndex i)) = 16 := by decide
theorem olderRequiredTable17_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable17Qubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable17_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable17Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable17Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable17Literal olderRequiredTable17Predicate olderRequiredTable17Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable17Qubo) (fun x => if olderRequiredTable17Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable17Qubo = 9 ∧ quboCoefficientBound olderRequiredTable17Qubo = 3 ∧ olderRequiredTable17Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable17Qubo (tableNonconstantIndex i)) = 17 ∧
    ternaryMinimumOneAuxiliary 214 ∧
    (∀ a b c s, olderRequiredTable17SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable17SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable17SelectedLiteral olderRequiredTable17Predicate olderRequiredTable17SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable17SelectedQubo) (fun x => if olderRequiredTable17Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable17SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable17SelectedQubo = 3 ∧ olderRequiredTable17SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable17SelectedQubo (tableNonconstantIndex i)) = 16 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable17Predicate) →
      (∀ a b c, olderRequiredTable17Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable17Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable17SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable17SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable17SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable17_literal_correct, olderRequiredTable17_literal_certificate, olderRequiredTable17_realizes_unit_cost, olderRequiredTable17_coefficient_metrics.1,
    olderRequiredTable17_coefficient_metrics.2.1, olderRequiredTable17_coefficient_metrics.2.2, olderRequiredTable17_printed_L1, olderRequiredTable17_minimum_one_auxiliary,
    olderRequiredTable17Selected_literal_correct, olderRequiredTable17Selected_literal_certificate, olderRequiredTable17Selected_realizes_unit_cost,
    olderRequiredTable17Selected_metrics.1, olderRequiredTable17Selected_metrics.2.1, olderRequiredTable17Selected_metrics.2.2.1, olderRequiredTable17Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable17_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable17_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable17_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable17_coefficient_metrics.1, olderRequiredTable17Selected_metrics.1, olderRequiredTable17Selected_metrics.2.1, olderRequiredTable17Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
