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
def olderRequiredTable11Binary0Zeros : Finset (Fin 16) := {2, 4, 6, 8, 15}
def olderRequiredTable11Binary0False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 11), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 10), (1, 13)], [(1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 11), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable11Binary0Chunk0_check :
    olderRequiredTable11Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False) = true := by decide
theorem olderRequiredTable11Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False olderRequiredTable11Binary0Chunk0 olderRequiredTable11Binary0Chunk0_check
def olderRequiredTable11Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 10), (1, 13)], [(1, 2), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 11), (1, 12)], [(1, 2), (-1, 6), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable11Binary0Chunk1_check :
    olderRequiredTable11Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False) = true := by decide
theorem olderRequiredTable11Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False olderRequiredTable11Binary0Chunk1 olderRequiredTable11Binary0Chunk1_check
def olderRequiredTable11Binary0Certificates : List TableSupportCertificate := olderRequiredTable11Binary0Chunk0 ++ (olderRequiredTable11Binary0Chunk1)
theorem olderRequiredTable11Binary0_all_checked : ∀ c ∈ olderRequiredTable11Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False := by
  intro c hc
  simp only [olderRequiredTable11Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary0Chunk0_checked c h0
  · exact olderRequiredTable11Binary0Chunk1_checked c h1
theorem olderRequiredTable11Binary0_support_list_exact :
    olderRequiredTable11Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary0Certificates required107Support8List 8
    olderRequiredTable11Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary0Zeros olderRequiredTable11Binary0False
    olderRequiredTable11Binary0Certificates 8 (by decide) olderRequiredTable11Binary0_all_checked olderRequiredTable11Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary1Zeros : Finset (Fin 16) := {3, 5, 7, 9, 14}
def olderRequiredTable11Binary1False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 10), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 12)], [(-1, 5), (1, 7), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable11Binary1Chunk0_check :
    olderRequiredTable11Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False) = true := by decide
theorem olderRequiredTable11Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False olderRequiredTable11Binary1Chunk0 olderRequiredTable11Binary1Chunk0_check
def olderRequiredTable11Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(2, 1), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(-1, 3), (1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(2, 1), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 11), (1, 12)], [(2, 3), (1, 5), (-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 10), (1, 13)], [(1, 3), (2, 5), (-1, 7), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable11Binary1Chunk1_check :
    olderRequiredTable11Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False) = true := by decide
theorem olderRequiredTable11Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False olderRequiredTable11Binary1Chunk1 olderRequiredTable11Binary1Chunk1_check
def olderRequiredTable11Binary1Certificates : List TableSupportCertificate := olderRequiredTable11Binary1Chunk0 ++ (olderRequiredTable11Binary1Chunk1)
theorem olderRequiredTable11Binary1_all_checked : ∀ c ∈ olderRequiredTable11Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False := by
  intro c hc
  simp only [olderRequiredTable11Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary1Chunk0_checked c h0
  · exact olderRequiredTable11Binary1Chunk1_checked c h1
theorem olderRequiredTable11Binary1_support_list_exact :
    olderRequiredTable11Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary1Certificates required107Support8List 8
    olderRequiredTable11Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary1Zeros olderRequiredTable11Binary1False
    olderRequiredTable11Binary1Certificates 8 (by decide) olderRequiredTable11Binary1_all_checked olderRequiredTable11Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary2Zeros : Finset (Fin 16) := {2, 4, 6, 9, 14}
def olderRequiredTable11Binary2False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 11), (1, 12)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 10), (1, 13)], [(1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 12)], [(1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 11), (1, 12)], [(1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 10), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable11Binary2Chunk0_check :
    olderRequiredTable11Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False) = true := by decide
theorem olderRequiredTable11Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False olderRequiredTable11Binary2Chunk0 olderRequiredTable11Binary2Chunk0_check
def olderRequiredTable11Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 11), (1, 12)], [(1, 2), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 10), (1, 13)], [(1, 2), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 2), (1, 4), (-1, 6), (1, 14)]⟩]
theorem olderRequiredTable11Binary2Chunk1_check :
    olderRequiredTable11Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False) = true := by decide
theorem olderRequiredTable11Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False olderRequiredTable11Binary2Chunk1 olderRequiredTable11Binary2Chunk1_check
def olderRequiredTable11Binary2Certificates : List TableSupportCertificate := olderRequiredTable11Binary2Chunk0 ++ (olderRequiredTable11Binary2Chunk1)
theorem olderRequiredTable11Binary2_all_checked : ∀ c ∈ olderRequiredTable11Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False := by
  intro c hc
  simp only [olderRequiredTable11Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary2Chunk0_checked c h0
  · exact olderRequiredTable11Binary2Chunk1_checked c h1
theorem olderRequiredTable11Binary2_support_list_exact :
    olderRequiredTable11Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary2Certificates required107Support8List 8
    olderRequiredTable11Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary2Zeros olderRequiredTable11Binary2False
    olderRequiredTable11Binary2Certificates 8 (by decide) olderRequiredTable11Binary2_all_checked olderRequiredTable11Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary3Zeros : Finset (Fin 16) := {3, 5, 7, 8, 15}
def olderRequiredTable11Binary3False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 11), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 5), (-1, 7), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable11Binary3Chunk0_check :
    olderRequiredTable11Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False) = true := by decide
theorem olderRequiredTable11Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False olderRequiredTable11Binary3Chunk0 olderRequiredTable11Binary3Chunk0_check
def olderRequiredTable11Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 11), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 10), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 11), (1, 12)], [(1, 3), (1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 11), (1, 13)], [(1, 3), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 5), (-1, 7), (1, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 7), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable11Binary3Chunk1_check :
    olderRequiredTable11Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False) = true := by decide
theorem olderRequiredTable11Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False olderRequiredTable11Binary3Chunk1 olderRequiredTable11Binary3Chunk1_check
def olderRequiredTable11Binary3Certificates : List TableSupportCertificate := olderRequiredTable11Binary3Chunk0 ++ (olderRequiredTable11Binary3Chunk1)
theorem olderRequiredTable11Binary3_all_checked : ∀ c ∈ olderRequiredTable11Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False := by
  intro c hc
  simp only [olderRequiredTable11Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary3Chunk0_checked c h0
  · exact olderRequiredTable11Binary3Chunk1_checked c h1
theorem olderRequiredTable11Binary3_support_list_exact :
    olderRequiredTable11Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary3Certificates required107Support8List 8
    olderRequiredTable11Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary3Zeros olderRequiredTable11Binary3False
    olderRequiredTable11Binary3Certificates 8 (by decide) olderRequiredTable11Binary3_all_checked olderRequiredTable11Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary4Zeros : Finset (Fin 16) := {2, 5, 7, 8, 14}
def olderRequiredTable11Binary4False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 5), (-1, 7), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 5), (-1, 7), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 5), (-1, 7), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 5), (-1, 7), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable11Binary4Chunk0_check :
    olderRequiredTable11Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False) = true := by decide
theorem olderRequiredTable11Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False olderRequiredTable11Binary4Chunk0 olderRequiredTable11Binary4Chunk0_check
def olderRequiredTable11Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 12)], [(1, 2), (1, 5), (-1, 7), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 8)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable11Binary4Chunk1_check :
    olderRequiredTable11Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False) = true := by decide
theorem olderRequiredTable11Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False olderRequiredTable11Binary4Chunk1 olderRequiredTable11Binary4Chunk1_check
def olderRequiredTable11Binary4Certificates : List TableSupportCertificate := olderRequiredTable11Binary4Chunk0 ++ (olderRequiredTable11Binary4Chunk1)
theorem olderRequiredTable11Binary4_all_checked : ∀ c ∈ olderRequiredTable11Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False := by
  intro c hc
  simp only [olderRequiredTable11Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary4Chunk0_checked c h0
  · exact olderRequiredTable11Binary4Chunk1_checked c h1
theorem olderRequiredTable11Binary4_support_list_exact :
    olderRequiredTable11Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary4Certificates required107Support8List 8
    olderRequiredTable11Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary4Zeros olderRequiredTable11Binary4False
    olderRequiredTable11Binary4Certificates 8 (by decide) olderRequiredTable11Binary4_all_checked olderRequiredTable11Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary5Zeros : Finset (Fin 16) := {3, 4, 6, 9, 15}
def olderRequiredTable11Binary5False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 11), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩]
theorem olderRequiredTable11Binary5Chunk0_check :
    olderRequiredTable11Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False) = true := by decide
theorem olderRequiredTable11Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False olderRequiredTable11Binary5Chunk0 olderRequiredTable11Binary5Chunk0_check
def olderRequiredTable11Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 11), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 11), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 11), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 11), (1, 13)], [(1, 3), (1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 12)], [(1, 4)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 11), (1, 13)], [(1, 4), (-1, 6), (1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable11Binary5Chunk1_check :
    olderRequiredTable11Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False) = true := by decide
theorem olderRequiredTable11Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False olderRequiredTable11Binary5Chunk1 olderRequiredTable11Binary5Chunk1_check
def olderRequiredTable11Binary5Certificates : List TableSupportCertificate := olderRequiredTable11Binary5Chunk0 ++ (olderRequiredTable11Binary5Chunk1)
theorem olderRequiredTable11Binary5_all_checked : ∀ c ∈ olderRequiredTable11Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False := by
  intro c hc
  simp only [olderRequiredTable11Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary5Chunk0_checked c h0
  · exact olderRequiredTable11Binary5Chunk1_checked c h1
theorem olderRequiredTable11Binary5_support_list_exact :
    olderRequiredTable11Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary5Certificates required107Support8List 8
    olderRequiredTable11Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary5Zeros olderRequiredTable11Binary5False
    olderRequiredTable11Binary5Certificates 8 (by decide) olderRequiredTable11Binary5_all_checked olderRequiredTable11Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary6Zeros : Finset (Fin 16) := {3, 4, 6, 8, 14}
def olderRequiredTable11Binary6False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 10), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 12)], [(1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 10)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 12)], [(1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 10), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩]
theorem olderRequiredTable11Binary6Chunk0_check :
    olderRequiredTable11Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False) = true := by decide
theorem olderRequiredTable11Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False olderRequiredTable11Binary6Chunk0 olderRequiredTable11Binary6Chunk0_check
def olderRequiredTable11Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 12)], [(1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (1, 4), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 12)], [(1, 4), (-1, 6), (1, 8), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable11Binary6Chunk1_check :
    olderRequiredTable11Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False) = true := by decide
theorem olderRequiredTable11Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False olderRequiredTable11Binary6Chunk1 olderRequiredTable11Binary6Chunk1_check
def olderRequiredTable11Binary6Certificates : List TableSupportCertificate := olderRequiredTable11Binary6Chunk0 ++ (olderRequiredTable11Binary6Chunk1)
theorem olderRequiredTable11Binary6_all_checked : ∀ c ∈ olderRequiredTable11Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False := by
  intro c hc
  simp only [olderRequiredTable11Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary6Chunk0_checked c h0
  · exact olderRequiredTable11Binary6Chunk1_checked c h1
theorem olderRequiredTable11Binary6_support_list_exact :
    olderRequiredTable11Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary6Certificates required107Support8List 8
    olderRequiredTable11Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary6Zeros olderRequiredTable11Binary6False
    olderRequiredTable11Binary6Certificates 8 (by decide) olderRequiredTable11Binary6_all_checked olderRequiredTable11Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable11Binary7Zeros : Finset (Fin 16) := {2, 5, 7, 9, 15}
def olderRequiredTable11Binary7False : Finset (Fin 16) := {0, 1, 10, 11, 12, 13}
def olderRequiredTable11Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 11), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 11), (1, 13)], [(1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩]
theorem olderRequiredTable11Binary7Chunk0_check :
    olderRequiredTable11Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False) = true := by decide
theorem olderRequiredTable11Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable11Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False olderRequiredTable11Binary7Chunk0 olderRequiredTable11Binary7Chunk0_check
def olderRequiredTable11Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 11), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 13)], [(1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 10), (1, 13)], [(1, 2), (1, 5), (-1, 7), (1, 15)]⟩]
theorem olderRequiredTable11Binary7Chunk1_check :
    olderRequiredTable11Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False) = true := by decide
theorem olderRequiredTable11Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable11Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False olderRequiredTable11Binary7Chunk1 olderRequiredTable11Binary7Chunk1_check
def olderRequiredTable11Binary7Certificates : List TableSupportCertificate := olderRequiredTable11Binary7Chunk0 ++ (olderRequiredTable11Binary7Chunk1)
theorem olderRequiredTable11Binary7_all_checked : ∀ c ∈ olderRequiredTable11Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False := by
  intro c hc
  simp only [olderRequiredTable11Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable11Binary7Chunk0_checked c h0
  · exact olderRequiredTable11Binary7Chunk1_checked c h1
theorem olderRequiredTable11Binary7_support_list_exact :
    olderRequiredTable11Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable11Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable11Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable11Binary7Certificates required107Support8List 8
    olderRequiredTable11Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable11Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable11Binary7Zeros olderRequiredTable11Binary7False
    olderRequiredTable11Binary7Certificates 8 (by decide) olderRequiredTable11Binary7_all_checked olderRequiredTable11Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable11Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable11Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable11_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable11Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable11Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable11Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz2 hz4 hz6 hz8 hz15
  omega
theorem olderRequiredTable11Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz2 hz4 hz6 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable11Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 32 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    exact hn 6
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable11Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 3| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    exact hn 6
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable11Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he10 he11 he12 he13 hz2 hz4 hz6 hz9 hz14
  omega
theorem olderRequiredTable11Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he11 he12 hz2 hz4 hz6 hz9 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable11Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he10 he11 he12 he13 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable11Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz5 hz8 hz15
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable11Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    exact hn 6
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he12 he13 hz2 hz5 hz8 hz14
  omega
theorem olderRequiredTable11Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    exact hn 6
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he13 hz2 hz5 hz8 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable11Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he11 he12 he13 hz3 hz4 hz6 hz9 hz15
  omega
theorem olderRequiredTable11Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz4 hz9 hz15
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable11Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 hz3 hz4 hz6 hz8 hz14
  omega
theorem olderRequiredTable11Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable11Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he11 he12 hz3 hz4 hz6 hz8 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable11Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he6 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    exact hn 6
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable11Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 16 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable11Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable11Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable11Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable11Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he7 he10 he13 hz2 hz5 hz9 hz15
  have ha : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  omega
theorem olderRequiredTable11Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
    )
  exact h
theorem olderRequiredTable11Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simp [olderRequiredTable11Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary0False] at hi
      · simp [olderRequiredTable11Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
    )
  exact h
theorem olderRequiredTable11Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simp [olderRequiredTable11Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary1False] at hi
      · simp [olderRequiredTable11Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
    )
  exact h
theorem olderRequiredTable11Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simp [olderRequiredTable11Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary2False] at hi
      · simp [olderRequiredTable11Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
    )
  exact h
theorem olderRequiredTable11Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simp [olderRequiredTable11Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary3False] at hi
      · simp [olderRequiredTable11Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
    )
  exact h
theorem olderRequiredTable11Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simp [olderRequiredTable11Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary4False] at hi
      · simp [olderRequiredTable11Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
    )
  exact h
theorem olderRequiredTable11Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simp [olderRequiredTable11Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary5False] at hi
      · simp [olderRequiredTable11Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
    )
  exact h
theorem olderRequiredTable11Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simp [olderRequiredTable11Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable11Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary6False] at hi
      · simp [olderRequiredTable11Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable11Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
    )
  exact h
theorem olderRequiredTable11Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable11Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simp [olderRequiredTable11Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc false false false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable11Predicate henc true true false true (by decide)
      · simp [olderRequiredTable11Binary7False] at hi
      · simp [olderRequiredTable11Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable11_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    16 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable11Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable11Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable11_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate))
    (hw : ∀ a b c, olderRequiredTable11Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable11Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable11Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable11SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness false true false a b
def olderRequiredTable11SelectedLiteral (a b c s : Bool) : Int := (2) * bit a + (-1) * bit b + (-1) * bit c + (-1) * bit a * bit b + (-1) * bit a * bit c + (-3) * bit a * bit s + (1) * bit b * bit c + (3) * bit b * bit s + (3) * bit c * bit s + 1
def olderRequiredTable11SelectedTerms : List (QTerm 4) := [.linear (2) 0, .linear (-1) 1, .linear (-1) 2, .product (-1) 0 1, .product (-1) 0 2, .product (-3) 0 3, .product (1) 1 2, .product (3) 1 3, .product (3) 2 3, .constant 1]
def olderRequiredTable11SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable11SelectedTerms
theorem olderRequiredTable11Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable11SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable11SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable11Selected_literal_certificate : TernaryTableCertificate olderRequiredTable11SelectedLiteral olderRequiredTable11Predicate olderRequiredTable11SelectedWitness := by decide
theorem olderRequiredTable11Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable11SelectedLiteral olderRequiredTable11Predicate olderRequiredTable11SelectedWitness := by decide
theorem olderRequiredTable11Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable11SelectedQubo)
    (fun x => if olderRequiredTable11Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable11Selected_literal_correct olderRequiredTable11Selected_unit_cost_certificate
theorem olderRequiredTable11Selected_metrics : quboSupportSize olderRequiredTable11SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable11SelectedQubo = 3 ∧
    olderRequiredTable11SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable11SelectedQubo (tableNonconstantIndex i)) = 16 := by decide
theorem olderRequiredTable11_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable11Qubo (tableNonconstantIndex i)) = 19 := by decide
theorem olderRequiredTable11_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable11Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable11Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable11Literal olderRequiredTable11Predicate olderRequiredTable11Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable11Qubo) (fun x => if olderRequiredTable11Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable11Qubo = 9 ∧ quboCoefficientBound olderRequiredTable11Qubo = 3 ∧ olderRequiredTable11Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable11Qubo (tableNonconstantIndex i)) = 19 ∧
    ternaryMinimumOneAuxiliary 158 ∧
    (∀ a b c s, olderRequiredTable11SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable11SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable11SelectedLiteral olderRequiredTable11Predicate olderRequiredTable11SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable11SelectedQubo) (fun x => if olderRequiredTable11Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable11SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable11SelectedQubo = 3 ∧ olderRequiredTable11SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable11SelectedQubo (tableNonconstantIndex i)) = 16 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable11Predicate) →
      (∀ a b c, olderRequiredTable11Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable11Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable11SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable11SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable11SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable11_literal_correct, olderRequiredTable11_literal_certificate, olderRequiredTable11_realizes_unit_cost, olderRequiredTable11_coefficient_metrics.1,
    olderRequiredTable11_coefficient_metrics.2.1, olderRequiredTable11_coefficient_metrics.2.2, olderRequiredTable11_printed_L1, olderRequiredTable11_minimum_one_auxiliary,
    olderRequiredTable11Selected_literal_correct, olderRequiredTable11Selected_literal_certificate, olderRequiredTable11Selected_realizes_unit_cost,
    olderRequiredTable11Selected_metrics.1, olderRequiredTable11Selected_metrics.2.1, olderRequiredTable11Selected_metrics.2.2.1, olderRequiredTable11Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable11_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable11_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable11_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable11_coefficient_metrics.1, olderRequiredTable11Selected_metrics.1, olderRequiredTable11Selected_metrics.2.1, olderRequiredTable11Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
