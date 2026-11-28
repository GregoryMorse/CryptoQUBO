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
def olderRequiredTable09Binary0Zeros : Finset (Fin 16) := {2, 4, 8, 15}
def olderRequiredTable09Binary0False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 4), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 6), (1, 7), (1, 10), (1, 11), (1, 13)], [(2, 2), (1, 4), (1, 8), (2, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable09Binary0Chunk0_check :
    olderRequiredTable09Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False) = true := by decide
theorem olderRequiredTable09Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False olderRequiredTable09Binary0Chunk0 olderRequiredTable09Binary0Chunk0_check
def olderRequiredTable09Binary0Chunk1 : List TableSupportCertificate := [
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
theorem olderRequiredTable09Binary0Chunk1_check :
    olderRequiredTable09Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False) = true := by decide
theorem olderRequiredTable09Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False olderRequiredTable09Binary0Chunk1 olderRequiredTable09Binary0Chunk1_check
def olderRequiredTable09Binary0Certificates : List TableSupportCertificate := olderRequiredTable09Binary0Chunk0 ++ (olderRequiredTable09Binary0Chunk1)
theorem olderRequiredTable09Binary0_all_checked : ∀ c ∈ olderRequiredTable09Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False := by
  intro c hc
  simp only [olderRequiredTable09Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary0Chunk0_checked c h0
  · exact olderRequiredTable09Binary0Chunk1_checked c h1
theorem olderRequiredTable09Binary0_support_list_exact :
    olderRequiredTable09Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary0Certificates required107Support8List 8
    olderRequiredTable09Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary0Zeros olderRequiredTable09Binary0False
    olderRequiredTable09Binary0Certificates 8 (by decide) olderRequiredTable09Binary0_all_checked olderRequiredTable09Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary1Zeros : Finset (Fin 16) := {3, 5, 9, 14}
def olderRequiredTable09Binary1False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 6), (1, 7), (1, 10), (1, 12), (1, 13)], [(1, 3), (2, 5), (1, 9), (2, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 6), (1, 7), (1, 10), (1, 11), (1, 12)], [(2, 3), (1, 5), (1, 9), (2, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 7), (1, 11), (1, 12)], [(2, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩]
theorem olderRequiredTable09Binary1Chunk0_check :
    olderRequiredTable09Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False) = true := by decide
theorem olderRequiredTable09Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False olderRequiredTable09Binary1Chunk0 olderRequiredTable09Binary1Chunk0_check
def olderRequiredTable09Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7), (1, 11), (1, 12)], [(2, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 11), (1, 12)], [(2, 3), (1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(2, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (2, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (2, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 6), (1, 11)], [(1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 5), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 5), (2, 9), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (2, 5), (1, 9), (1, 14)]⟩]
theorem olderRequiredTable09Binary1Chunk1_check :
    olderRequiredTable09Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False) = true := by decide
theorem olderRequiredTable09Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False olderRequiredTable09Binary1Chunk1 olderRequiredTable09Binary1Chunk1_check
def olderRequiredTable09Binary1Certificates : List TableSupportCertificate := olderRequiredTable09Binary1Chunk0 ++ (olderRequiredTable09Binary1Chunk1)
theorem olderRequiredTable09Binary1_all_checked : ∀ c ∈ olderRequiredTable09Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False := by
  intro c hc
  simp only [olderRequiredTable09Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary1Chunk0_checked c h0
  · exact olderRequiredTable09Binary1Chunk1_checked c h1
theorem olderRequiredTable09Binary1_support_list_exact :
    olderRequiredTable09Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary1Certificates required107Support8List 8
    olderRequiredTable09Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary1Zeros olderRequiredTable09Binary1False
    olderRequiredTable09Binary1Certificates 8 (by decide) olderRequiredTable09Binary1_all_checked olderRequiredTable09Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary2Zeros : Finset (Fin 16) := {2, 4, 9, 14}
def olderRequiredTable09Binary2False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 4), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable09Binary2Chunk0_check :
    olderRequiredTable09Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False) = true := by decide
theorem olderRequiredTable09Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False olderRequiredTable09Binary2Chunk0 olderRequiredTable09Binary2Chunk0_check
def olderRequiredTable09Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 11), (1, 12)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 9), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 4), (1, 14)]⟩]
theorem olderRequiredTable09Binary2Chunk1_check :
    olderRequiredTable09Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False) = true := by decide
theorem olderRequiredTable09Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False olderRequiredTable09Binary2Chunk1 olderRequiredTable09Binary2Chunk1_check
def olderRequiredTable09Binary2Certificates : List TableSupportCertificate := olderRequiredTable09Binary2Chunk0 ++ (olderRequiredTable09Binary2Chunk1)
theorem olderRequiredTable09Binary2_all_checked : ∀ c ∈ olderRequiredTable09Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False := by
  intro c hc
  simp only [olderRequiredTable09Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary2Chunk0_checked c h0
  · exact olderRequiredTable09Binary2Chunk1_checked c h1
theorem olderRequiredTable09Binary2_support_list_exact :
    olderRequiredTable09Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary2Certificates required107Support8List 8
    olderRequiredTable09Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary2Zeros olderRequiredTable09Binary2False
    olderRequiredTable09Binary2Certificates 8 (by decide) olderRequiredTable09Binary2_all_checked olderRequiredTable09Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary3Zeros : Finset (Fin 16) := {3, 5, 8, 15}
def olderRequiredTable09Binary3False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩]
theorem olderRequiredTable09Binary3Chunk0_check :
    olderRequiredTable09Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False) = true := by decide
theorem olderRequiredTable09Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False olderRequiredTable09Binary3Chunk0 olderRequiredTable09Binary3Chunk0_check
def olderRequiredTable09Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 5), (1, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 15)]⟩]
theorem olderRequiredTable09Binary3Chunk1_check :
    olderRequiredTable09Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False) = true := by decide
theorem olderRequiredTable09Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False olderRequiredTable09Binary3Chunk1 olderRequiredTable09Binary3Chunk1_check
def olderRequiredTable09Binary3Certificates : List TableSupportCertificate := olderRequiredTable09Binary3Chunk0 ++ (olderRequiredTable09Binary3Chunk1)
theorem olderRequiredTable09Binary3_all_checked : ∀ c ∈ olderRequiredTable09Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False := by
  intro c hc
  simp only [olderRequiredTable09Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary3Chunk0_checked c h0
  · exact olderRequiredTable09Binary3Chunk1_checked c h1
theorem olderRequiredTable09Binary3_support_list_exact :
    olderRequiredTable09Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary3Certificates required107Support8List 8
    olderRequiredTable09Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary3Zeros olderRequiredTable09Binary3False
    olderRequiredTable09Binary3Certificates 8 (by decide) olderRequiredTable09Binary3_all_checked olderRequiredTable09Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary4Zeros : Finset (Fin 16) := {2, 5, 8, 14}
def olderRequiredTable09Binary4False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 12)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable09Binary4Chunk0_check :
    olderRequiredTable09Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False) = true := by decide
theorem olderRequiredTable09Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False olderRequiredTable09Binary4Chunk0 olderRequiredTable09Binary4Chunk0_check
def olderRequiredTable09Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 5), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 7), (1, 10), (1, 12)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 2), (1, 8), (1, 14)]⟩]
theorem olderRequiredTable09Binary4Chunk1_check :
    olderRequiredTable09Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False) = true := by decide
theorem olderRequiredTable09Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False olderRequiredTable09Binary4Chunk1 olderRequiredTable09Binary4Chunk1_check
def olderRequiredTable09Binary4Certificates : List TableSupportCertificate := olderRequiredTable09Binary4Chunk0 ++ (olderRequiredTable09Binary4Chunk1)
theorem olderRequiredTable09Binary4_all_checked : ∀ c ∈ olderRequiredTable09Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False := by
  intro c hc
  simp only [olderRequiredTable09Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary4Chunk0_checked c h0
  · exact olderRequiredTable09Binary4Chunk1_checked c h1
theorem olderRequiredTable09Binary4_support_list_exact :
    olderRequiredTable09Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary4Certificates required107Support8List 8
    olderRequiredTable09Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary4Zeros olderRequiredTable09Binary4False
    olderRequiredTable09Binary4Certificates 8 (by decide) olderRequiredTable09Binary4_all_checked olderRequiredTable09Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary5Zeros : Finset (Fin 16) := {3, 4, 9, 15}
def olderRequiredTable09Binary5False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 12)], [(1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩]
theorem olderRequiredTable09Binary5Chunk0_check :
    olderRequiredTable09Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False) = true := by decide
theorem olderRequiredTable09Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False olderRequiredTable09Binary5Chunk0 olderRequiredTable09Binary5Chunk0_check
def olderRequiredTable09Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 3), (1, 4), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 4), (1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 15)]⟩]
theorem olderRequiredTable09Binary5Chunk1_check :
    olderRequiredTable09Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False) = true := by decide
theorem olderRequiredTable09Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False olderRequiredTable09Binary5Chunk1 olderRequiredTable09Binary5Chunk1_check
def olderRequiredTable09Binary5Certificates : List TableSupportCertificate := olderRequiredTable09Binary5Chunk0 ++ (olderRequiredTable09Binary5Chunk1)
theorem olderRequiredTable09Binary5_all_checked : ∀ c ∈ olderRequiredTable09Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False := by
  intro c hc
  simp only [olderRequiredTable09Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary5Chunk0_checked c h0
  · exact olderRequiredTable09Binary5Chunk1_checked c h1
theorem olderRequiredTable09Binary5_support_list_exact :
    olderRequiredTable09Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary5Certificates required107Support8List 8
    olderRequiredTable09Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary5Zeros olderRequiredTable09Binary5False
    olderRequiredTable09Binary5Certificates 8 (by decide) olderRequiredTable09Binary5_all_checked olderRequiredTable09Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary6Zeros : Finset (Fin 16) := {3, 4, 8, 14}
def olderRequiredTable09Binary6False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 10), (1, 12)], [(1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 6), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable09Binary6Chunk0_check :
    olderRequiredTable09Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False) = true := by decide
theorem olderRequiredTable09Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False olderRequiredTable09Binary6Chunk0 olderRequiredTable09Binary6Chunk0_check
def olderRequiredTable09Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 12)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0), (1, 12)], [(1, 4), (1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 6), (1, 11), (1, 12)], [(1, 3), (1, 4), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 10), (1, 12)], [(1, 4), (1, 8), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable09Binary6Chunk1_check :
    olderRequiredTable09Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False) = true := by decide
theorem olderRequiredTable09Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False olderRequiredTable09Binary6Chunk1 olderRequiredTable09Binary6Chunk1_check
def olderRequiredTable09Binary6Certificates : List TableSupportCertificate := olderRequiredTable09Binary6Chunk0 ++ (olderRequiredTable09Binary6Chunk1)
theorem olderRequiredTable09Binary6_all_checked : ∀ c ∈ olderRequiredTable09Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False := by
  intro c hc
  simp only [olderRequiredTable09Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary6Chunk0_checked c h0
  · exact olderRequiredTable09Binary6Chunk1_checked c h1
theorem olderRequiredTable09Binary6_support_list_exact :
    olderRequiredTable09Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary6Certificates required107Support8List 8
    olderRequiredTable09Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary6Zeros olderRequiredTable09Binary6False
    olderRequiredTable09Binary6Certificates 8 (by decide) olderRequiredTable09Binary6_all_checked olderRequiredTable09Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable09Binary7Zeros : Finset (Fin 16) := {2, 5, 9, 15}
def olderRequiredTable09Binary7False : Finset (Fin 16) := {0, 1, 6, 7, 10, 11, 12, 13}
def olderRequiredTable09Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable09Binary7Chunk0_check :
    olderRequiredTable09Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False) = true := by decide
theorem olderRequiredTable09Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable09Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False olderRequiredTable09Binary7Chunk0 olderRequiredTable09Binary7Chunk0_check
def olderRequiredTable09Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 6), (1, 11), (1, 13)], [(1, 2), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 6), (1, 11), (1, 13)], [(1, 2), (1, 5), (1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 11), (1, 13)], [(1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 7), (1, 13)], [(1, 5), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 13)], [(1, 5), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 7), (1, 10), (1, 13)], [(1, 2), (1, 5), (1, 15)]⟩]
theorem olderRequiredTable09Binary7Chunk1_check :
    olderRequiredTable09Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False) = true := by decide
theorem olderRequiredTable09Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable09Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False olderRequiredTable09Binary7Chunk1 olderRequiredTable09Binary7Chunk1_check
def olderRequiredTable09Binary7Certificates : List TableSupportCertificate := olderRequiredTable09Binary7Chunk0 ++ (olderRequiredTable09Binary7Chunk1)
theorem olderRequiredTable09Binary7_all_checked : ∀ c ∈ olderRequiredTable09Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False := by
  intro c hc
  simp only [olderRequiredTable09Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable09Binary7Chunk0_checked c h0
  · exact olderRequiredTable09Binary7Chunk1_checked c h1
theorem olderRequiredTable09Binary7_support_list_exact :
    olderRequiredTable09Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable09Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable09Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable09Binary7Certificates required107Support8List 8
    olderRequiredTable09Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable09Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable09Binary7Zeros olderRequiredTable09Binary7False
    olderRequiredTable09Binary7Certificates 8 (by decide) olderRequiredTable09Binary7_all_checked olderRequiredTable09Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable09Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable09Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable09_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable09Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable09Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable09Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 29 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  omega
theorem olderRequiredTable09Binary0_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 3| := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable09Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 41 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable09Binary1_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 3| := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable09Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he11 he12 he13 hz2 hz4 hz9 hz14
  omega
theorem olderRequiredTable09Binary2_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 he12 hz2 hz4 hz9 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable09Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he10 he11 he12 he13 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable09Binary3_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz5 hz8 hz15
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable09Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he12 he13 hz2 hz5 hz8 hz14
  omega
theorem olderRequiredTable09Binary4_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he13 hz2 hz5 hz8 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable09Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he11 he12 he13 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable09Binary5_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz4 hz9 hz15
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable09Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 hz3 hz4 hz8 hz14
  omega
theorem olderRequiredTable09Binary6_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he12 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    have h := hb 12 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable09Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he12 hz3 hz4 hz8 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable09Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 25 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable09Binary7_L1_lower_bound_corrected_v2
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable09Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable09Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable09Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 4 ≤ |q 6| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    have h := hb 13 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable09Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he7 he10 he13 hz2 hz5 hz9 hz15
  have ha : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  omega
theorem olderRequiredTable09Binary0_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary0_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
    )
  exact h
theorem olderRequiredTable09Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simp [olderRequiredTable09Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary0False] at hi
      · simp [olderRequiredTable09Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary1_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary1_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
    )
  exact h
theorem olderRequiredTable09Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simp [olderRequiredTable09Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary1False] at hi
      · simp [olderRequiredTable09Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary2_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary2_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
    )
  exact h
theorem olderRequiredTable09Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simp [olderRequiredTable09Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary2False] at hi
      · simp [olderRequiredTable09Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary3_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary3_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
    )
  exact h
theorem olderRequiredTable09Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simp [olderRequiredTable09Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary3False] at hi
      · simp [olderRequiredTable09Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary4_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary4_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
    )
  exact h
theorem olderRequiredTable09Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simp [olderRequiredTable09Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary4False] at hi
      · simp [olderRequiredTable09Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary5_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary5_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
    )
  exact h
theorem olderRequiredTable09Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simp [olderRequiredTable09Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary5False] at hi
      · simp [olderRequiredTable09Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary6_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary6_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
    )
  exact h
theorem olderRequiredTable09Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simp [olderRequiredTable09Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable09Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary6False] at hi
      · simp [olderRequiredTable09Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09Binary7_qubo_L1_lower_bound_corrected_v2 (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable09Binary7_L1_lower_bound_corrected_v2 (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
    )
  exact h
theorem olderRequiredTable09Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable09Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simp [olderRequiredTable09Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false false false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc false true true true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable09Predicate henc true true false true (by decide)
      · simp [olderRequiredTable09Binary7False] at hi
      · simp [olderRequiredTable09Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (4 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable09_source_binary_L1_lower_bound_corrected_v2
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    23 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable09Binary0_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary1_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary2_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary3_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary4_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary5_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary6_qubo_L1_lower_bound_corrected_v2 q henc hw
  · exact olderRequiredTable09Binary7_qubo_L1_lower_bound_corrected_v2 q henc hw
theorem olderRequiredTable09_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate))
    (hw : ∀ a b c, olderRequiredTable09Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    4 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable09Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable09Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable09SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness false true false a b
def olderRequiredTable09SelectedLiteral (a b c s : Bool) : Int := (3) * bit a + (-1) * bit b + (-1) * bit c + (-2) * bit a * bit b + (-2) * bit a * bit c + (-4) * bit a * bit s + (2) * bit b * bit c + (4) * bit b * bit s + (4) * bit c * bit s + 1
def olderRequiredTable09SelectedTerms : List (QTerm 4) := [.linear (3) 0, .linear (-1) 1, .linear (-1) 2, .product (-2) 0 1, .product (-2) 0 2, .product (-4) 0 3, .product (2) 1 2, .product (4) 1 3, .product (4) 2 3, .constant 1]
def olderRequiredTable09SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable09SelectedTerms
theorem olderRequiredTable09Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable09SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable09SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable09Selected_literal_certificate : TernaryTableCertificate olderRequiredTable09SelectedLiteral olderRequiredTable09Predicate olderRequiredTable09SelectedWitness := by decide
theorem olderRequiredTable09Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable09SelectedLiteral olderRequiredTable09Predicate olderRequiredTable09SelectedWitness := by decide
theorem olderRequiredTable09Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable09SelectedQubo)
    (fun x => if olderRequiredTable09Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable09Selected_literal_correct olderRequiredTable09Selected_unit_cost_certificate
theorem olderRequiredTable09Selected_metrics : quboSupportSize olderRequiredTable09SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable09SelectedQubo = 4 ∧
    olderRequiredTable09SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09SelectedQubo (tableNonconstantIndex i)) = 23 := by decide
theorem olderRequiredTable09_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09Qubo (tableNonconstantIndex i)) = 25 := by decide
theorem olderRequiredTable09_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable09Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable09Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable09Literal olderRequiredTable09Predicate olderRequiredTable09Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable09Qubo) (fun x => if olderRequiredTable09Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable09Qubo = 9 ∧ quboCoefficientBound olderRequiredTable09Qubo = 4 ∧ olderRequiredTable09Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09Qubo (tableNonconstantIndex i)) = 25 ∧
    ternaryMinimumOneAuxiliary 150 ∧
    (∀ a b c s, olderRequiredTable09SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable09SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable09SelectedLiteral olderRequiredTable09Predicate olderRequiredTable09SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable09SelectedQubo) (fun x => if olderRequiredTable09Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable09SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable09SelectedQubo = 4 ∧ olderRequiredTable09SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09SelectedQubo (tableNonconstantIndex i)) = 23 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable09Predicate) →
      (∀ a b c, olderRequiredTable09Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable09Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable09SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable09SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable09_literal_correct, olderRequiredTable09_literal_certificate, olderRequiredTable09_realizes_unit_cost, olderRequiredTable09_coefficient_metrics.1,
    olderRequiredTable09_coefficient_metrics.2.1, olderRequiredTable09_coefficient_metrics.2.2, olderRequiredTable09_printed_L1, olderRequiredTable09_minimum_one_auxiliary,
    olderRequiredTable09Selected_literal_correct, olderRequiredTable09Selected_literal_certificate, olderRequiredTable09Selected_realizes_unit_cost,
    olderRequiredTable09Selected_metrics.1, olderRequiredTable09Selected_metrics.2.1, olderRequiredTable09Selected_metrics.2.2.1, olderRequiredTable09Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable09_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable09_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable09_source_binary_L1_lower_bound_corrected_v2 fa fb fs q henc hw
  simpa only [olderRequiredTable09_coefficient_metrics.1, olderRequiredTable09Selected_metrics.1, olderRequiredTable09Selected_metrics.2.1, olderRequiredTable09Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
theorem olderRequiredTable09_rejected_24_helper_counterexample :
    TernaryTableCertificate olderRequiredTable09SelectedLiteral olderRequiredTable09Predicate olderRequiredTable09SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable09SelectedQubo) (fun x => if olderRequiredTable09Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09SelectedQubo (tableNonconstantIndex i)) = 23 ∧
    ¬ (24 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable09SelectedQubo (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable09Selected_literal_certificate, olderRequiredTable09Selected_realizes_unit_cost, ?_, ?_⟩ <;> decide
end CryptoQUBO
