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
def olderRequiredTable05Binary0Zeros : Finset (Fin 16) := {0, 6, 8, 10, 13}
def olderRequiredTable05Binary0False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 15)], [(-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 5), (1, 14)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 0), (-1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 14)], [(1, 0), (1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary0Chunk0_check :
    olderRequiredTable05Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False) = true := by decide
theorem olderRequiredTable05Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False olderRequiredTable05Binary0Chunk0 olderRequiredTable05Binary0Chunk0_check
def olderRequiredTable05Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 15)], [(1, 6), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 9), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary0Chunk1_check :
    olderRequiredTable05Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False) = true := by decide
theorem olderRequiredTable05Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False olderRequiredTable05Binary0Chunk1 olderRequiredTable05Binary0Chunk1_check
def olderRequiredTable05Binary0Certificates : List TableSupportCertificate := olderRequiredTable05Binary0Chunk0 ++ (olderRequiredTable05Binary0Chunk1)
theorem olderRequiredTable05Binary0_all_checked : ∀ c ∈ olderRequiredTable05Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False := by
  intro c hc
  simp only [olderRequiredTable05Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary0Chunk0_checked c h0
  · exact olderRequiredTable05Binary0Chunk1_checked c h1
theorem olderRequiredTable05Binary0_support_list_exact :
    olderRequiredTable05Binary0Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary0Certificates required107Support8List 8
    olderRequiredTable05Binary0_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary0Zeros olderRequiredTable05Binary0False
    olderRequiredTable05Binary0Certificates 8 (by decide) olderRequiredTable05Binary0_all_checked olderRequiredTable05Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary1Zeros : Finset (Fin 16) := {1, 7, 9, 11, 12}
def olderRequiredTable05Binary1False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 14)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 15)], [(1, 1), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(2, 3), (1, 5), (1, 14)], [(2, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩]
theorem olderRequiredTable05Binary1Chunk0_check :
    olderRequiredTable05Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False) = true := by decide
theorem olderRequiredTable05Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False olderRequiredTable05Binary1Chunk0 olderRequiredTable05Binary1Chunk0_check
def olderRequiredTable05Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 7), (1, 9), (-1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(2, 3), (1, 5), (1, 14)], [(2, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 5), (1, 14)], [(2, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 5), (1, 14)], [(2, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 9), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 5), (1, 14)], [(2, 1), (1, 7), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩]
theorem olderRequiredTable05Binary1Chunk1_check :
    olderRequiredTable05Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False) = true := by decide
theorem olderRequiredTable05Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False olderRequiredTable05Binary1Chunk1 olderRequiredTable05Binary1Chunk1_check
def olderRequiredTable05Binary1Certificates : List TableSupportCertificate := olderRequiredTable05Binary1Chunk0 ++ (olderRequiredTable05Binary1Chunk1)
theorem olderRequiredTable05Binary1_all_checked : ∀ c ∈ olderRequiredTable05Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False := by
  intro c hc
  simp only [olderRequiredTable05Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary1Chunk0_checked c h0
  · exact olderRequiredTable05Binary1Chunk1_checked c h1
theorem olderRequiredTable05Binary1_support_list_exact :
    olderRequiredTable05Binary1Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary1Certificates required107Support8List 8
    olderRequiredTable05Binary1_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary1Zeros olderRequiredTable05Binary1False
    olderRequiredTable05Binary1Certificates 8 (by decide) olderRequiredTable05Binary1_all_checked olderRequiredTable05Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary2Zeros : Finset (Fin 16) := {0, 6, 9, 11, 12}
def olderRequiredTable05Binary2False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 15)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary2Chunk0_check :
    olderRequiredTable05Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False) = true := by decide
theorem olderRequiredTable05Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False olderRequiredTable05Binary2Chunk0 olderRequiredTable05Binary2Chunk0_check
def olderRequiredTable05Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 0), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary2Chunk1_check :
    olderRequiredTable05Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False) = true := by decide
theorem olderRequiredTable05Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False olderRequiredTable05Binary2Chunk1 olderRequiredTable05Binary2Chunk1_check
def olderRequiredTable05Binary2Certificates : List TableSupportCertificate := olderRequiredTable05Binary2Chunk0 ++ (olderRequiredTable05Binary2Chunk1)
theorem olderRequiredTable05Binary2_all_checked : ∀ c ∈ olderRequiredTable05Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False := by
  intro c hc
  simp only [olderRequiredTable05Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary2Chunk0_checked c h0
  · exact olderRequiredTable05Binary2Chunk1_checked c h1
theorem olderRequiredTable05Binary2_support_list_exact :
    olderRequiredTable05Binary2Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary2Certificates required107Support8List 8
    olderRequiredTable05Binary2_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary2Zeros olderRequiredTable05Binary2False
    olderRequiredTable05Binary2Certificates 8 (by decide) olderRequiredTable05Binary2_all_checked olderRequiredTable05Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary3Zeros : Finset (Fin 16) := {1, 7, 8, 10, 13}
def olderRequiredTable05Binary3False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 5), (1, 9), (1, 15)], [(1, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 3)], [(1, 1), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩]
theorem olderRequiredTable05Binary3Chunk0_check :
    olderRequiredTable05Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False) = true := by decide
theorem olderRequiredTable05Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False olderRequiredTable05Binary3Chunk0 olderRequiredTable05Binary3Chunk0_check
def olderRequiredTable05Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 1), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (2, 5), (1, 9), (1, 14)], [(2, 1), (1, 7), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 7), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 15)], [(-1, 1), (1, 7), (1, 8), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (-1, 8), (1, 10), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 7), (1, 10), (1, 13)]⟩]
theorem olderRequiredTable05Binary3Chunk1_check :
    olderRequiredTable05Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False) = true := by decide
theorem olderRequiredTable05Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False olderRequiredTable05Binary3Chunk1 olderRequiredTable05Binary3Chunk1_check
def olderRequiredTable05Binary3Certificates : List TableSupportCertificate := olderRequiredTable05Binary3Chunk0 ++ (olderRequiredTable05Binary3Chunk1)
theorem olderRequiredTable05Binary3_all_checked : ∀ c ∈ olderRequiredTable05Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False := by
  intro c hc
  simp only [olderRequiredTable05Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary3Chunk0_checked c h0
  · exact olderRequiredTable05Binary3Chunk1_checked c h1
theorem olderRequiredTable05Binary3_support_list_exact :
    olderRequiredTable05Binary3Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary3Certificates required107Support8List 8
    olderRequiredTable05Binary3_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary3Zeros olderRequiredTable05Binary3False
    olderRequiredTable05Binary3Certificates 8 (by decide) olderRequiredTable05Binary3_all_checked olderRequiredTable05Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary4Zeros : Finset (Fin 16) := {0, 7, 8, 10, 12}
def olderRequiredTable05Binary4False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 2), (1, 5)], [(1, 0), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 3), (1, 4)], [(1, 0), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 0), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary4Chunk0_check :
    olderRequiredTable05Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False) = true := by decide
theorem olderRequiredTable05Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False olderRequiredTable05Binary4Chunk0 olderRequiredTable05Binary4Chunk0_check
def olderRequiredTable05Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 14)], [(1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 0), (1, 7), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 14)], [(-1, 0), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 7), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary4Chunk1_check :
    olderRequiredTable05Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False) = true := by decide
theorem olderRequiredTable05Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False olderRequiredTable05Binary4Chunk1 olderRequiredTable05Binary4Chunk1_check
def olderRequiredTable05Binary4Certificates : List TableSupportCertificate := olderRequiredTable05Binary4Chunk0 ++ (olderRequiredTable05Binary4Chunk1)
theorem olderRequiredTable05Binary4_all_checked : ∀ c ∈ olderRequiredTable05Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False := by
  intro c hc
  simp only [olderRequiredTable05Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary4Chunk0_checked c h0
  · exact olderRequiredTable05Binary4Chunk1_checked c h1
theorem olderRequiredTable05Binary4_support_list_exact :
    olderRequiredTable05Binary4Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary4Certificates required107Support8List 8
    olderRequiredTable05Binary4_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary4Zeros olderRequiredTable05Binary4False
    olderRequiredTable05Binary4Certificates 8 (by decide) olderRequiredTable05Binary4_all_checked olderRequiredTable05Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary5Zeros : Finset (Fin 16) := {1, 6, 9, 11, 13}
def olderRequiredTable05Binary5False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 3), (1, 4)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 2), (1, 5)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 15)], [(1, 6), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable05Binary5Chunk0_check :
    olderRequiredTable05Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False) = true := by decide
theorem olderRequiredTable05Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False olderRequiredTable05Binary5Chunk0 olderRequiredTable05Binary5Chunk0_check
def olderRequiredTable05Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 15)], [(1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 5), (1, 14)], [(2, 1), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 5), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(2, 1), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(1, 6), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 15)], [(1, 1), (1, 6), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(2, 1), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 14)], [(2, 1), (1, 6), (-2, 9), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable05Binary5Chunk1_check :
    olderRequiredTable05Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False) = true := by decide
theorem olderRequiredTable05Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False olderRequiredTable05Binary5Chunk1 olderRequiredTable05Binary5Chunk1_check
def olderRequiredTable05Binary5Certificates : List TableSupportCertificate := olderRequiredTable05Binary5Chunk0 ++ (olderRequiredTable05Binary5Chunk1)
theorem olderRequiredTable05Binary5_all_checked : ∀ c ∈ olderRequiredTable05Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False := by
  intro c hc
  simp only [olderRequiredTable05Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary5Chunk0_checked c h0
  · exact olderRequiredTable05Binary5Chunk1_checked c h1
theorem olderRequiredTable05Binary5_support_list_exact :
    olderRequiredTable05Binary5Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary5Certificates required107Support8List 8
    olderRequiredTable05Binary5_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary5Zeros olderRequiredTable05Binary5False
    olderRequiredTable05Binary5Certificates 8 (by decide) olderRequiredTable05Binary5_all_checked olderRequiredTable05Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary6Zeros : Finset (Fin 16) := {1, 6, 8, 10, 12}
def olderRequiredTable05Binary6False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 3), (1, 4)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 2), (1, 5)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 5), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 14)], [(-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 6), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 1), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 1), (1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable05Binary6Chunk0_check :
    olderRequiredTable05Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False) = true := by decide
theorem olderRequiredTable05Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False olderRequiredTable05Binary6Chunk0 olderRequiredTable05Binary6Chunk0_check
def olderRequiredTable05Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 2), (1, 4)], [(1, 6), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (1, 10)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 4), (1, 14)], [(1, 6), (1, 10), (1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 14)], [(1, 6), (-1, 8), (1, 10), (1, 12)]⟩]
theorem olderRequiredTable05Binary6Chunk1_check :
    olderRequiredTable05Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False) = true := by decide
theorem olderRequiredTable05Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False olderRequiredTable05Binary6Chunk1 olderRequiredTable05Binary6Chunk1_check
def olderRequiredTable05Binary6Certificates : List TableSupportCertificate := olderRequiredTable05Binary6Chunk0 ++ (olderRequiredTable05Binary6Chunk1)
theorem olderRequiredTable05Binary6_all_checked : ∀ c ∈ olderRequiredTable05Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False := by
  intro c hc
  simp only [olderRequiredTable05Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary6Chunk0_checked c h0
  · exact olderRequiredTable05Binary6Chunk1_checked c h1
theorem olderRequiredTable05Binary6_support_list_exact :
    olderRequiredTable05Binary6Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary6Certificates required107Support8List 8
    olderRequiredTable05Binary6_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary6Zeros olderRequiredTable05Binary6False
    olderRequiredTable05Binary6Certificates 8 (by decide) olderRequiredTable05Binary6_all_checked olderRequiredTable05Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable05Binary7Zeros : Finset (Fin 16) := {0, 7, 9, 11, 13}
def olderRequiredTable05Binary7False : Finset (Fin 16) := {2, 3, 4, 5, 14, 15}
def olderRequiredTable05Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 8}, [(1, 2), (1, 5)], [(1, 0), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 6, 9}, [(1, 3), (1, 4)], [(1, 0), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 7), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8, 9}, [(1, 3), (1, 5)], [(1, 0), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 15)], [(1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩]
theorem olderRequiredTable05Binary7Chunk0_check :
    olderRequiredTable05Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False) = true := by decide
theorem olderRequiredTable05Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable05Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False olderRequiredTable05Binary7Chunk0 olderRequiredTable05Binary7Chunk0_check
def olderRequiredTable05Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 8}, [(1, 2), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 15)], [(1, 7), (1, 11), (1, 13)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8, 9}, [(1, 5), (1, 15)], [(1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8, 9}, [(1, 3), (1, 15)], [(1, 7), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 5), (1, 15)], [(1, 0), (1, 7), (-1, 9), (1, 11), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable05Binary7Chunk1_check :
    olderRequiredTable05Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False) = true := by decide
theorem olderRequiredTable05Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable05Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False olderRequiredTable05Binary7Chunk1 olderRequiredTable05Binary7Chunk1_check
def olderRequiredTable05Binary7Certificates : List TableSupportCertificate := olderRequiredTable05Binary7Chunk0 ++ (olderRequiredTable05Binary7Chunk1)
theorem olderRequiredTable05Binary7_all_checked : ∀ c ∈ olderRequiredTable05Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False := by
  intro c hc
  simp only [olderRequiredTable05Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1
  · exact olderRequiredTable05Binary7Chunk0_checked c h0
  · exact olderRequiredTable05Binary7Chunk1_checked c h1
theorem olderRequiredTable05Binary7_support_list_exact :
    olderRequiredTable05Binary7Certificates.map TableSupportCertificate.support = required107Support8List := by rfl
theorem olderRequiredTable05Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 8 → ∃ c ∈ olderRequiredTable05Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable05Binary7Certificates required107Support8List 8
    olderRequiredTable05Binary7_support_list_exact required107_support8_coverage_check
theorem olderRequiredTable05Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    9 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable05Binary7Zeros olderRequiredTable05Binary7False
    olderRequiredTable05Binary7Certificates 8 (by decide) olderRequiredTable05Binary7_all_checked olderRequiredTable05Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable05Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    9 ≤ quboSupportSize q := by
  have h := olderRequiredTable05Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable05_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    9 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable05Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable05Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable05Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he9 he14 he15 hz0 hz6 hz8 hz10 hz13
  omega
theorem olderRequiredTable05Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he15 hz0 hz6 hz8 hz10 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable05Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he14 he15 hz1 hz7 hz9 hz11 hz12
  omega
theorem olderRequiredTable05Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 2| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he14 hz1 hz7 hz9 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable05Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he8 he9 he14 he15 hz0 hz6 hz11 hz12
  omega
theorem olderRequiredTable05Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he8 he15 hz0 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable05Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 26 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he9 he14 he15 hz1 hz7 hz8 hz10 hz13
  omega
theorem olderRequiredTable05Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 1| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable05Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he14 he15 hz0 hz7 hz8 hz10 hz12
  omega
theorem olderRequiredTable05Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 6| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he15 hz0 hz7 hz8 hz10 hz12
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable05Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 22 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he14 he15 hz1 hz6 hz9 hz11 hz13
  omega
theorem olderRequiredTable05Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he15 hz1 hz6 hz9 hz11 hz13
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable05Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 24 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he9 he14 hz1 hz6 hz8 hz10 hz12
  omega
theorem olderRequiredTable05Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 9| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he14 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    have h := hb 14 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable05Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he14 hz1 hz6 hz8 hz10 hz12
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable05Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 19 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    exact hn 8
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he9 he15 hz0 hz7 hz11 hz13
  omega
theorem olderRequiredTable05Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary7_L1_dual q hn hz hb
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
theorem olderRequiredTable05Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable05Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable05Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 3 ≤ |q 8| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he9 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    exact hn 9
  have he15 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    have h := hb 15 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable05Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he9 he15 hz0 hz7 hz11 hz13
  have ha : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  omega
theorem olderRequiredTable05Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary0Zeros] at hi
      · simp [olderRequiredTable05Binary0Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simp [olderRequiredTable05Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
      · simp [olderRequiredTable05Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simp [olderRequiredTable05Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
      · simp [olderRequiredTable05Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simp [olderRequiredTable05Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary3Zeros] at hi
      · simp [olderRequiredTable05Binary3Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simp [olderRequiredTable05Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
      · simp [olderRequiredTable05Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simp [olderRequiredTable05Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary5Zeros] at hi
      · simp [olderRequiredTable05Binary5Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simp [olderRequiredTable05Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
      · simp [olderRequiredTable05Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simp [olderRequiredTable05Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable05Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  exact h
theorem olderRequiredTable05Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable05Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable05Binary7Zeros] at hi
      · simp [olderRequiredTable05Binary7Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false false true true (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc false true false true (by decide)
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simp [olderRequiredTable05Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable05Predicate henc true true true true (by decide)
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (3 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable05_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    17 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable05Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable05Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable05_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate))
    (hw : ∀ a b c, olderRequiredTable05Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    3 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable05Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable05Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable05SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness true false false a b
def olderRequiredTable05SelectedLiteral (a b c s : Bool) : Int := (1) * bit b + (1) * bit c + (3) * bit s + (-1) * bit a * bit b + (-1) * bit a * bit c + (3) * bit a * bit s + (1) * bit b * bit c + (-3) * bit b * bit s + (-3) * bit c * bit s
def olderRequiredTable05SelectedTerms : List (QTerm 4) := [.linear (1) 1, .linear (1) 2, .linear (3) 3, .product (-1) 0 1, .product (-1) 0 2, .product (3) 0 3, .product (1) 1 2, .product (-3) 1 3, .product (-3) 2 3]
def olderRequiredTable05SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable05SelectedTerms
theorem olderRequiredTable05Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable05SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable05SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable05Selected_literal_certificate : TernaryTableCertificate olderRequiredTable05SelectedLiteral olderRequiredTable05Predicate olderRequiredTable05SelectedWitness := by decide
theorem olderRequiredTable05Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable05SelectedLiteral olderRequiredTable05Predicate olderRequiredTable05SelectedWitness := by decide
theorem olderRequiredTable05Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable05SelectedQubo)
    (fun x => if olderRequiredTable05Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable05Selected_literal_correct olderRequiredTable05Selected_unit_cost_certificate
theorem olderRequiredTable05Selected_metrics : quboSupportSize olderRequiredTable05SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable05SelectedQubo = 3 ∧
    olderRequiredTable05SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable05SelectedQubo (tableNonconstantIndex i)) = 17 := by decide
theorem olderRequiredTable05_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable05Qubo (tableNonconstantIndex i)) = 19 := by decide
theorem olderRequiredTable05_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable05Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable05Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable05Literal olderRequiredTable05Predicate olderRequiredTable05Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable05Qubo) (fun x => if olderRequiredTable05Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable05Qubo = 9 ∧ quboCoefficientBound olderRequiredTable05Qubo = 3 ∧ olderRequiredTable05Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable05Qubo (tableNonconstantIndex i)) = 19 ∧
    ternaryMinimumOneAuxiliary 121 ∧
    (∀ a b c s, olderRequiredTable05SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable05SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable05SelectedLiteral olderRequiredTable05Predicate olderRequiredTable05SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable05SelectedQubo) (fun x => if olderRequiredTable05Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable05SelectedQubo = 9 ∧ quboCoefficientBound olderRequiredTable05SelectedQubo = 3 ∧ olderRequiredTable05SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable05SelectedQubo (tableNonconstantIndex i)) = 17 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable05Predicate) →
      (∀ a b c, olderRequiredTable05Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable05Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable05SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable05SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable05SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable05_literal_correct, olderRequiredTable05_literal_certificate, olderRequiredTable05_realizes_unit_cost, olderRequiredTable05_coefficient_metrics.1,
    olderRequiredTable05_coefficient_metrics.2.1, olderRequiredTable05_coefficient_metrics.2.2, olderRequiredTable05_printed_L1, olderRequiredTable05_minimum_one_auxiliary,
    olderRequiredTable05Selected_literal_correct, olderRequiredTable05Selected_literal_certificate, olderRequiredTable05Selected_realizes_unit_cost,
    olderRequiredTable05Selected_metrics.1, olderRequiredTable05Selected_metrics.2.1, olderRequiredTable05Selected_metrics.2.2.1, olderRequiredTable05Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable05_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable05_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable05_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable05_coefficient_metrics.1, olderRequiredTable05Selected_metrics.1, olderRequiredTable05Selected_metrics.2.1, olderRequiredTable05Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
