module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
public import CryptoQUBO.OlderRequiredTable14BinaryOptimality
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable22Binary0Zeros : Finset (Fin 16) := {0, 2, 6, 10, 13, 15}
def olderRequiredTable22Binary0False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 4), (1, 8)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 9)], [(1, 2), (-1, 6), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 5)], [(1, 2), (-1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary0Chunk0_check :
    olderRequiredTable22Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False) = true := by decide
theorem olderRequiredTable22Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False olderRequiredTable22Binary0Chunk0 olderRequiredTable22Binary0Chunk0_check
def olderRequiredTable22Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 4), (1, 8), (1, 14)], [(1, 0), (-1, 2), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable22Binary0Chunk1_check :
    olderRequiredTable22Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False) = true := by decide
theorem olderRequiredTable22Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False olderRequiredTable22Binary0Chunk1 olderRequiredTable22Binary0Chunk1_check
def olderRequiredTable22Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 5), (1, 8), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary0Chunk2_check :
    olderRequiredTable22Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False) = true := by decide
theorem olderRequiredTable22Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False olderRequiredTable22Binary0Chunk2 olderRequiredTable22Binary0Chunk2_check
def olderRequiredTable22Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 4)], [(-1, 2), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary0Chunk3_check :
    olderRequiredTable22Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False) = true := by decide
theorem olderRequiredTable22Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False olderRequiredTable22Binary0Chunk3 olderRequiredTable22Binary0Chunk3_check
def olderRequiredTable22Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(-1, 0), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary0Chunk4_check :
    olderRequiredTable22Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False) = true := by decide
theorem olderRequiredTable22Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False olderRequiredTable22Binary0Chunk4 olderRequiredTable22Binary0Chunk4_check
def olderRequiredTable22Binary0Certificates : List TableSupportCertificate := olderRequiredTable22Binary0Chunk0 ++ (olderRequiredTable22Binary0Chunk1 ++ (olderRequiredTable22Binary0Chunk2 ++ (olderRequiredTable22Binary0Chunk3 ++ (olderRequiredTable22Binary0Chunk4))))
theorem olderRequiredTable22Binary0_all_checked : ∀ c ∈ olderRequiredTable22Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False := by
  intro c hc
  simp only [olderRequiredTable22Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary0Chunk0_checked c h0
  · exact olderRequiredTable22Binary0Chunk1_checked c h1
  · exact olderRequiredTable22Binary0Chunk2_checked c h2
  · exact olderRequiredTable22Binary0Chunk3_checked c h3
  · exact olderRequiredTable22Binary0Chunk4_checked c h4
theorem olderRequiredTable22Binary0_support_list_exact :
    olderRequiredTable22Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary0Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary0_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary0Zeros olderRequiredTable22Binary0False
    olderRequiredTable22Binary0Certificates 7 (by decide) olderRequiredTable22Binary0_all_checked olderRequiredTable22Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary1Zeros : Finset (Fin 16) := {1, 3, 7, 11, 12, 14}
def olderRequiredTable22Binary1False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 3), (-1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary1Chunk0_check :
    olderRequiredTable22Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False) = true := by decide
theorem olderRequiredTable22Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False olderRequiredTable22Binary1Chunk0 olderRequiredTable22Binary1Chunk0_check
def olderRequiredTable22Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 4), (1, 8), (1, 15)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩]
theorem olderRequiredTable22Binary1Chunk1_check :
    olderRequiredTable22Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False) = true := by decide
theorem olderRequiredTable22Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False olderRequiredTable22Binary1Chunk1 olderRequiredTable22Binary1Chunk1_check
def olderRequiredTable22Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 9)], [(-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary1Chunk2_check :
    olderRequiredTable22Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False) = true := by decide
theorem olderRequiredTable22Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False olderRequiredTable22Binary1Chunk2 olderRequiredTable22Binary1Chunk2_check
def olderRequiredTable22Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 5)], [(-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩]
theorem olderRequiredTable22Binary1Chunk3_check :
    olderRequiredTable22Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False) = true := by decide
theorem olderRequiredTable22Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False olderRequiredTable22Binary1Chunk3 olderRequiredTable22Binary1Chunk3_check
def olderRequiredTable22Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 5)], [(1, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(2, 1), (-2, 3), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary1Chunk4_check :
    olderRequiredTable22Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False) = true := by decide
theorem olderRequiredTable22Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False olderRequiredTable22Binary1Chunk4 olderRequiredTable22Binary1Chunk4_check
def olderRequiredTable22Binary1Certificates : List TableSupportCertificate := olderRequiredTable22Binary1Chunk0 ++ (olderRequiredTable22Binary1Chunk1 ++ (olderRequiredTable22Binary1Chunk2 ++ (olderRequiredTable22Binary1Chunk3 ++ (olderRequiredTable22Binary1Chunk4))))
theorem olderRequiredTable22Binary1_all_checked : ∀ c ∈ olderRequiredTable22Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False := by
  intro c hc
  simp only [olderRequiredTable22Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary1Chunk0_checked c h0
  · exact olderRequiredTable22Binary1Chunk1_checked c h1
  · exact olderRequiredTable22Binary1Chunk2_checked c h2
  · exact olderRequiredTable22Binary1Chunk3_checked c h3
  · exact olderRequiredTable22Binary1Chunk4_checked c h4
theorem olderRequiredTable22Binary1_support_list_exact :
    olderRequiredTable22Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary1Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary1_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary1Zeros olderRequiredTable22Binary1False
    olderRequiredTable22Binary1Certificates 7 (by decide) olderRequiredTable22Binary1_all_checked olderRequiredTable22Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary2Zeros : Finset (Fin 16) := {0, 2, 6, 11, 12, 14}
def olderRequiredTable22Binary2False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary2Chunk0_check :
    olderRequiredTable22Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False) = true := by decide
theorem olderRequiredTable22Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False olderRequiredTable22Binary2Chunk0 olderRequiredTable22Binary2Chunk0_check
def olderRequiredTable22Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 8)], [(1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 0), (-1, 2), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 4), (1, 7), (1, 8)], [(2, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable22Binary2Chunk1_check :
    olderRequiredTable22Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False) = true := by decide
theorem olderRequiredTable22Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False olderRequiredTable22Binary2Chunk1 olderRequiredTable22Binary2Chunk1_check
def olderRequiredTable22Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 9)], [(1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 3), (1, 4), (1, 8)], [(1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 9)], [(-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 9)], [(-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 9)], [(-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary2Chunk2_check :
    olderRequiredTable22Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False) = true := by decide
theorem olderRequiredTable22Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False olderRequiredTable22Binary2Chunk2 olderRequiredTable22Binary2Chunk2_check
def olderRequiredTable22Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary2Chunk3_check :
    olderRequiredTable22Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False) = true := by decide
theorem olderRequiredTable22Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False olderRequiredTable22Binary2Chunk3 olderRequiredTable22Binary2Chunk3_check
def olderRequiredTable22Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 2), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary2Chunk4_check :
    olderRequiredTable22Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False) = true := by decide
theorem olderRequiredTable22Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False olderRequiredTable22Binary2Chunk4 olderRequiredTable22Binary2Chunk4_check
def olderRequiredTable22Binary2Certificates : List TableSupportCertificate := olderRequiredTable22Binary2Chunk0 ++ (olderRequiredTable22Binary2Chunk1 ++ (olderRequiredTable22Binary2Chunk2 ++ (olderRequiredTable22Binary2Chunk3 ++ (olderRequiredTable22Binary2Chunk4))))
theorem olderRequiredTable22Binary2_all_checked : ∀ c ∈ olderRequiredTable22Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False := by
  intro c hc
  simp only [olderRequiredTable22Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary2Chunk0_checked c h0
  · exact olderRequiredTable22Binary2Chunk1_checked c h1
  · exact olderRequiredTable22Binary2Chunk2_checked c h2
  · exact olderRequiredTable22Binary2Chunk3_checked c h3
  · exact olderRequiredTable22Binary2Chunk4_checked c h4
theorem olderRequiredTable22Binary2_support_list_exact :
    olderRequiredTable22Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary2Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary2_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary2Zeros olderRequiredTable22Binary2False
    olderRequiredTable22Binary2Certificates 7 (by decide) olderRequiredTable22Binary2_all_checked olderRequiredTable22Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary3Zeros : Finset (Fin 16) := {1, 3, 7, 10, 13, 15}
def olderRequiredTable22Binary3False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 4)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary3Chunk0_check :
    olderRequiredTable22Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False) = true := by decide
theorem olderRequiredTable22Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False olderRequiredTable22Binary3Chunk0 olderRequiredTable22Binary3Chunk0_check
def olderRequiredTable22Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 4), (1, 6), (1, 8)], [(1, 1), (-1, 3), (2, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩]
theorem olderRequiredTable22Binary3Chunk1_check :
    olderRequiredTable22Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False) = true := by decide
theorem olderRequiredTable22Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False olderRequiredTable22Binary3Chunk1 olderRequiredTable22Binary3Chunk1_check
def olderRequiredTable22Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 5), (1, 9)], [(2, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary3Chunk2_check :
    olderRequiredTable22Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False) = true := by decide
theorem olderRequiredTable22Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False olderRequiredTable22Binary3Chunk2 olderRequiredTable22Binary3Chunk2_check
def olderRequiredTable22Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 4)], [(-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩]
theorem olderRequiredTable22Binary3Chunk3_check :
    olderRequiredTable22Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False) = true := by decide
theorem olderRequiredTable22Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False olderRequiredTable22Binary3Chunk3 olderRequiredTable22Binary3Chunk3_check
def olderRequiredTable22Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 3), (-1, 7), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 5)], [(1, 1), (-1, 3), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 3), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 5)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary3Chunk4_check :
    olderRequiredTable22Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False) = true := by decide
theorem olderRequiredTable22Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False olderRequiredTable22Binary3Chunk4 olderRequiredTable22Binary3Chunk4_check
def olderRequiredTable22Binary3Certificates : List TableSupportCertificate := olderRequiredTable22Binary3Chunk0 ++ (olderRequiredTable22Binary3Chunk1 ++ (olderRequiredTable22Binary3Chunk2 ++ (olderRequiredTable22Binary3Chunk3 ++ (olderRequiredTable22Binary3Chunk4))))
theorem olderRequiredTable22Binary3_all_checked : ∀ c ∈ olderRequiredTable22Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False := by
  intro c hc
  simp only [olderRequiredTable22Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary3Chunk0_checked c h0
  · exact olderRequiredTable22Binary3Chunk1_checked c h1
  · exact olderRequiredTable22Binary3Chunk2_checked c h2
  · exact olderRequiredTable22Binary3Chunk3_checked c h3
  · exact olderRequiredTable22Binary3Chunk4_checked c h4
theorem olderRequiredTable22Binary3_support_list_exact :
    olderRequiredTable22Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary3Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary3_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary3Zeros olderRequiredTable22Binary3False
    olderRequiredTable22Binary3Certificates 7 (by decide) olderRequiredTable22Binary3_all_checked olderRequiredTable22Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary4Zeros : Finset (Fin 16) := {0, 2, 7, 10, 12, 14}
def olderRequiredTable22Binary4False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary4Chunk0_check :
    olderRequiredTable22Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False) = true := by decide
theorem olderRequiredTable22Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False olderRequiredTable22Binary4Chunk0 olderRequiredTable22Binary4Chunk0_check
def olderRequiredTable22Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 8)], [(1, 0), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 2), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 4), (1, 8), (1, 11)], [(1, 7), (2, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary4Chunk1_check :
    olderRequiredTable22Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False) = true := by decide
theorem olderRequiredTable22Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False olderRequiredTable22Binary4Chunk1 olderRequiredTable22Binary4Chunk1_check
def olderRequiredTable22Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 5), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 8)], [(1, 0), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 8)], [(1, 0), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 0), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7), (1, 10), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary4Chunk2_check :
    olderRequiredTable22Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False) = true := by decide
theorem olderRequiredTable22Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False olderRequiredTable22Binary4Chunk2 olderRequiredTable22Binary4Chunk2_check
def olderRequiredTable22Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 5)], [(-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 5)], [(-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary4Chunk3_check :
    olderRequiredTable22Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False) = true := by decide
theorem olderRequiredTable22Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False olderRequiredTable22Binary4Chunk3 olderRequiredTable22Binary4Chunk3_check
def olderRequiredTable22Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 5)], [(-1, 2), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary4Chunk4_check :
    olderRequiredTable22Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False) = true := by decide
theorem olderRequiredTable22Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False olderRequiredTable22Binary4Chunk4 olderRequiredTable22Binary4Chunk4_check
def olderRequiredTable22Binary4Certificates : List TableSupportCertificate := olderRequiredTable22Binary4Chunk0 ++ (olderRequiredTable22Binary4Chunk1 ++ (olderRequiredTable22Binary4Chunk2 ++ (olderRequiredTable22Binary4Chunk3 ++ (olderRequiredTable22Binary4Chunk4))))
theorem olderRequiredTable22Binary4_all_checked : ∀ c ∈ olderRequiredTable22Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False := by
  intro c hc
  simp only [olderRequiredTable22Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary4Chunk0_checked c h0
  · exact olderRequiredTable22Binary4Chunk1_checked c h1
  · exact olderRequiredTable22Binary4Chunk2_checked c h2
  · exact olderRequiredTable22Binary4Chunk3_checked c h3
  · exact olderRequiredTable22Binary4Chunk4_checked c h4
theorem olderRequiredTable22Binary4_support_list_exact :
    olderRequiredTable22Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary4Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary4_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary4Zeros olderRequiredTable22Binary4False
    olderRequiredTable22Binary4Certificates 7 (by decide) olderRequiredTable22Binary4_all_checked olderRequiredTable22Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary5Zeros : Finset (Fin 16) := {1, 3, 6, 11, 13, 15}
def olderRequiredTable22Binary5False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 5)], [(1, 3), (-1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 5)], [(1, 3), (-1, 11), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary5Chunk0_check :
    olderRequiredTable22Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False) = true := by decide
theorem olderRequiredTable22Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False olderRequiredTable22Binary5Chunk0 olderRequiredTable22Binary5Chunk0_check
def olderRequiredTable22Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 4), (1, 8)], [(1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 5), (1, 8)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 5)], [(1, 1), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable22Binary5Chunk1_check :
    olderRequiredTable22Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False) = true := by decide
theorem olderRequiredTable22Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False olderRequiredTable22Binary5Chunk1 olderRequiredTable22Binary5Chunk1_check
def olderRequiredTable22Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 3), (-1, 11), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary5Chunk2_check :
    olderRequiredTable22Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False) = true := by decide
theorem olderRequiredTable22Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False olderRequiredTable22Binary5Chunk2 olderRequiredTable22Binary5Chunk2_check
def olderRequiredTable22Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 9)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 4)], [(-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩]
theorem olderRequiredTable22Binary5Chunk3_check :
    olderRequiredTable22Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False) = true := by decide
theorem olderRequiredTable22Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False olderRequiredTable22Binary5Chunk3 olderRequiredTable22Binary5Chunk3_check
def olderRequiredTable22Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 5), (1, 8), (1, 9)], [(1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(-1, 1), (1, 3), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (-1, 3), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 3), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 1), (1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary5Chunk4_check :
    olderRequiredTable22Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False) = true := by decide
theorem olderRequiredTable22Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False olderRequiredTable22Binary5Chunk4 olderRequiredTable22Binary5Chunk4_check
def olderRequiredTable22Binary5Certificates : List TableSupportCertificate := olderRequiredTable22Binary5Chunk0 ++ (olderRequiredTable22Binary5Chunk1 ++ (olderRequiredTable22Binary5Chunk2 ++ (olderRequiredTable22Binary5Chunk3 ++ (olderRequiredTable22Binary5Chunk4))))
theorem olderRequiredTable22Binary5_all_checked : ∀ c ∈ olderRequiredTable22Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False := by
  intro c hc
  simp only [olderRequiredTable22Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary5Chunk0_checked c h0
  · exact olderRequiredTable22Binary5Chunk1_checked c h1
  · exact olderRequiredTable22Binary5Chunk2_checked c h2
  · exact olderRequiredTable22Binary5Chunk3_checked c h3
  · exact olderRequiredTable22Binary5Chunk4_checked c h4
theorem olderRequiredTable22Binary5_support_list_exact :
    olderRequiredTable22Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary5Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary5_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary5Zeros olderRequiredTable22Binary5False
    olderRequiredTable22Binary5Certificates 7 (by decide) olderRequiredTable22Binary5_all_checked olderRequiredTable22Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary6Zeros : Finset (Fin 16) := {1, 3, 6, 10, 12, 14}
def olderRequiredTable22Binary6False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 5)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary6Chunk0_check :
    olderRequiredTable22Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False) = true := by decide
theorem olderRequiredTable22Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False olderRequiredTable22Binary6Chunk0 olderRequiredTable22Binary6Chunk0_check
def olderRequiredTable22Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 4), (1, 8)], [(1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 4)], [(1, 1), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 5), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩]
theorem olderRequiredTable22Binary6Chunk1_check :
    olderRequiredTable22Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False) = true := by decide
theorem olderRequiredTable22Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False olderRequiredTable22Binary6Chunk1 olderRequiredTable22Binary6Chunk1_check
def olderRequiredTable22Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 4), (1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 4)], [(1, 1), (-1, 3), (1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4), (1, 9)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 1)]⟩]
theorem olderRequiredTable22Binary6Chunk2_check :
    olderRequiredTable22Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False) = true := by decide
theorem olderRequiredTable22Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False olderRequiredTable22Binary6Chunk2 olderRequiredTable22Binary6Chunk2_check
def olderRequiredTable22Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 6)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(2, 4), (1, 9)], [(1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 5), (2, 8)], [(2, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 12)]⟩]
theorem olderRequiredTable22Binary6Chunk3_check :
    olderRequiredTable22Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False) = true := by decide
theorem olderRequiredTable22Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False olderRequiredTable22Binary6Chunk3 olderRequiredTable22Binary6Chunk3_check
def olderRequiredTable22Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 4), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 5), (2, 8)], [(1, 1), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(2, 8)], [(1, 1), (-1, 3), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 5)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 6), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 12)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(2, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable22Binary6Chunk4_check :
    olderRequiredTable22Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False) = true := by decide
theorem olderRequiredTable22Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False olderRequiredTable22Binary6Chunk4 olderRequiredTable22Binary6Chunk4_check
def olderRequiredTable22Binary6Certificates : List TableSupportCertificate := olderRequiredTable22Binary6Chunk0 ++ (olderRequiredTable22Binary6Chunk1 ++ (olderRequiredTable22Binary6Chunk2 ++ (olderRequiredTable22Binary6Chunk3 ++ (olderRequiredTable22Binary6Chunk4))))
theorem olderRequiredTable22Binary6_all_checked : ∀ c ∈ olderRequiredTable22Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False := by
  intro c hc
  simp only [olderRequiredTable22Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary6Chunk0_checked c h0
  · exact olderRequiredTable22Binary6Chunk1_checked c h1
  · exact olderRequiredTable22Binary6Chunk2_checked c h2
  · exact olderRequiredTable22Binary6Chunk3_checked c h3
  · exact olderRequiredTable22Binary6Chunk4_checked c h4
theorem olderRequiredTable22Binary6_support_list_exact :
    olderRequiredTable22Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary6Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary6_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary6Zeros olderRequiredTable22Binary6False
    olderRequiredTable22Binary6Certificates 7 (by decide) olderRequiredTable22Binary6_all_checked olderRequiredTable22Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable22Binary7Zeros : Finset (Fin 16) := {0, 2, 7, 11, 13, 15}
def olderRequiredTable22Binary7False : Finset (Fin 16) := {4, 5, 8, 9}
def olderRequiredTable22Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 4), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 5), (1, 8)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary7Chunk0_check :
    olderRequiredTable22Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False) = true := by decide
theorem olderRequiredTable22Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable22Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False olderRequiredTable22Binary7Chunk0 olderRequiredTable22Binary7Chunk0_check
def olderRequiredTable22Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 4), (1, 8)], [(1, 0), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 4)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 3), (1, 5), (1, 8)], [(1, 0), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary7Chunk1_check :
    olderRequiredTable22Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False) = true := by decide
theorem olderRequiredTable22Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable22Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False olderRequiredTable22Binary7Chunk1 olderRequiredTable22Binary7Chunk1_check
def olderRequiredTable22Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 3), (1, 4), (1, 9)], [(1, 0), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 3), (1, 5), (1, 8)], [(1, 0), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 5)], [(1, 0), (-1, 2), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 0), (-1, 2), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable22Binary7Chunk2_check :
    olderRequiredTable22Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False) = true := by decide
theorem olderRequiredTable22Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable22Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False olderRequiredTable22Binary7Chunk2 olderRequiredTable22Binary7Chunk2_check
def olderRequiredTable22Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 4), (1, 9)], [(1, 0), (1, 13)]⟩]
theorem olderRequiredTable22Binary7Chunk3_check :
    olderRequiredTable22Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False) = true := by decide
theorem olderRequiredTable22Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable22Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False olderRequiredTable22Binary7Chunk3 olderRequiredTable22Binary7Chunk3_check
def olderRequiredTable22Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 5)], [(1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 0), (-1, 2), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 5), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 5)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 4)], [(1, 0)]⟩]
theorem olderRequiredTable22Binary7Chunk4_check :
    olderRequiredTable22Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False) = true := by decide
theorem olderRequiredTable22Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable22Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False olderRequiredTable22Binary7Chunk4 olderRequiredTable22Binary7Chunk4_check
def olderRequiredTable22Binary7Certificates : List TableSupportCertificate := olderRequiredTable22Binary7Chunk0 ++ (olderRequiredTable22Binary7Chunk1 ++ (olderRequiredTable22Binary7Chunk2 ++ (olderRequiredTable22Binary7Chunk3 ++ (olderRequiredTable22Binary7Chunk4))))
theorem olderRequiredTable22Binary7_all_checked : ∀ c ∈ olderRequiredTable22Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False := by
  intro c hc
  simp only [olderRequiredTable22Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable22Binary7Chunk0_checked c h0
  · exact olderRequiredTable22Binary7Chunk1_checked c h1
  · exact olderRequiredTable22Binary7Chunk2_checked c h2
  · exact olderRequiredTable22Binary7Chunk3_checked c h3
  · exact olderRequiredTable22Binary7Chunk4_checked c h4
theorem olderRequiredTable22Binary7_support_list_exact :
    olderRequiredTable22Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable22Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable22Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable22Binary7Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable22Binary7_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable22Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable22Binary7Zeros olderRequiredTable22Binary7False
    olderRequiredTable22Binary7Certificates 7 (by decide) olderRequiredTable22Binary7_all_checked olderRequiredTable22Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable22Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable22Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable22_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    8 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable22Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable22Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable22Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he8 he9 he14 he15 hz0 hz2 hz6 hz10 hz13
  omega
theorem olderRequiredTable22Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable22Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he9 he14 hz0 hz2 hz6 hz10 hz13
  have ha : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  omega
theorem olderRequiredTable22Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he5 he8 he9 he14 he15 hz1 hz3 hz7 hz11 hz12
  omega
theorem olderRequiredTable22Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary1_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable22Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 he15 hz1 hz3 hz7 hz11 hz12
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable22Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he8 he9 he14 he15 hz0 hz2 hz6 hz11 hz12
  omega
theorem olderRequiredTable22Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable22Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 4| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 hz0 hz12
  have ha : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  omega
theorem olderRequiredTable22Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he9 he14 he15 hz1 hz3 hz7 hz10 hz13
  omega
theorem olderRequiredTable22Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable22Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 1| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz7 hz10 hz13
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable22Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he14 he15 hz0 hz2 hz7 hz10 hz12
  omega
theorem olderRequiredTable22Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable22Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 4| := by
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he4 he8 hz0 hz12
  have ha : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  omega
theorem olderRequiredTable22Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he9 he14 he15 hz1 hz3 hz6 hz11 hz13
  omega
theorem olderRequiredTable22Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable22Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he14 hz1 hz3 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable22Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he4 he5 he8 he9 he14 hz1 hz3 hz6 hz10 hz12
  omega
theorem olderRequiredTable22Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary6_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable22Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he2 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    exact hn 2
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable22Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he14 hz1 hz6 hz10 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable22Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he3 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    exact hn 3
  have he4 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 4 := by
    have h := hb 4 (by decide)
    omega
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he5 he8 he9 he15 hz0 hz2 hz7 hz11 hz13
  omega
theorem olderRequiredTable22Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable22Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable22Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable22Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he5 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    have h := hb 5 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable22Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he5 he9 he15 hz0 hz2 hz7 hz11 hz13
  have ha : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  omega
theorem olderRequiredTable22Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
    )
  exact h
theorem olderRequiredTable22Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
      · simp [olderRequiredTable22Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
    )
  exact h
theorem olderRequiredTable22Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
      · simp [olderRequiredTable22Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
    )
  exact h
theorem olderRequiredTable22Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
      · simp [olderRequiredTable22Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 4
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
    )
  exact h
theorem olderRequiredTable22Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
      · simp [olderRequiredTable22Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 1
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
    )
  exact h
theorem olderRequiredTable22Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
      · simp [olderRequiredTable22Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 4
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
    )
  exact h
theorem olderRequiredTable22Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
      · simp [olderRequiredTable22Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
    )
  exact h
theorem olderRequiredTable22Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable22Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
      · simp [olderRequiredTable22Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable22Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
    )
  exact h
theorem olderRequiredTable22Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable22Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable22Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc false true false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable22Predicate henc true false false true (by decide)
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
      · simp [olderRequiredTable22Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable22_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable22Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable22Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable22_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate))
    (hw : ∀ a b c, olderRequiredTable22Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable22Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable22Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable22SelectedWitness (a b c : Bool) : Bool := olderRequiredTable22Witness a b c
def olderRequiredTable22SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable22Literal a b c s
def olderRequiredTable22SelectedTerms : List (QTerm 4) := olderRequiredTable22Terms
def olderRequiredTable22SelectedQubo : Quadratic 4 := olderRequiredTable22Qubo
theorem olderRequiredTable22Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable22SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable22SelectedLiteral a b c s := by
  exact olderRequiredTable22_literal_correct a b c s
theorem olderRequiredTable22Selected_literal_certificate : TernaryTableCertificate olderRequiredTable22SelectedLiteral olderRequiredTable22Predicate olderRequiredTable22SelectedWitness := olderRequiredTable22_literal_certificate
theorem olderRequiredTable22Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable22SelectedLiteral olderRequiredTable22Predicate olderRequiredTable22SelectedWitness := olderRequiredTable22_unit_cost_certificate
theorem olderRequiredTable22Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable22SelectedQubo)
    (fun x => if olderRequiredTable22Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable22Selected_literal_correct olderRequiredTable22Selected_unit_cost_certificate
theorem olderRequiredTable22Selected_metrics : quboSupportSize olderRequiredTable22SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable22SelectedQubo = 2 ∧
    olderRequiredTable22SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable22SelectedQubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable22_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable22Qubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable22_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable22Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable22Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable22Literal olderRequiredTable22Predicate olderRequiredTable22Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable22Qubo) (fun x => if olderRequiredTable22Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable22Qubo = 8 ∧ quboCoefficientBound olderRequiredTable22Qubo = 2 ∧ olderRequiredTable22Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable22Qubo (tableNonconstantIndex i)) = 12 ∧
    ternaryMinimumOneAuxiliary 235 ∧
    (∀ a b c s, olderRequiredTable22SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable22SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable22SelectedLiteral olderRequiredTable22Predicate olderRequiredTable22SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable22SelectedQubo) (fun x => if olderRequiredTable22Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable22SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable22SelectedQubo = 2 ∧ olderRequiredTable22SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable22SelectedQubo (tableNonconstantIndex i)) = 12 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable22Predicate) →
      (∀ a b c, olderRequiredTable22Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable22Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable22SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable22SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable22SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable22_literal_correct, olderRequiredTable22_literal_certificate, olderRequiredTable22_realizes_unit_cost, olderRequiredTable22_coefficient_metrics.1,
    olderRequiredTable22_coefficient_metrics.2.1, olderRequiredTable22_coefficient_metrics.2.2, olderRequiredTable22_printed_L1, olderRequiredTable22_minimum_one_auxiliary,
    olderRequiredTable22Selected_literal_correct, olderRequiredTable22Selected_literal_certificate, olderRequiredTable22Selected_realizes_unit_cost,
    olderRequiredTable22Selected_metrics.1, olderRequiredTable22Selected_metrics.2.1, olderRequiredTable22Selected_metrics.2.2.1, olderRequiredTable22Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable22_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable22_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable22_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable22_coefficient_metrics.1, olderRequiredTable22Selected_metrics.1, olderRequiredTable22Selected_metrics.2.1, olderRequiredTable22Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
