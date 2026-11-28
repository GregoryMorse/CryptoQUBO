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
def olderRequiredTable25Binary0Zeros : Finset (Fin 16) := {2, 4, 8, 10, 13, 15}
def olderRequiredTable25Binary0False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary0Chunk0_check :
    olderRequiredTable25Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False) = true := by decide
theorem olderRequiredTable25Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False olderRequiredTable25Binary0Chunk0 olderRequiredTable25Binary0Chunk0_check
def olderRequiredTable25Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 7)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0), (1, 7)], [(1, 2), (1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary0Chunk1_check :
    olderRequiredTable25Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False) = true := by decide
theorem olderRequiredTable25Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False olderRequiredTable25Binary0Chunk1 olderRequiredTable25Binary0Chunk1_check
def olderRequiredTable25Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary0Chunk2_check :
    olderRequiredTable25Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False) = true := by decide
theorem olderRequiredTable25Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False olderRequiredTable25Binary0Chunk2 olderRequiredTable25Binary0Chunk2_check
def olderRequiredTable25Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable25Binary0Chunk3_check :
    olderRequiredTable25Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False) = true := by decide
theorem olderRequiredTable25Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False olderRequiredTable25Binary0Chunk3 olderRequiredTable25Binary0Chunk3_check
def olderRequiredTable25Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 7)], [(1, 2), (-1, 10), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 4), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary0Chunk4_check :
    olderRequiredTable25Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False) = true := by decide
theorem olderRequiredTable25Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False olderRequiredTable25Binary0Chunk4 olderRequiredTable25Binary0Chunk4_check
def olderRequiredTable25Binary0Certificates : List TableSupportCertificate := olderRequiredTable25Binary0Chunk0 ++ (olderRequiredTable25Binary0Chunk1 ++ (olderRequiredTable25Binary0Chunk2 ++ (olderRequiredTable25Binary0Chunk3 ++ (olderRequiredTable25Binary0Chunk4))))
theorem olderRequiredTable25Binary0_all_checked : ∀ c ∈ olderRequiredTable25Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False := by
  intro c hc
  simp only [olderRequiredTable25Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary0Chunk0_checked c h0
  · exact olderRequiredTable25Binary0Chunk1_checked c h1
  · exact olderRequiredTable25Binary0Chunk2_checked c h2
  · exact olderRequiredTable25Binary0Chunk3_checked c h3
  · exact olderRequiredTable25Binary0Chunk4_checked c h4
theorem olderRequiredTable25Binary0_support_list_exact :
    olderRequiredTable25Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary0Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary0_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary0Zeros olderRequiredTable25Binary0False
    olderRequiredTable25Binary0Certificates 7 (by decide) olderRequiredTable25Binary0_all_checked olderRequiredTable25Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary1Zeros : Finset (Fin 16) := {3, 5, 9, 11, 12, 14}
def olderRequiredTable25Binary1False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary1Chunk0_check :
    olderRequiredTable25Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False) = true := by decide
theorem olderRequiredTable25Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False olderRequiredTable25Binary1Chunk0 olderRequiredTable25Binary1Chunk0_check
def olderRequiredTable25Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary1Chunk1_check :
    olderRequiredTable25Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False) = true := by decide
theorem olderRequiredTable25Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False olderRequiredTable25Binary1Chunk1 olderRequiredTable25Binary1Chunk1_check
def olderRequiredTable25Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(2, 0), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(2, 0), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary1Chunk2_check :
    olderRequiredTable25Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False) = true := by decide
theorem olderRequiredTable25Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False olderRequiredTable25Binary1Chunk2 olderRequiredTable25Binary1Chunk2_check
def olderRequiredTable25Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 3), (-1, 5), (1, 9), (-1, 11), (1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary1Chunk3_check :
    olderRequiredTable25Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False) = true := by decide
theorem olderRequiredTable25Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False olderRequiredTable25Binary1Chunk3 olderRequiredTable25Binary1Chunk3_check
def olderRequiredTable25Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 6)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 6)], [(1, 3), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 7)], [(2, 3), (1, 5), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary1Chunk4_check :
    olderRequiredTable25Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False) = true := by decide
theorem olderRequiredTable25Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False olderRequiredTable25Binary1Chunk4 olderRequiredTable25Binary1Chunk4_check
def olderRequiredTable25Binary1Certificates : List TableSupportCertificate := olderRequiredTable25Binary1Chunk0 ++ (olderRequiredTable25Binary1Chunk1 ++ (olderRequiredTable25Binary1Chunk2 ++ (olderRequiredTable25Binary1Chunk3 ++ (olderRequiredTable25Binary1Chunk4))))
theorem olderRequiredTable25Binary1_all_checked : ∀ c ∈ olderRequiredTable25Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False := by
  intro c hc
  simp only [olderRequiredTable25Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary1Chunk0_checked c h0
  · exact olderRequiredTable25Binary1Chunk1_checked c h1
  · exact olderRequiredTable25Binary1Chunk2_checked c h2
  · exact olderRequiredTable25Binary1Chunk3_checked c h3
  · exact olderRequiredTable25Binary1Chunk4_checked c h4
theorem olderRequiredTable25Binary1_support_list_exact :
    olderRequiredTable25Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary1Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary1_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary1Zeros olderRequiredTable25Binary1False
    olderRequiredTable25Binary1Certificates 7 (by decide) olderRequiredTable25Binary1_all_checked olderRequiredTable25Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary2Zeros : Finset (Fin 16) := {2, 4, 9, 11, 12, 14}
def olderRequiredTable25Binary2False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 1)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary2Chunk0_check :
    olderRequiredTable25Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False) = true := by decide
theorem olderRequiredTable25Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False olderRequiredTable25Binary2Chunk0 olderRequiredTable25Binary2Chunk0_check
def olderRequiredTable25Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary2Chunk1_check :
    olderRequiredTable25Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False) = true := by decide
theorem olderRequiredTable25Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False olderRequiredTable25Binary2Chunk1 olderRequiredTable25Binary2Chunk1_check
def olderRequiredTable25Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable25Binary2Chunk2_check :
    olderRequiredTable25Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False) = true := by decide
theorem olderRequiredTable25Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False olderRequiredTable25Binary2Chunk2 olderRequiredTable25Binary2Chunk2_check
def olderRequiredTable25Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩]
theorem olderRequiredTable25Binary2Chunk3_check :
    olderRequiredTable25Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False) = true := by decide
theorem olderRequiredTable25Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False olderRequiredTable25Binary2Chunk3 olderRequiredTable25Binary2Chunk3_check
def olderRequiredTable25Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 2), (1, 4), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary2Chunk4_check :
    olderRequiredTable25Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False) = true := by decide
theorem olderRequiredTable25Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False olderRequiredTable25Binary2Chunk4 olderRequiredTable25Binary2Chunk4_check
def olderRequiredTable25Binary2Certificates : List TableSupportCertificate := olderRequiredTable25Binary2Chunk0 ++ (olderRequiredTable25Binary2Chunk1 ++ (olderRequiredTable25Binary2Chunk2 ++ (olderRequiredTable25Binary2Chunk3 ++ (olderRequiredTable25Binary2Chunk4))))
theorem olderRequiredTable25Binary2_all_checked : ∀ c ∈ olderRequiredTable25Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False := by
  intro c hc
  simp only [olderRequiredTable25Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary2Chunk0_checked c h0
  · exact olderRequiredTable25Binary2Chunk1_checked c h1
  · exact olderRequiredTable25Binary2Chunk2_checked c h2
  · exact olderRequiredTable25Binary2Chunk3_checked c h3
  · exact olderRequiredTable25Binary2Chunk4_checked c h4
theorem olderRequiredTable25Binary2_support_list_exact :
    olderRequiredTable25Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary2Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary2_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary2Zeros olderRequiredTable25Binary2False
    olderRequiredTable25Binary2Certificates 7 (by decide) olderRequiredTable25Binary2_all_checked olderRequiredTable25Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary3Zeros : Finset (Fin 16) := {3, 5, 8, 10, 13, 15}
def olderRequiredTable25Binary3False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 3), (1, 5), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary3Chunk0_check :
    olderRequiredTable25Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False) = true := by decide
theorem olderRequiredTable25Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False olderRequiredTable25Binary3Chunk0 olderRequiredTable25Binary3Chunk0_check
def olderRequiredTable25Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable25Binary3Chunk1_check :
    olderRequiredTable25Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False) = true := by decide
theorem olderRequiredTable25Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False olderRequiredTable25Binary3Chunk1 olderRequiredTable25Binary3Chunk1_check
def olderRequiredTable25Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 3), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary3Chunk2_check :
    olderRequiredTable25Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False) = true := by decide
theorem olderRequiredTable25Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False olderRequiredTable25Binary3Chunk2 olderRequiredTable25Binary3Chunk2_check
def olderRequiredTable25Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable25Binary3Chunk3_check :
    olderRequiredTable25Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False) = true := by decide
theorem olderRequiredTable25Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False olderRequiredTable25Binary3Chunk3 olderRequiredTable25Binary3Chunk3_check
def olderRequiredTable25Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 3), (1, 5), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (-1, 8), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 7)], [(1, 3), (1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 1), (1, 7)], [(1, 3), (1, 5)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary3Chunk4_check :
    olderRequiredTable25Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False) = true := by decide
theorem olderRequiredTable25Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False olderRequiredTable25Binary3Chunk4 olderRequiredTable25Binary3Chunk4_check
def olderRequiredTable25Binary3Certificates : List TableSupportCertificate := olderRequiredTable25Binary3Chunk0 ++ (olderRequiredTable25Binary3Chunk1 ++ (olderRequiredTable25Binary3Chunk2 ++ (olderRequiredTable25Binary3Chunk3 ++ (olderRequiredTable25Binary3Chunk4))))
theorem olderRequiredTable25Binary3_all_checked : ∀ c ∈ olderRequiredTable25Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False := by
  intro c hc
  simp only [olderRequiredTable25Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary3Chunk0_checked c h0
  · exact olderRequiredTable25Binary3Chunk1_checked c h1
  · exact olderRequiredTable25Binary3Chunk2_checked c h2
  · exact olderRequiredTable25Binary3Chunk3_checked c h3
  · exact olderRequiredTable25Binary3Chunk4_checked c h4
theorem olderRequiredTable25Binary3_support_list_exact :
    olderRequiredTable25Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary3Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary3_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary3Zeros olderRequiredTable25Binary3False
    olderRequiredTable25Binary3Certificates 7 (by decide) olderRequiredTable25Binary3_all_checked olderRequiredTable25Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary4Zeros : Finset (Fin 16) := {2, 5, 8, 10, 12, 14}
def olderRequiredTable25Binary4False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1)], [(1, 5), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary4Chunk0_check :
    olderRequiredTable25Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False) = true := by decide
theorem olderRequiredTable25Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False olderRequiredTable25Binary4Chunk0 olderRequiredTable25Binary4Chunk0_check
def olderRequiredTable25Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 6), (1, 13)], [(1, 2), (1, 5), (1, 8), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 7)], [(1, 5), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary4Chunk1_check :
    olderRequiredTable25Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False) = true := by decide
theorem olderRequiredTable25Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False olderRequiredTable25Binary4Chunk1 olderRequiredTable25Binary4Chunk1_check
def olderRequiredTable25Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary4Chunk2_check :
    olderRequiredTable25Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False) = true := by decide
theorem olderRequiredTable25Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False olderRequiredTable25Binary4Chunk2 olderRequiredTable25Binary4Chunk2_check
def olderRequiredTable25Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (-1, 10), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 7)], [(1, 2), (1, 5), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable25Binary4Chunk3_check :
    olderRequiredTable25Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False) = true := by decide
theorem olderRequiredTable25Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False olderRequiredTable25Binary4Chunk3 olderRequiredTable25Binary4Chunk3_check
def olderRequiredTable25Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary4Chunk4_check :
    olderRequiredTable25Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False) = true := by decide
theorem olderRequiredTable25Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False olderRequiredTable25Binary4Chunk4 olderRequiredTable25Binary4Chunk4_check
def olderRequiredTable25Binary4Certificates : List TableSupportCertificate := olderRequiredTable25Binary4Chunk0 ++ (olderRequiredTable25Binary4Chunk1 ++ (olderRequiredTable25Binary4Chunk2 ++ (olderRequiredTable25Binary4Chunk3 ++ (olderRequiredTable25Binary4Chunk4))))
theorem olderRequiredTable25Binary4_all_checked : ∀ c ∈ olderRequiredTable25Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False := by
  intro c hc
  simp only [olderRequiredTable25Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary4Chunk0_checked c h0
  · exact olderRequiredTable25Binary4Chunk1_checked c h1
  · exact olderRequiredTable25Binary4Chunk2_checked c h2
  · exact olderRequiredTable25Binary4Chunk3_checked c h3
  · exact olderRequiredTable25Binary4Chunk4_checked c h4
theorem olderRequiredTable25Binary4_support_list_exact :
    olderRequiredTable25Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary4Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary4_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary4Zeros olderRequiredTable25Binary4False
    olderRequiredTable25Binary4Certificates 7 (by decide) olderRequiredTable25Binary4_all_checked olderRequiredTable25Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary5Zeros : Finset (Fin 16) := {3, 4, 9, 11, 13, 15}
def olderRequiredTable25Binary5False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 6)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 7)], [(1, 3), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary5Chunk0_check :
    olderRequiredTable25Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False) = true := by decide
theorem olderRequiredTable25Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False olderRequiredTable25Binary5Chunk0 olderRequiredTable25Binary5Chunk0_check
def olderRequiredTable25Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 7), (1, 12)], [(1, 3), (1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable25Binary5Chunk1_check :
    olderRequiredTable25Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False) = true := by decide
theorem olderRequiredTable25Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False olderRequiredTable25Binary5Chunk1 olderRequiredTable25Binary5Chunk1_check
def olderRequiredTable25Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary5Chunk2_check :
    olderRequiredTable25Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False) = true := by decide
theorem olderRequiredTable25Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False olderRequiredTable25Binary5Chunk2 olderRequiredTable25Binary5Chunk2_check
def olderRequiredTable25Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 3), (1, 4), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩]
theorem olderRequiredTable25Binary5Chunk3_check :
    olderRequiredTable25Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False) = true := by decide
theorem olderRequiredTable25Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False olderRequiredTable25Binary5Chunk3 olderRequiredTable25Binary5Chunk3_check
def olderRequiredTable25Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 7), (1, 12)], [(1, 3), (1, 4), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 7)], [(1, 3), (-1, 11), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 7)], [(1, 3), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary5Chunk4_check :
    olderRequiredTable25Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False) = true := by decide
theorem olderRequiredTable25Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False olderRequiredTable25Binary5Chunk4 olderRequiredTable25Binary5Chunk4_check
def olderRequiredTable25Binary5Certificates : List TableSupportCertificate := olderRequiredTable25Binary5Chunk0 ++ (olderRequiredTable25Binary5Chunk1 ++ (olderRequiredTable25Binary5Chunk2 ++ (olderRequiredTable25Binary5Chunk3 ++ (olderRequiredTable25Binary5Chunk4))))
theorem olderRequiredTable25Binary5_all_checked : ∀ c ∈ olderRequiredTable25Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False := by
  intro c hc
  simp only [olderRequiredTable25Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary5Chunk0_checked c h0
  · exact olderRequiredTable25Binary5Chunk1_checked c h1
  · exact olderRequiredTable25Binary5Chunk2_checked c h2
  · exact olderRequiredTable25Binary5Chunk3_checked c h3
  · exact olderRequiredTable25Binary5Chunk4_checked c h4
theorem olderRequiredTable25Binary5_support_list_exact :
    olderRequiredTable25Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary5Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary5_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary5Zeros olderRequiredTable25Binary5False
    olderRequiredTable25Binary5Certificates 7 (by decide) olderRequiredTable25Binary5_all_checked olderRequiredTable25Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary6Zeros : Finset (Fin 16) := {3, 4, 8, 10, 12, 14}
def olderRequiredTable25Binary6False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 6)], [(1, 3), (1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 7)], [(1, 3), (-1, 10), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 6)], [(1, 3), (1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable25Binary6Chunk0_check :
    olderRequiredTable25Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False) = true := by decide
theorem olderRequiredTable25Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False olderRequiredTable25Binary6Chunk0 olderRequiredTable25Binary6Chunk0_check
def olderRequiredTable25Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 7)], [(1, 3), (1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 3), (1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0)], [(1, 3), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩]
theorem olderRequiredTable25Binary6Chunk1_check :
    olderRequiredTable25Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False) = true := by decide
theorem olderRequiredTable25Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False olderRequiredTable25Binary6Chunk1 olderRequiredTable25Binary6Chunk1_check
def olderRequiredTable25Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 4), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 7)], [(1, 3), (1, 8), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable25Binary6Chunk2_check :
    olderRequiredTable25Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False) = true := by decide
theorem olderRequiredTable25Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False olderRequiredTable25Binary6Chunk2 olderRequiredTable25Binary6Chunk2_check
def olderRequiredTable25Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 7)], [(1, 3), (1, 4), (-1, 10), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable25Binary6Chunk3_check :
    olderRequiredTable25Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False) = true := by decide
theorem olderRequiredTable25Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False olderRequiredTable25Binary6Chunk3 olderRequiredTable25Binary6Chunk3_check
def olderRequiredTable25Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderRequiredTable25Binary6Chunk4_check :
    olderRequiredTable25Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False) = true := by decide
theorem olderRequiredTable25Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False olderRequiredTable25Binary6Chunk4 olderRequiredTable25Binary6Chunk4_check
def olderRequiredTable25Binary6Certificates : List TableSupportCertificate := olderRequiredTable25Binary6Chunk0 ++ (olderRequiredTable25Binary6Chunk1 ++ (olderRequiredTable25Binary6Chunk2 ++ (olderRequiredTable25Binary6Chunk3 ++ (olderRequiredTable25Binary6Chunk4))))
theorem olderRequiredTable25Binary6_all_checked : ∀ c ∈ olderRequiredTable25Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False := by
  intro c hc
  simp only [olderRequiredTable25Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary6Chunk0_checked c h0
  · exact olderRequiredTable25Binary6Chunk1_checked c h1
  · exact olderRequiredTable25Binary6Chunk2_checked c h2
  · exact olderRequiredTable25Binary6Chunk3_checked c h3
  · exact olderRequiredTable25Binary6Chunk4_checked c h4
theorem olderRequiredTable25Binary6_support_list_exact :
    olderRequiredTable25Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary6Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary6_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary6Zeros olderRequiredTable25Binary6False
    olderRequiredTable25Binary6Certificates 7 (by decide) olderRequiredTable25Binary6_all_checked olderRequiredTable25Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable25Binary7Zeros : Finset (Fin 16) := {2, 5, 9, 11, 13, 15}
def olderRequiredTable25Binary7False : Finset (Fin 16) := {0, 1, 6, 7}
def olderRequiredTable25Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary7Chunk0_check :
    olderRequiredTable25Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False) = true := by decide
theorem olderRequiredTable25Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable25Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False olderRequiredTable25Binary7Chunk0 olderRequiredTable25Binary7Chunk0_check
def olderRequiredTable25Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable25Binary7Chunk1_check :
    olderRequiredTable25Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False) = true := by decide
theorem olderRequiredTable25Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable25Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False olderRequiredTable25Binary7Chunk1 olderRequiredTable25Binary7Chunk1_check
def olderRequiredTable25Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 6)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary7Chunk2_check :
    olderRequiredTable25Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False) = true := by decide
theorem olderRequiredTable25Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable25Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False olderRequiredTable25Binary7Chunk2 olderRequiredTable25Binary7Chunk2_check
def olderRequiredTable25Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 6)], [(1, 2), (1, 5), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 6)], [(1, 2), (-1, 11), (1, 15)]⟩]
theorem olderRequiredTable25Binary7Chunk3_check :
    olderRequiredTable25Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False) = true := by decide
theorem olderRequiredTable25Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable25Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False olderRequiredTable25Binary7Chunk3 olderRequiredTable25Binary7Chunk3_check
def olderRequiredTable25Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 7)], [(1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 1), (1, 6)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 7)], [(1, 2), (1, 5), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 6)], [(1, 2), (1, 9), (-1, 11), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable25Binary7Chunk4_check :
    olderRequiredTable25Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False) = true := by decide
theorem olderRequiredTable25Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable25Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False olderRequiredTable25Binary7Chunk4 olderRequiredTable25Binary7Chunk4_check
def olderRequiredTable25Binary7Certificates : List TableSupportCertificate := olderRequiredTable25Binary7Chunk0 ++ (olderRequiredTable25Binary7Chunk1 ++ (olderRequiredTable25Binary7Chunk2 ++ (olderRequiredTable25Binary7Chunk3 ++ (olderRequiredTable25Binary7Chunk4))))
theorem olderRequiredTable25Binary7_all_checked : ∀ c ∈ olderRequiredTable25Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False := by
  intro c hc
  simp only [olderRequiredTable25Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable25Binary7Chunk0_checked c h0
  · exact olderRequiredTable25Binary7Chunk1_checked c h1
  · exact olderRequiredTable25Binary7Chunk2_checked c h2
  · exact olderRequiredTable25Binary7Chunk3_checked c h3
  · exact olderRequiredTable25Binary7Chunk4_checked c h4
theorem olderRequiredTable25Binary7_support_list_exact :
    olderRequiredTable25Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable25Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable25Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable25Binary7Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable25Binary7_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable25Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable25Binary7Zeros olderRequiredTable25Binary7False
    olderRequiredTable25Binary7Certificates 7 (by decide) olderRequiredTable25Binary7_all_checked olderRequiredTable25Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable25Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable25Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable25_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    8 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable25Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable25Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable25Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  omega
theorem olderRequiredTable25Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable25Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz2 hz4 hz8 hz10 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable25Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable25Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable25Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable25Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he10 he11 he13 hz2 hz4 hz9 hz12 hz14
  omega
theorem olderRequiredTable25Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable25Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 7| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 hz2 hz4
  have ha : q 7 ≤ |q 7| := le_abs_self (q 7)
  omega
theorem olderRequiredTable25Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he11 he12 he13 hz3 hz5 hz8 hz10 hz15
  omega
theorem olderRequiredTable25Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable25Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 7| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he7 hz3 hz5
  have ha : q 7 ≤ |q 7| := le_abs_self (q 7)
  omega
theorem olderRequiredTable25Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he13 hz2 hz5 hz8 hz10 hz12 hz14
  omega
theorem olderRequiredTable25Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary4_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable25Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 hz2 hz5 hz8 hz10 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable25Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he11 he12 he13 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable25Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary5_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable25Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz4 hz9 hz15
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable25Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 hz3 hz4 hz8 hz10 hz12 hz14
  omega
theorem olderRequiredTable25Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary6_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable25Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable25Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 hz3 hz4 hz8 hz10 hz12 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable25Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable25Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable25Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable25Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable25Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    exact hn 11
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable25Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz2 hz5 hz9 hz15
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable25Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
    )
  exact h
theorem olderRequiredTable25Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
      · simp [olderRequiredTable25Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
    )
  exact h
theorem olderRequiredTable25Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
      · simp [olderRequiredTable25Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
    )
  exact h
theorem olderRequiredTable25Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
      · simp [olderRequiredTable25Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 7
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
    )
  exact h
theorem olderRequiredTable25Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
      · simp [olderRequiredTable25Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 7
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
    )
  exact h
theorem olderRequiredTable25Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
      · simp [olderRequiredTable25Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
    )
  exact h
theorem olderRequiredTable25Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
      · simp [olderRequiredTable25Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
    )
  exact h
theorem olderRequiredTable25Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable25Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
      · simp [olderRequiredTable25Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable25Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
    )
  exact h
theorem olderRequiredTable25Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable25Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable25Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false false false true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable25Predicate henc false true true true (by decide)
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
      · simp [olderRequiredTable25Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable25_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable25Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable25Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable25_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate))
    (hw : ∀ a b c, olderRequiredTable25Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable25Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable25Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable25SelectedWitness (a b c : Bool) : Bool := olderRequiredTable25Witness a b c
def olderRequiredTable25SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable25Literal a b c s
def olderRequiredTable25SelectedTerms : List (QTerm 4) := olderRequiredTable25Terms
def olderRequiredTable25SelectedQubo : Quadratic 4 := olderRequiredTable25Qubo
theorem olderRequiredTable25Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable25SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable25SelectedLiteral a b c s := by
  exact olderRequiredTable25_literal_correct a b c s
theorem olderRequiredTable25Selected_literal_certificate : TernaryTableCertificate olderRequiredTable25SelectedLiteral olderRequiredTable25Predicate olderRequiredTable25SelectedWitness := olderRequiredTable25_literal_certificate
theorem olderRequiredTable25Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable25SelectedLiteral olderRequiredTable25Predicate olderRequiredTable25SelectedWitness := olderRequiredTable25_unit_cost_certificate
theorem olderRequiredTable25Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable25SelectedQubo)
    (fun x => if olderRequiredTable25Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable25Selected_literal_correct olderRequiredTable25Selected_unit_cost_certificate
theorem olderRequiredTable25Selected_metrics : quboSupportSize olderRequiredTable25SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable25SelectedQubo = 2 ∧
    olderRequiredTable25SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable25SelectedQubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable25_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable25Qubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable25_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable25Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable25Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable25Literal olderRequiredTable25Predicate olderRequiredTable25Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable25Qubo) (fun x => if olderRequiredTable25Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable25Qubo = 8 ∧ quboCoefficientBound olderRequiredTable25Qubo = 2 ∧ olderRequiredTable25Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable25Qubo (tableNonconstantIndex i)) = 11 ∧
    ternaryMinimumOneAuxiliary 246 ∧
    (∀ a b c s, olderRequiredTable25SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable25SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable25SelectedLiteral olderRequiredTable25Predicate olderRequiredTable25SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable25SelectedQubo) (fun x => if olderRequiredTable25Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable25SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable25SelectedQubo = 2 ∧ olderRequiredTable25SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable25SelectedQubo (tableNonconstantIndex i)) = 11 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable25Predicate) →
      (∀ a b c, olderRequiredTable25Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable25Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable25SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable25SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable25SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable25_literal_correct, olderRequiredTable25_literal_certificate, olderRequiredTable25_realizes_unit_cost, olderRequiredTable25_coefficient_metrics.1,
    olderRequiredTable25_coefficient_metrics.2.1, olderRequiredTable25_coefficient_metrics.2.2, olderRequiredTable25_printed_L1, olderRequiredTable25_minimum_one_auxiliary,
    olderRequiredTable25Selected_literal_correct, olderRequiredTable25Selected_literal_certificate, olderRequiredTable25Selected_realizes_unit_cost,
    olderRequiredTable25Selected_metrics.1, olderRequiredTable25Selected_metrics.2.1, olderRequiredTable25Selected_metrics.2.2.1, olderRequiredTable25Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable25_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable25_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable25_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable25_coefficient_metrics.1, olderRequiredTable25Selected_metrics.1, olderRequiredTable25Selected_metrics.2.1, olderRequiredTable25Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
