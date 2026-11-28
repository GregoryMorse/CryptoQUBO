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
def olderRequiredTable19Binary0Zeros : Finset (Fin 16) := {2, 4, 6, 8, 13, 15}
def olderRequiredTable19Binary0False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 10)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 10)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 10)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 10)], [(-1, 4), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary0Chunk0_check :
    olderRequiredTable19Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False) = true := by decide
theorem olderRequiredTable19Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False olderRequiredTable19Binary0Chunk0 olderRequiredTable19Binary0Chunk0_check
def olderRequiredTable19Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 11)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 11)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 2), (1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary0Chunk1_check :
    olderRequiredTable19Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False) = true := by decide
theorem olderRequiredTable19Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False olderRequiredTable19Binary0Chunk1 olderRequiredTable19Binary0Chunk1_check
def olderRequiredTable19Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary0Chunk2_check :
    olderRequiredTable19Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False) = true := by decide
theorem olderRequiredTable19Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False olderRequiredTable19Binary0Chunk2 olderRequiredTable19Binary0Chunk2_check
def olderRequiredTable19Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 11)], [(1, 2), (-1, 6), (1, 15)]⟩]
theorem olderRequiredTable19Binary0Chunk3_check :
    olderRequiredTable19Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False) = true := by decide
theorem olderRequiredTable19Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False olderRequiredTable19Binary0Chunk3 olderRequiredTable19Binary0Chunk3_check
def olderRequiredTable19Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary0Chunk4_check :
    olderRequiredTable19Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False) = true := by decide
theorem olderRequiredTable19Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False olderRequiredTable19Binary0Chunk4 olderRequiredTable19Binary0Chunk4_check
def olderRequiredTable19Binary0Certificates : List TableSupportCertificate := olderRequiredTable19Binary0Chunk0 ++ (olderRequiredTable19Binary0Chunk1 ++ (olderRequiredTable19Binary0Chunk2 ++ (olderRequiredTable19Binary0Chunk3 ++ (olderRequiredTable19Binary0Chunk4))))
theorem olderRequiredTable19Binary0_all_checked : ∀ c ∈ olderRequiredTable19Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False := by
  intro c hc
  simp only [olderRequiredTable19Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary0Chunk0_checked c h0
  · exact olderRequiredTable19Binary0Chunk1_checked c h1
  · exact olderRequiredTable19Binary0Chunk2_checked c h2
  · exact olderRequiredTable19Binary0Chunk3_checked c h3
  · exact olderRequiredTable19Binary0Chunk4_checked c h4
theorem olderRequiredTable19Binary0_support_list_exact :
    olderRequiredTable19Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary0Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary0_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary0Zeros olderRequiredTable19Binary0False
    olderRequiredTable19Binary0Certificates 7 (by decide) olderRequiredTable19Binary0_all_checked olderRequiredTable19Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary1Zeros : Finset (Fin 16) := {3, 5, 7, 9, 12, 14}
def olderRequiredTable19Binary1False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 10)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary1Chunk0_check :
    olderRequiredTable19Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False) = true := by decide
theorem olderRequiredTable19Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False olderRequiredTable19Binary1Chunk0 olderRequiredTable19Binary1Chunk0_check
def olderRequiredTable19Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 10)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary1Chunk1_check :
    olderRequiredTable19Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False) = true := by decide
theorem olderRequiredTable19Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False olderRequiredTable19Binary1Chunk1 olderRequiredTable19Binary1Chunk1_check
def olderRequiredTable19Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(2, 0), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(2, 0), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 9), (1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary1Chunk2_check :
    olderRequiredTable19Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False) = true := by decide
theorem olderRequiredTable19Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False olderRequiredTable19Binary1Chunk2 olderRequiredTable19Binary1Chunk2_check
def olderRequiredTable19Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 11)], [(2, 3), (-1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(2, 0), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 10)], [(1, 3), (-1, 7), (1, 14)]⟩]
theorem olderRequiredTable19Binary1Chunk3_check :
    olderRequiredTable19Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False) = true := by decide
theorem olderRequiredTable19Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False olderRequiredTable19Binary1Chunk3 olderRequiredTable19Binary1Chunk3_check
def olderRequiredTable19Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 11)], [(2, 3), (1, 5), (-1, 7), (-1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(2, 1), (1, 11)], [(2, 3), (1, 5), (-1, 7), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary1Chunk4_check :
    olderRequiredTable19Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False) = true := by decide
theorem olderRequiredTable19Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False olderRequiredTable19Binary1Chunk4 olderRequiredTable19Binary1Chunk4_check
def olderRequiredTable19Binary1Certificates : List TableSupportCertificate := olderRequiredTable19Binary1Chunk0 ++ (olderRequiredTable19Binary1Chunk1 ++ (olderRequiredTable19Binary1Chunk2 ++ (olderRequiredTable19Binary1Chunk3 ++ (olderRequiredTable19Binary1Chunk4))))
theorem olderRequiredTable19Binary1_all_checked : ∀ c ∈ olderRequiredTable19Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False := by
  intro c hc
  simp only [olderRequiredTable19Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary1Chunk0_checked c h0
  · exact olderRequiredTable19Binary1Chunk1_checked c h1
  · exact olderRequiredTable19Binary1Chunk2_checked c h2
  · exact olderRequiredTable19Binary1Chunk3_checked c h3
  · exact olderRequiredTable19Binary1Chunk4_checked c h4
theorem olderRequiredTable19Binary1_support_list_exact :
    olderRequiredTable19Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary1Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary1_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary1Zeros olderRequiredTable19Binary1False
    olderRequiredTable19Binary1Certificates 7 (by decide) olderRequiredTable19Binary1_all_checked olderRequiredTable19Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary2Zeros : Finset (Fin 16) := {2, 4, 6, 9, 12, 14}
def olderRequiredTable19Binary2False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1)], [(1, 6), (1, 9), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 11)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary2Chunk0_check :
    olderRequiredTable19Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False) = true := by decide
theorem olderRequiredTable19Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False olderRequiredTable19Binary2Chunk0 olderRequiredTable19Binary2Chunk0_check
def olderRequiredTable19Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 10), (1, 13)], [(1, 2), (1, 4), (-1, 6), (1, 9), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary2Chunk1_check :
    olderRequiredTable19Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False) = true := by decide
theorem olderRequiredTable19Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False olderRequiredTable19Binary2Chunk1 olderRequiredTable19Binary2Chunk1_check
def olderRequiredTable19Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 11)], [(1, 2), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 4), (-1, 6), (1, 9), (-1, 12), (1, 14)]⟩,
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
theorem olderRequiredTable19Binary2Chunk2_check :
    olderRequiredTable19Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False) = true := by decide
theorem olderRequiredTable19Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False olderRequiredTable19Binary2Chunk2 olderRequiredTable19Binary2Chunk2_check
def olderRequiredTable19Binary2Chunk3 : List TableSupportCertificate := [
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
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩]
theorem olderRequiredTable19Binary2Chunk3_check :
    olderRequiredTable19Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False) = true := by decide
theorem olderRequiredTable19Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False olderRequiredTable19Binary2Chunk3 olderRequiredTable19Binary2Chunk3_check
def olderRequiredTable19Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 2), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 6), (1, 14)]⟩,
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
theorem olderRequiredTable19Binary2Chunk4_check :
    olderRequiredTable19Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False) = true := by decide
theorem olderRequiredTable19Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False olderRequiredTable19Binary2Chunk4 olderRequiredTable19Binary2Chunk4_check
def olderRequiredTable19Binary2Certificates : List TableSupportCertificate := olderRequiredTable19Binary2Chunk0 ++ (olderRequiredTable19Binary2Chunk1 ++ (olderRequiredTable19Binary2Chunk2 ++ (olderRequiredTable19Binary2Chunk3 ++ (olderRequiredTable19Binary2Chunk4))))
theorem olderRequiredTable19Binary2_all_checked : ∀ c ∈ olderRequiredTable19Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False := by
  intro c hc
  simp only [olderRequiredTable19Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary2Chunk0_checked c h0
  · exact olderRequiredTable19Binary2Chunk1_checked c h1
  · exact olderRequiredTable19Binary2Chunk2_checked c h2
  · exact olderRequiredTable19Binary2Chunk3_checked c h3
  · exact olderRequiredTable19Binary2Chunk4_checked c h4
theorem olderRequiredTable19Binary2_support_list_exact :
    olderRequiredTable19Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary2Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary2_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary2Zeros olderRequiredTable19Binary2False
    olderRequiredTable19Binary2Certificates 7 (by decide) olderRequiredTable19Binary2_all_checked olderRequiredTable19Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary3Zeros : Finset (Fin 16) := {3, 5, 7, 8, 13, 15}
def olderRequiredTable19Binary3False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 11)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary3Chunk0_check :
    olderRequiredTable19Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False) = true := by decide
theorem olderRequiredTable19Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False olderRequiredTable19Binary3Chunk0 olderRequiredTable19Binary3Chunk0_check
def olderRequiredTable19Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 11)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 11), (1, 12)], [(1, 3), (1, 8), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩]
theorem olderRequiredTable19Binary3Chunk1_check :
    olderRequiredTable19Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False) = true := by decide
theorem olderRequiredTable19Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False olderRequiredTable19Binary3Chunk1 olderRequiredTable19Binary3Chunk1_check
def olderRequiredTable19Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary3Chunk2_check :
    olderRequiredTable19Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False) = true := by decide
theorem olderRequiredTable19Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False olderRequiredTable19Binary3Chunk2 olderRequiredTable19Binary3Chunk2_check
def olderRequiredTable19Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 11), (1, 12)], [(1, 3), (-1, 5), (1, 8), (1, 13)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩]
theorem olderRequiredTable19Binary3Chunk3_check :
    olderRequiredTable19Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False) = true := by decide
theorem olderRequiredTable19Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False olderRequiredTable19Binary3Chunk3 olderRequiredTable19Binary3Chunk3_check
def olderRequiredTable19Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 11)], [(1, 3), (-1, 7), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 3), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (1, 5), (-1, 7), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable19Binary3Chunk4_check :
    olderRequiredTable19Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False) = true := by decide
theorem olderRequiredTable19Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False olderRequiredTable19Binary3Chunk4 olderRequiredTable19Binary3Chunk4_check
def olderRequiredTable19Binary3Certificates : List TableSupportCertificate := olderRequiredTable19Binary3Chunk0 ++ (olderRequiredTable19Binary3Chunk1 ++ (olderRequiredTable19Binary3Chunk2 ++ (olderRequiredTable19Binary3Chunk3 ++ (olderRequiredTable19Binary3Chunk4))))
theorem olderRequiredTable19Binary3_all_checked : ∀ c ∈ olderRequiredTable19Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False := by
  intro c hc
  simp only [olderRequiredTable19Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary3Chunk0_checked c h0
  · exact olderRequiredTable19Binary3Chunk1_checked c h1
  · exact olderRequiredTable19Binary3Chunk2_checked c h2
  · exact olderRequiredTable19Binary3Chunk3_checked c h3
  · exact olderRequiredTable19Binary3Chunk4_checked c h4
theorem olderRequiredTable19Binary3_support_list_exact :
    olderRequiredTable19Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary3Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary3_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary3Zeros olderRequiredTable19Binary3False
    olderRequiredTable19Binary3Certificates 7 (by decide) olderRequiredTable19Binary3_all_checked olderRequiredTable19Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary4Zeros : Finset (Fin 16) := {2, 5, 7, 8, 12, 14}
def olderRequiredTable19Binary4False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1)], [(1, 5), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 1)], [(1, 5), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary4Chunk0_check :
    olderRequiredTable19Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False) = true := by decide
theorem olderRequiredTable19Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False olderRequiredTable19Binary4Chunk0 olderRequiredTable19Binary4Chunk0_check
def olderRequiredTable19Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 6), (1, 10)], [(1, 2), (1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary4Chunk1_check :
    olderRequiredTable19Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False) = true := by decide
theorem olderRequiredTable19Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False olderRequiredTable19Binary4Chunk1 olderRequiredTable19Binary4Chunk1_check
def olderRequiredTable19Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 8), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary4Chunk2_check :
    olderRequiredTable19Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False) = true := by decide
theorem olderRequiredTable19Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False olderRequiredTable19Binary4Chunk2 olderRequiredTable19Binary4Chunk2_check
def olderRequiredTable19Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 8)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable19Binary4Chunk3_check :
    olderRequiredTable19Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False) = true := by decide
theorem olderRequiredTable19Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False olderRequiredTable19Binary4Chunk3 olderRequiredTable19Binary4Chunk3_check
def olderRequiredTable19Binary4Chunk4 : List TableSupportCertificate := [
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
theorem olderRequiredTable19Binary4Chunk4_check :
    olderRequiredTable19Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False) = true := by decide
theorem olderRequiredTable19Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False olderRequiredTable19Binary4Chunk4 olderRequiredTable19Binary4Chunk4_check
def olderRequiredTable19Binary4Certificates : List TableSupportCertificate := olderRequiredTable19Binary4Chunk0 ++ (olderRequiredTable19Binary4Chunk1 ++ (olderRequiredTable19Binary4Chunk2 ++ (olderRequiredTable19Binary4Chunk3 ++ (olderRequiredTable19Binary4Chunk4))))
theorem olderRequiredTable19Binary4_all_checked : ∀ c ∈ olderRequiredTable19Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False := by
  intro c hc
  simp only [olderRequiredTable19Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary4Chunk0_checked c h0
  · exact olderRequiredTable19Binary4Chunk1_checked c h1
  · exact olderRequiredTable19Binary4Chunk2_checked c h2
  · exact olderRequiredTable19Binary4Chunk3_checked c h3
  · exact olderRequiredTable19Binary4Chunk4_checked c h4
theorem olderRequiredTable19Binary4_support_list_exact :
    olderRequiredTable19Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary4Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary4_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary4Zeros olderRequiredTable19Binary4False
    olderRequiredTable19Binary4Certificates 7 (by decide) olderRequiredTable19Binary4_all_checked olderRequiredTable19Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary5Zeros : Finset (Fin 16) := {3, 4, 6, 9, 13, 15}
def olderRequiredTable19Binary5False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary5Chunk0_check :
    olderRequiredTable19Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False) = true := by decide
theorem olderRequiredTable19Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False olderRequiredTable19Binary5Chunk0 olderRequiredTable19Binary5Chunk0_check
def olderRequiredTable19Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 3), (-1, 4), (1, 6), (1, 9), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 3), (-1, 4), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 3), (-1, 4), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary5Chunk1_check :
    olderRequiredTable19Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False) = true := by decide
theorem olderRequiredTable19Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False olderRequiredTable19Binary5Chunk1 olderRequiredTable19Binary5Chunk1_check
def olderRequiredTable19Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (-1, 4), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 3), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary5Chunk2_check :
    olderRequiredTable19Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False) = true := by decide
theorem olderRequiredTable19Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False olderRequiredTable19Binary5Chunk2 olderRequiredTable19Binary5Chunk2_check
def olderRequiredTable19Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (-1, 4), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 1)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 1), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩]
theorem olderRequiredTable19Binary5Chunk3_check :
    olderRequiredTable19Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False) = true := by decide
theorem olderRequiredTable19Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False olderRequiredTable19Binary5Chunk3 olderRequiredTable19Binary5Chunk3_check
def olderRequiredTable19Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 3), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 0), (1, 7), (1, 11)], [(1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 9)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 1)], [(1, 3), (-1, 4), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 1), (1, 10)], [(1, 3), (2, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 3), (1, 6), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 11)], [(1, 4), (-1, 6), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary5Chunk4_check :
    olderRequiredTable19Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False) = true := by decide
theorem olderRequiredTable19Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False olderRequiredTable19Binary5Chunk4 olderRequiredTable19Binary5Chunk4_check
def olderRequiredTable19Binary5Certificates : List TableSupportCertificate := olderRequiredTable19Binary5Chunk0 ++ (olderRequiredTable19Binary5Chunk1 ++ (olderRequiredTable19Binary5Chunk2 ++ (olderRequiredTable19Binary5Chunk3 ++ (olderRequiredTable19Binary5Chunk4))))
theorem olderRequiredTable19Binary5_all_checked : ∀ c ∈ olderRequiredTable19Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False := by
  intro c hc
  simp only [olderRequiredTable19Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary5Chunk0_checked c h0
  · exact olderRequiredTable19Binary5Chunk1_checked c h1
  · exact olderRequiredTable19Binary5Chunk2_checked c h2
  · exact olderRequiredTable19Binary5Chunk3_checked c h3
  · exact olderRequiredTable19Binary5Chunk4_checked c h4
theorem olderRequiredTable19Binary5_support_list_exact :
    olderRequiredTable19Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary5Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary5_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary5Zeros olderRequiredTable19Binary5False
    olderRequiredTable19Binary5Certificates 7 (by decide) olderRequiredTable19Binary5_all_checked olderRequiredTable19Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary6Zeros : Finset (Fin 16) := {3, 4, 6, 8, 12, 14}
def olderRequiredTable19Binary6False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 1)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 10)], [(1, 3), (1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 1), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 1)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 10)], [(1, 3), (1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 0)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable19Binary6Chunk0_check :
    olderRequiredTable19Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False) = true := by decide
theorem olderRequiredTable19Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False olderRequiredTable19Binary6Chunk0 olderRequiredTable19Binary6Chunk0_check
def olderRequiredTable19Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 10)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 7), (1, 10)], [(1, 3), (1, 6), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 11)], [(1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩]
theorem olderRequiredTable19Binary6Chunk1_check :
    olderRequiredTable19Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False) = true := by decide
theorem olderRequiredTable19Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False olderRequiredTable19Binary6Chunk1 olderRequiredTable19Binary6Chunk1_check
def olderRequiredTable19Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 4), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 11)], [(1, 3), (-1, 6), (1, 8), (-1, 12), (1, 14)]⟩,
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
theorem olderRequiredTable19Binary6Chunk2_check :
    olderRequiredTable19Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False) = true := by decide
theorem olderRequiredTable19Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False olderRequiredTable19Binary6Chunk2 olderRequiredTable19Binary6Chunk2_check
def olderRequiredTable19Binary6Chunk3 : List TableSupportCertificate := [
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
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 11)], [(1, 3), (1, 4), (-1, 6), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderRequiredTable19Binary6Chunk3_check :
    olderRequiredTable19Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False) = true := by decide
theorem olderRequiredTable19Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False olderRequiredTable19Binary6Chunk3 olderRequiredTable19Binary6Chunk3_check
def olderRequiredTable19Binary6Chunk4 : List TableSupportCertificate := [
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
theorem olderRequiredTable19Binary6Chunk4_check :
    olderRequiredTable19Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False) = true := by decide
theorem olderRequiredTable19Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False olderRequiredTable19Binary6Chunk4 olderRequiredTable19Binary6Chunk4_check
def olderRequiredTable19Binary6Certificates : List TableSupportCertificate := olderRequiredTable19Binary6Chunk0 ++ (olderRequiredTable19Binary6Chunk1 ++ (olderRequiredTable19Binary6Chunk2 ++ (olderRequiredTable19Binary6Chunk3 ++ (olderRequiredTable19Binary6Chunk4))))
theorem olderRequiredTable19Binary6_all_checked : ∀ c ∈ olderRequiredTable19Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False := by
  intro c hc
  simp only [olderRequiredTable19Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary6Chunk0_checked c h0
  · exact olderRequiredTable19Binary6Chunk1_checked c h1
  · exact olderRequiredTable19Binary6Chunk2_checked c h2
  · exact olderRequiredTable19Binary6Chunk3_checked c h3
  · exact olderRequiredTable19Binary6Chunk4_checked c h4
theorem olderRequiredTable19Binary6_support_list_exact :
    olderRequiredTable19Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary6Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary6_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary6Zeros olderRequiredTable19Binary6False
    olderRequiredTable19Binary6Certificates 7 (by decide) olderRequiredTable19Binary6_all_checked olderRequiredTable19Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable19Binary7Zeros : Finset (Fin 16) := {2, 5, 7, 9, 13, 15}
def olderRequiredTable19Binary7False : Finset (Fin 16) := {0, 1, 10, 11}
def olderRequiredTable19Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 11)], [(-1, 5), (1, 7), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 0), (1, 11)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary7Chunk0_check :
    olderRequiredTable19Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False) = true := by decide
theorem olderRequiredTable19Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable19Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False olderRequiredTable19Binary7Chunk0 olderRequiredTable19Binary7Chunk0_check
def olderRequiredTable19Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 0), (1, 6), (1, 11)], [(1, 2), (1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 11)], [(1, 2), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary7Chunk1_check :
    olderRequiredTable19Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False) = true := by decide
theorem olderRequiredTable19Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable19Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False olderRequiredTable19Binary7Chunk1 olderRequiredTable19Binary7Chunk1_check
def olderRequiredTable19Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 10)], [(1, 2), (-1, 7), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary7Chunk2_check :
    olderRequiredTable19Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False) = true := by decide
theorem olderRequiredTable19Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable19Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False olderRequiredTable19Binary7Chunk2 olderRequiredTable19Binary7Chunk2_check
def olderRequiredTable19Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 0), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 1), (1, 10)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable19Binary7Chunk3_check :
    olderRequiredTable19Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False) = true := by decide
theorem olderRequiredTable19Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable19Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False olderRequiredTable19Binary7Chunk3 olderRequiredTable19Binary7Chunk3_check
def olderRequiredTable19Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 0), (1, 11)], [(1, 2), (1, 5), (-1, 7), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 1)], [(1, 5), (1, 9), (-1, 13)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 10)], [(1, 2), (1, 5), (-1, 7), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderRequiredTable19Binary7Chunk4_check :
    olderRequiredTable19Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False) = true := by decide
theorem olderRequiredTable19Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable19Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False olderRequiredTable19Binary7Chunk4 olderRequiredTable19Binary7Chunk4_check
def olderRequiredTable19Binary7Certificates : List TableSupportCertificate := olderRequiredTable19Binary7Chunk0 ++ (olderRequiredTable19Binary7Chunk1 ++ (olderRequiredTable19Binary7Chunk2 ++ (olderRequiredTable19Binary7Chunk3 ++ (olderRequiredTable19Binary7Chunk4))))
theorem olderRequiredTable19Binary7_all_checked : ∀ c ∈ olderRequiredTable19Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False := by
  intro c hc
  simp only [olderRequiredTable19Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable19Binary7Chunk0_checked c h0
  · exact olderRequiredTable19Binary7Chunk1_checked c h1
  · exact olderRequiredTable19Binary7Chunk2_checked c h2
  · exact olderRequiredTable19Binary7Chunk3_checked c h3
  · exact olderRequiredTable19Binary7Chunk4_checked c h4
theorem olderRequiredTable19Binary7_support_list_exact :
    olderRequiredTable19Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable19Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable19Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable19Binary7Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable19Binary7_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable19Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable19Binary7Zeros olderRequiredTable19Binary7False
    olderRequiredTable19Binary7Certificates 7 (by decide) olderRequiredTable19Binary7_all_checked olderRequiredTable19Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable19Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable19Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable19_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    8 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable19Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable19Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable19Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 17 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz2 hz4 hz6 hz8 hz15
  omega
theorem olderRequiredTable19Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable19Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz2 hz4 hz6 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable19Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 23 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable19Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable19Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he12 he13 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable19Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he10 he11 he13 hz2 hz4 hz6 hz9 hz12 hz14
  omega
theorem olderRequiredTable19Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable19Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he11 hz2 hz4 hz6 hz9 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable19Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he10 he11 he12 he13 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable19Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable19Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 6| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz3 hz5 hz8 hz15
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable19Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he13 hz2 hz5 hz8 hz12 hz14
  omega
theorem olderRequiredTable19Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable19Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he10 hz2 hz8
  have ha : q 5 ≤ |q 5| := le_abs_self (q 5)
  omega
theorem olderRequiredTable19Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 13 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he7 he11 he12 he13 hz3 hz4 hz6 hz9 hz15
  omega
theorem olderRequiredTable19Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable19Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he1 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    have h := hb 1 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he11 hz3 hz9
  have ha : q 5 ≤ |q 5| := le_abs_self (q 5)
  omega
theorem olderRequiredTable19Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 hz3 hz4 hz6 hz8 hz12 hz14
  omega
theorem olderRequiredTable19Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary6_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : -q 1 ≤ |q 1| := neg_le_abs (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable19Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable19Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 hz3 hz4 hz8 hz12 hz14
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable19Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ (1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he1 he6 he7 he10 he11 he13 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable19Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 11 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable19Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable19Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable19Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    have h := hb 0 (by decide)
    omega
  have he7 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    exact hn 7
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable19Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he11 he13 hz2 hz5 hz9 hz15
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable19Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
    )
  exact h
theorem olderRequiredTable19Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
      · simp [olderRequiredTable19Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
    )
  exact h
theorem olderRequiredTable19Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
      · simp [olderRequiredTable19Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
    )
  exact h
theorem olderRequiredTable19Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
      · simp [olderRequiredTable19Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
    )
  exact h
theorem olderRequiredTable19Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
      · simp [olderRequiredTable19Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
    )
  exact h
theorem olderRequiredTable19Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
      · simp [olderRequiredTable19Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
    )
  exact h
theorem olderRequiredTable19Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
      · simp [olderRequiredTable19Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
    )
  exact h
theorem olderRequiredTable19Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable19Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
      · simp [olderRequiredTable19Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable19Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
    )
  exact h
theorem olderRequiredTable19Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable19Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable19Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc false false false true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable19Predicate henc true false true true (by decide)
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
      · simp [olderRequiredTable19Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable19_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    11 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable19Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable19Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable19_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate))
    (hw : ∀ a b c, olderRequiredTable19Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable19Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable19Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable19SelectedWitness (a b c : Bool) : Bool := olderRequiredTable19Witness a b c
def olderRequiredTable19SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable19Literal a b c s
def olderRequiredTable19SelectedTerms : List (QTerm 4) := olderRequiredTable19Terms
def olderRequiredTable19SelectedQubo : Quadratic 4 := olderRequiredTable19Qubo
theorem olderRequiredTable19Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable19SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable19SelectedLiteral a b c s := by
  exact olderRequiredTable19_literal_correct a b c s
theorem olderRequiredTable19Selected_literal_certificate : TernaryTableCertificate olderRequiredTable19SelectedLiteral olderRequiredTable19Predicate olderRequiredTable19SelectedWitness := olderRequiredTable19_literal_certificate
theorem olderRequiredTable19Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable19SelectedLiteral olderRequiredTable19Predicate olderRequiredTable19SelectedWitness := olderRequiredTable19_unit_cost_certificate
theorem olderRequiredTable19Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable19SelectedQubo)
    (fun x => if olderRequiredTable19Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable19Selected_literal_correct olderRequiredTable19Selected_unit_cost_certificate
theorem olderRequiredTable19Selected_metrics : quboSupportSize olderRequiredTable19SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable19SelectedQubo = 2 ∧
    olderRequiredTable19SelectedQubo.constant = 1 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable19SelectedQubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable19_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable19Qubo (tableNonconstantIndex i)) = 11 := by decide
theorem olderRequiredTable19_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable19Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable19Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable19Literal olderRequiredTable19Predicate olderRequiredTable19Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable19Qubo) (fun x => if olderRequiredTable19Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable19Qubo = 8 ∧ quboCoefficientBound olderRequiredTable19Qubo = 2 ∧ olderRequiredTable19Qubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable19Qubo (tableNonconstantIndex i)) = 11 ∧
    ternaryMinimumOneAuxiliary 222 ∧
    (∀ a b c s, olderRequiredTable19SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable19SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable19SelectedLiteral olderRequiredTable19Predicate olderRequiredTable19SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable19SelectedQubo) (fun x => if olderRequiredTable19Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable19SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable19SelectedQubo = 2 ∧ olderRequiredTable19SelectedQubo.constant = 1 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable19SelectedQubo (tableNonconstantIndex i)) = 11 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable19Predicate) →
      (∀ a b c, olderRequiredTable19Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable19Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable19SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable19SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable19SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable19_literal_correct, olderRequiredTable19_literal_certificate, olderRequiredTable19_realizes_unit_cost, olderRequiredTable19_coefficient_metrics.1,
    olderRequiredTable19_coefficient_metrics.2.1, olderRequiredTable19_coefficient_metrics.2.2, olderRequiredTable19_printed_L1, olderRequiredTable19_minimum_one_auxiliary,
    olderRequiredTable19Selected_literal_correct, olderRequiredTable19Selected_literal_certificate, olderRequiredTable19Selected_realizes_unit_cost,
    olderRequiredTable19Selected_metrics.1, olderRequiredTable19Selected_metrics.2.1, olderRequiredTable19Selected_metrics.2.2.1, olderRequiredTable19Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable19_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable19_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable19_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable19_coefficient_metrics.1, olderRequiredTable19Selected_metrics.1, olderRequiredTable19Selected_metrics.2.1, olderRequiredTable19Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
