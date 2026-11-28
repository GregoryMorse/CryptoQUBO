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
def olderRequiredTable23Binary0Zeros : Finset (Fin 16) := {0, 4, 6, 10, 13, 15}
def olderRequiredTable23Binary0False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary0Chunk0_check :
    olderRequiredTable23Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False) = true := by decide
theorem olderRequiredTable23Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False olderRequiredTable23Binary0Chunk0 olderRequiredTable23Binary0Chunk0_check
def olderRequiredTable23Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 8), (1, 14)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 4), (-1, 6), (1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 4), (-1, 6), (1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary0Chunk1_check :
    olderRequiredTable23Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False) = true := by decide
theorem olderRequiredTable23Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False olderRequiredTable23Binary0Chunk1 olderRequiredTable23Binary0Chunk1_check
def olderRequiredTable23Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 0), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 5), (1, 8)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary0Chunk2_check :
    olderRequiredTable23Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False) = true := by decide
theorem olderRequiredTable23Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False olderRequiredTable23Binary0Chunk2 olderRequiredTable23Binary0Chunk2_check
def olderRequiredTable23Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 9), (1, 14)], [(1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 5), (1, 8), (1, 14)], [(1, 0), (1, 6), (1, 10), (1, 13)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 8)], [(2, 0), (-1, 6), (1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 5), (1, 9)], [(1, 0), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 2)], [(-1, 4), (1, 6), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary0Chunk3_check :
    olderRequiredTable23Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False) = true := by decide
theorem olderRequiredTable23Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False olderRequiredTable23Binary0Chunk3 olderRequiredTable23Binary0Chunk3_check
def olderRequiredTable23Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 3)], [(2, 0), (1, 4), (-1, 6), (-1, 10), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary0Chunk4_check :
    olderRequiredTable23Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False) = true := by decide
theorem olderRequiredTable23Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False olderRequiredTable23Binary0Chunk4 olderRequiredTable23Binary0Chunk4_check
def olderRequiredTable23Binary0Certificates : List TableSupportCertificate := olderRequiredTable23Binary0Chunk0 ++ (olderRequiredTable23Binary0Chunk1 ++ (olderRequiredTable23Binary0Chunk2 ++ (olderRequiredTable23Binary0Chunk3 ++ (olderRequiredTable23Binary0Chunk4))))
theorem olderRequiredTable23Binary0_all_checked : ∀ c ∈ olderRequiredTable23Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False := by
  intro c hc
  simp only [olderRequiredTable23Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary0Chunk0_checked c h0
  · exact olderRequiredTable23Binary0Chunk1_checked c h1
  · exact olderRequiredTable23Binary0Chunk2_checked c h2
  · exact olderRequiredTable23Binary0Chunk3_checked c h3
  · exact olderRequiredTable23Binary0Chunk4_checked c h4
theorem olderRequiredTable23Binary0_support_list_exact :
    olderRequiredTable23Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary0Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary0_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary0Zeros olderRequiredTable23Binary0False
    olderRequiredTable23Binary0Certificates 7 (by decide) olderRequiredTable23Binary0_all_checked olderRequiredTable23Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary1Zeros : Finset (Fin 16) := {1, 5, 7, 11, 12, 14}
def olderRequiredTable23Binary1False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 2)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary1Chunk0_check :
    olderRequiredTable23Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False) = true := by decide
theorem olderRequiredTable23Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False olderRequiredTable23Binary1Chunk0 olderRequiredTable23Binary1Chunk0_check
def olderRequiredTable23Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 4), (1, 8)], [(1, 1), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 5), (-1, 7), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩]
theorem olderRequiredTable23Binary1Chunk1_check :
    olderRequiredTable23Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False) = true := by decide
theorem olderRequiredTable23Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False olderRequiredTable23Binary1Chunk1 olderRequiredTable23Binary1Chunk1_check
def olderRequiredTable23Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(2, 3), (1, 8)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9)], [(1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary1Chunk2_check :
    olderRequiredTable23Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False) = true := by decide
theorem olderRequiredTable23Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False olderRequiredTable23Binary1Chunk2 olderRequiredTable23Binary1Chunk2_check
def olderRequiredTable23Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(2, 3), (1, 9)], [(1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 3)], [(-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 5), (1, 12)]⟩]
theorem olderRequiredTable23Binary1Chunk3_check :
    olderRequiredTable23Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False) = true := by decide
theorem olderRequiredTable23Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False olderRequiredTable23Binary1Chunk3 olderRequiredTable23Binary1Chunk3_check
def olderRequiredTable23Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(2, 3)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 8), (1, 15)], [(1, 7), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(2, 3), (1, 9)], [(2, 1), (-1, 5), (1, 7), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary1Chunk4_check :
    olderRequiredTable23Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False) = true := by decide
theorem olderRequiredTable23Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False olderRequiredTable23Binary1Chunk4 olderRequiredTable23Binary1Chunk4_check
def olderRequiredTable23Binary1Certificates : List TableSupportCertificate := olderRequiredTable23Binary1Chunk0 ++ (olderRequiredTable23Binary1Chunk1 ++ (olderRequiredTable23Binary1Chunk2 ++ (olderRequiredTable23Binary1Chunk3 ++ (olderRequiredTable23Binary1Chunk4))))
theorem olderRequiredTable23Binary1_all_checked : ∀ c ∈ olderRequiredTable23Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False := by
  intro c hc
  simp only [olderRequiredTable23Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary1Chunk0_checked c h0
  · exact olderRequiredTable23Binary1Chunk1_checked c h1
  · exact olderRequiredTable23Binary1Chunk2_checked c h2
  · exact olderRequiredTable23Binary1Chunk3_checked c h3
  · exact olderRequiredTable23Binary1Chunk4_checked c h4
theorem olderRequiredTable23Binary1_support_list_exact :
    olderRequiredTable23Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary1Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary1_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary1Zeros olderRequiredTable23Binary1False
    olderRequiredTable23Binary1Certificates 7 (by decide) olderRequiredTable23Binary1_all_checked olderRequiredTable23Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary2Zeros : Finset (Fin 16) := {0, 4, 6, 11, 12, 14}
def olderRequiredTable23Binary2False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 3), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary2Chunk0_check :
    olderRequiredTable23Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False) = true := by decide
theorem olderRequiredTable23Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False olderRequiredTable23Binary2Chunk0 olderRequiredTable23Binary2Chunk0_check
def olderRequiredTable23Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary2Chunk1_check :
    olderRequiredTable23Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False) = true := by decide
theorem olderRequiredTable23Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False olderRequiredTable23Binary2Chunk1 olderRequiredTable23Binary2Chunk1_check
def olderRequiredTable23Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8), (1, 15)], [(1, 0), (1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary2Chunk2_check :
    olderRequiredTable23Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False) = true := by decide
theorem olderRequiredTable23Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False olderRequiredTable23Binary2Chunk2 olderRequiredTable23Binary2Chunk2_check
def olderRequiredTable23Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary2Chunk3_check :
    olderRequiredTable23Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False) = true := by decide
theorem olderRequiredTable23Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False olderRequiredTable23Binary2Chunk3 olderRequiredTable23Binary2Chunk3_check
def olderRequiredTable23Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary2Chunk4_check :
    olderRequiredTable23Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False) = true := by decide
theorem olderRequiredTable23Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False olderRequiredTable23Binary2Chunk4 olderRequiredTable23Binary2Chunk4_check
def olderRequiredTable23Binary2Certificates : List TableSupportCertificate := olderRequiredTable23Binary2Chunk0 ++ (olderRequiredTable23Binary2Chunk1 ++ (olderRequiredTable23Binary2Chunk2 ++ (olderRequiredTable23Binary2Chunk3 ++ (olderRequiredTable23Binary2Chunk4))))
theorem olderRequiredTable23Binary2_all_checked : ∀ c ∈ olderRequiredTable23Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False := by
  intro c hc
  simp only [olderRequiredTable23Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary2Chunk0_checked c h0
  · exact olderRequiredTable23Binary2Chunk1_checked c h1
  · exact olderRequiredTable23Binary2Chunk2_checked c h2
  · exact olderRequiredTable23Binary2Chunk3_checked c h3
  · exact olderRequiredTable23Binary2Chunk4_checked c h4
theorem olderRequiredTable23Binary2_support_list_exact :
    olderRequiredTable23Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary2Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary2_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary2Zeros olderRequiredTable23Binary2False
    olderRequiredTable23Binary2Certificates 7 (by decide) olderRequiredTable23Binary2_all_checked olderRequiredTable23Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary3Zeros : Finset (Fin 16) := {1, 5, 7, 10, 13, 15}
def olderRequiredTable23Binary3False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 2), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 3), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 2)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary3Chunk0_check :
    olderRequiredTable23Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False) = true := by decide
theorem olderRequiredTable23Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False olderRequiredTable23Binary3Chunk0 olderRequiredTable23Binary3Chunk0_check
def olderRequiredTable23Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 2), (1, 9)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩]
theorem olderRequiredTable23Binary3Chunk1_check :
    olderRequiredTable23Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False) = true := by decide
theorem olderRequiredTable23Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False olderRequiredTable23Binary3Chunk1 olderRequiredTable23Binary3Chunk1_check
def olderRequiredTable23Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 9)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9), (1, 14)], [(1, 5), (1, 10), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary3Chunk2_check :
    olderRequiredTable23Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False) = true := by decide
theorem olderRequiredTable23Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False olderRequiredTable23Binary3Chunk2 olderRequiredTable23Binary3Chunk2_check
def olderRequiredTable23Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩]
theorem olderRequiredTable23Binary3Chunk3_check :
    olderRequiredTable23Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False) = true := by decide
theorem olderRequiredTable23Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False olderRequiredTable23Binary3Chunk3 olderRequiredTable23Binary3Chunk3_check
def olderRequiredTable23Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 1), (-1, 5), (1, 13)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 5), (1, 7)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(-1, 5), (1, 7), (1, 10), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary3Chunk4_check :
    olderRequiredTable23Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False) = true := by decide
theorem olderRequiredTable23Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False olderRequiredTable23Binary3Chunk4 olderRequiredTable23Binary3Chunk4_check
def olderRequiredTable23Binary3Certificates : List TableSupportCertificate := olderRequiredTable23Binary3Chunk0 ++ (olderRequiredTable23Binary3Chunk1 ++ (olderRequiredTable23Binary3Chunk2 ++ (olderRequiredTable23Binary3Chunk3 ++ (olderRequiredTable23Binary3Chunk4))))
theorem olderRequiredTable23Binary3_all_checked : ∀ c ∈ olderRequiredTable23Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False := by
  intro c hc
  simp only [olderRequiredTable23Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary3Chunk0_checked c h0
  · exact olderRequiredTable23Binary3Chunk1_checked c h1
  · exact olderRequiredTable23Binary3Chunk2_checked c h2
  · exact olderRequiredTable23Binary3Chunk3_checked c h3
  · exact olderRequiredTable23Binary3Chunk4_checked c h4
theorem olderRequiredTable23Binary3_support_list_exact :
    olderRequiredTable23Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary3Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary3_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary3Zeros olderRequiredTable23Binary3False
    olderRequiredTable23Binary3Certificates 7 (by decide) olderRequiredTable23Binary3_all_checked olderRequiredTable23Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary4Zeros : Finset (Fin 16) := {0, 5, 7, 10, 12, 14}
def olderRequiredTable23Binary4False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 3)], [(1, 7), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 3)], [(1, 7), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 3)], [(1, 7), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary4Chunk0_check :
    olderRequiredTable23Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False) = true := by decide
theorem olderRequiredTable23Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False olderRequiredTable23Binary4Chunk0 olderRequiredTable23Binary4Chunk0_check
def olderRequiredTable23Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 8)], [(-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary4Chunk1_check :
    olderRequiredTable23Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False) = true := by decide
theorem olderRequiredTable23Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False olderRequiredTable23Binary4Chunk1 olderRequiredTable23Binary4Chunk1_check
def olderRequiredTable23Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 0), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary4Chunk2_check :
    olderRequiredTable23Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False) = true := by decide
theorem olderRequiredTable23Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False olderRequiredTable23Binary4Chunk2 olderRequiredTable23Binary4Chunk2_check
def olderRequiredTable23Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 8)], [(1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary4Chunk3_check :
    olderRequiredTable23Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False) = true := by decide
theorem olderRequiredTable23Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False olderRequiredTable23Binary4Chunk3 olderRequiredTable23Binary4Chunk3_check
def olderRequiredTable23Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary4Chunk4_check :
    olderRequiredTable23Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False) = true := by decide
theorem olderRequiredTable23Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False olderRequiredTable23Binary4Chunk4 olderRequiredTable23Binary4Chunk4_check
def olderRequiredTable23Binary4Certificates : List TableSupportCertificate := olderRequiredTable23Binary4Chunk0 ++ (olderRequiredTable23Binary4Chunk1 ++ (olderRequiredTable23Binary4Chunk2 ++ (olderRequiredTable23Binary4Chunk3 ++ (olderRequiredTable23Binary4Chunk4))))
theorem olderRequiredTable23Binary4_all_checked : ∀ c ∈ olderRequiredTable23Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False := by
  intro c hc
  simp only [olderRequiredTable23Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary4Chunk0_checked c h0
  · exact olderRequiredTable23Binary4Chunk1_checked c h1
  · exact olderRequiredTable23Binary4Chunk2_checked c h2
  · exact olderRequiredTable23Binary4Chunk3_checked c h3
  · exact olderRequiredTable23Binary4Chunk4_checked c h4
theorem olderRequiredTable23Binary4_support_list_exact :
    olderRequiredTable23Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary4Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary4_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary4Zeros olderRequiredTable23Binary4False
    olderRequiredTable23Binary4Certificates 7 (by decide) olderRequiredTable23Binary4_all_checked olderRequiredTable23Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary5Zeros : Finset (Fin 16) := {1, 4, 6, 11, 13, 15}
def olderRequiredTable23Binary5False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 2)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 2)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary5Chunk0_check :
    olderRequiredTable23Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False) = true := by decide
theorem olderRequiredTable23Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False olderRequiredTable23Binary5Chunk0 olderRequiredTable23Binary5Chunk0_check
def olderRequiredTable23Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 8)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 9)], [(1, 1), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary5Chunk1_check :
    olderRequiredTable23Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False) = true := by decide
theorem olderRequiredTable23Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False olderRequiredTable23Binary5Chunk1 olderRequiredTable23Binary5Chunk1_check
def olderRequiredTable23Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 8)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(-1, 1), (1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 8)], [(-1, 1), (1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(-1, 1), (1, 4), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 4), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 9)], [(1, 13)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 2), (1, 8)], [(-1, 1), (1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary5Chunk2_check :
    olderRequiredTable23Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False) = true := by decide
theorem olderRequiredTable23Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False olderRequiredTable23Binary5Chunk2 olderRequiredTable23Binary5Chunk2_check
def olderRequiredTable23Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 9)], [(-1, 1), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 3), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 3)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 3)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 3), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 6), (1, 11), (-1, 15)]⟩]
theorem olderRequiredTable23Binary5Chunk3_check :
    olderRequiredTable23Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False) = true := by decide
theorem olderRequiredTable23Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False olderRequiredTable23Binary5Chunk3 olderRequiredTable23Binary5Chunk3_check
def olderRequiredTable23Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 1), (1, 11)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 3)], [(1, 1), (1, 4), (-1, 6), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 6), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 9)], [(-1, 4), (1, 6), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary5Chunk4_check :
    olderRequiredTable23Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False) = true := by decide
theorem olderRequiredTable23Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False olderRequiredTable23Binary5Chunk4 olderRequiredTable23Binary5Chunk4_check
def olderRequiredTable23Binary5Certificates : List TableSupportCertificate := olderRequiredTable23Binary5Chunk0 ++ (olderRequiredTable23Binary5Chunk1 ++ (olderRequiredTable23Binary5Chunk2 ++ (olderRequiredTable23Binary5Chunk3 ++ (olderRequiredTable23Binary5Chunk4))))
theorem olderRequiredTable23Binary5_all_checked : ∀ c ∈ olderRequiredTable23Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False := by
  intro c hc
  simp only [olderRequiredTable23Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary5Chunk0_checked c h0
  · exact olderRequiredTable23Binary5Chunk1_checked c h1
  · exact olderRequiredTable23Binary5Chunk2_checked c h2
  · exact olderRequiredTable23Binary5Chunk3_checked c h3
  · exact olderRequiredTable23Binary5Chunk4_checked c h4
theorem olderRequiredTable23Binary5_support_list_exact :
    olderRequiredTable23Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary5Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary5_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary5Zeros olderRequiredTable23Binary5False
    olderRequiredTable23Binary5Certificates 7 (by decide) olderRequiredTable23Binary5_all_checked olderRequiredTable23Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary6Zeros : Finset (Fin 16) := {1, 4, 6, 10, 12, 14}
def olderRequiredTable23Binary6False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 3)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 3)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 8)], [(1, 4), (-1, 6), (1, 10)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 9)], [(1, 1), (-1, 6), (1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary6Chunk0_check :
    olderRequiredTable23Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False) = true := by decide
theorem olderRequiredTable23Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False olderRequiredTable23Binary6Chunk0 olderRequiredTable23Binary6Chunk0_check
def olderRequiredTable23Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 8)], [(1, 1), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 2), (1, 9)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 2), (1, 9)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 4), (1, 10), (-1, 14)]⟩]
theorem olderRequiredTable23Binary6Chunk1_check :
    olderRequiredTable23Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False) = true := by decide
theorem olderRequiredTable23Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False olderRequiredTable23Binary6Chunk1 olderRequiredTable23Binary6Chunk1_check
def olderRequiredTable23Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 4), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 4), (1, 10)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 4), (1, 10)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩]
theorem olderRequiredTable23Binary6Chunk2_check :
    olderRequiredTable23Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False) = true := by decide
theorem olderRequiredTable23Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False olderRequiredTable23Binary6Chunk2 olderRequiredTable23Binary6Chunk2_check
def olderRequiredTable23Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 2), (1, 8)], [(1, 1), (1, 10)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 2)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 1), (-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 2)], [(1, 6), (1, 10), (-1, 14)]⟩]
theorem olderRequiredTable23Binary6Chunk3_check :
    olderRequiredTable23Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False) = true := by decide
theorem olderRequiredTable23Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False olderRequiredTable23Binary6Chunk3 olderRequiredTable23Binary6Chunk3_check
def olderRequiredTable23Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 1), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 3)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(-1, 4), (1, 6), (1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 10), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 9)], [(1, 1)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 10)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 8)], [(1, 1)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 4)]⟩]
theorem olderRequiredTable23Binary6Chunk4_check :
    olderRequiredTable23Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False) = true := by decide
theorem olderRequiredTable23Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False olderRequiredTable23Binary6Chunk4 olderRequiredTable23Binary6Chunk4_check
def olderRequiredTable23Binary6Certificates : List TableSupportCertificate := olderRequiredTable23Binary6Chunk0 ++ (olderRequiredTable23Binary6Chunk1 ++ (olderRequiredTable23Binary6Chunk2 ++ (olderRequiredTable23Binary6Chunk3 ++ (olderRequiredTable23Binary6Chunk4))))
theorem olderRequiredTable23Binary6_all_checked : ∀ c ∈ olderRequiredTable23Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False := by
  intro c hc
  simp only [olderRequiredTable23Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary6Chunk0_checked c h0
  · exact olderRequiredTable23Binary6Chunk1_checked c h1
  · exact olderRequiredTable23Binary6Chunk2_checked c h2
  · exact olderRequiredTable23Binary6Chunk3_checked c h3
  · exact olderRequiredTable23Binary6Chunk4_checked c h4
theorem olderRequiredTable23Binary6_support_list_exact :
    olderRequiredTable23Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary6Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary6_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary6Zeros olderRequiredTable23Binary6False
    olderRequiredTable23Binary6Certificates 7 (by decide) olderRequiredTable23Binary6_all_checked olderRequiredTable23Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable23Binary7Zeros : Finset (Fin 16) := {0, 5, 7, 11, 13, 15}
def olderRequiredTable23Binary7False : Finset (Fin 16) := {2, 3, 8, 9}
def olderRequiredTable23Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4, 5, 6}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 7}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 8}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 5, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 8}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 6, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 8}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 4, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 7}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 8}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 6, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 8}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 7, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 5, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 8}, [(1, 3)], [(1, 5), (1, 11), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 7, 9}, [(1, 3)], [(1, 5), (1, 11), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 6, 8, 9}, [(1, 3)], [(1, 5), (1, 11), (-1, 13)]⟩,
  ⟨{0, 1, 2, 3, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 8}, [(1, 2)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 6, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 5, 7, 8}, [(1, 2), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary7Chunk0_check :
    olderRequiredTable23Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False) = true := by decide
theorem olderRequiredTable23Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable23Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False olderRequiredTable23Binary7Chunk0 olderRequiredTable23Binary7Chunk0_check
def olderRequiredTable23Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 8}, [(1, 2)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 7, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 5, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7, 8, 9}, [(1, 9)], [(1, 0), (-1, 7), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 7}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 5, 6, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 8}, [(1, 9)], [(1, 11)]⟩,
  ⟨{0, 1, 3, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 8}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 7, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6, 8, 9}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary7Chunk1_check :
    olderRequiredTable23Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False) = true := by decide
theorem olderRequiredTable23Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable23Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False olderRequiredTable23Binary7Chunk1 olderRequiredTable23Binary7Chunk1_check
def olderRequiredTable23Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 5), (1, 11), (-1, 13)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 1, 4, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 1, 5, 6, 7, 8, 9}, [(1, 9)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 7}, [(1, 2), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 8}, [(1, 9)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 6, 9}, [(1, 3)], [(1, 7)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 8}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 7, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 5), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 6, 8, 9}, [(1, 9)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 7, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7, 8, 9}, [(1, 8)], [(1, 0), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 7, 8}, [(1, 2), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩]
theorem olderRequiredTable23Binary7Chunk2_check :
    olderRequiredTable23Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False) = true := by decide
theorem olderRequiredTable23Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable23Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False olderRequiredTable23Binary7Chunk2 olderRequiredTable23Binary7Chunk2_check
def olderRequiredTable23Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6, 8, 9}, [(1, 3)], [(1, 0), (-1, 5), (1, 7)]⟩,
  ⟨{0, 2, 4, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 2, 5, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7, 8, 9}, [(1, 3), (1, 8)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 7}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 6, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 6, 7, 9}, [(1, 8)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary7Chunk3_check :
    olderRequiredTable23Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False) = true := by decide
theorem olderRequiredTable23Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable23Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False olderRequiredTable23Binary7Chunk3 olderRequiredTable23Binary7Chunk3_check
def olderRequiredTable23Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 3, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 5, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{1, 2, 5, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 8}, [(1, 9)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7, 8, 9}, [(1, 3)], [(-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 8}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6, 7, 9}, [(1, 3), (1, 9)], [(1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 6, 7, 8, 9}, [(1, 8)], [(1, 0)]⟩,
  ⟨{2, 3, 5, 6, 7, 8, 9}, [(1, 3)], [(1, 7), (1, 11), (-1, 15)]⟩,
  ⟨{2, 4, 5, 6, 7, 8, 9}, [(1, 3), (1, 9)], [(1, 0), (-1, 5), (1, 7), (1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem olderRequiredTable23Binary7Chunk4_check :
    olderRequiredTable23Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False) = true := by decide
theorem olderRequiredTable23Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable23Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False olderRequiredTable23Binary7Chunk4 olderRequiredTable23Binary7Chunk4_check
def olderRequiredTable23Binary7Certificates : List TableSupportCertificate := olderRequiredTable23Binary7Chunk0 ++ (olderRequiredTable23Binary7Chunk1 ++ (olderRequiredTable23Binary7Chunk2 ++ (olderRequiredTable23Binary7Chunk3 ++ (olderRequiredTable23Binary7Chunk4))))
theorem olderRequiredTable23Binary7_all_checked : ∀ c ∈ olderRequiredTable23Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False := by
  intro c hc
  simp only [olderRequiredTable23Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4
  · exact olderRequiredTable23Binary7Chunk0_checked c h0
  · exact olderRequiredTable23Binary7Chunk1_checked c h1
  · exact olderRequiredTable23Binary7Chunk2_checked c h2
  · exact olderRequiredTable23Binary7Chunk3_checked c h3
  · exact olderRequiredTable23Binary7Chunk4_checked c h4
theorem olderRequiredTable23Binary7_support_list_exact :
    olderRequiredTable23Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow3SupportList := by rfl
theorem olderRequiredTable23Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 7 → ∃ c ∈ olderRequiredTable23Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable23Binary7Certificates fixedNimplyRow3SupportList 7
    olderRequiredTable23Binary7_support_list_exact fixedNimplyRow3_coverage_check
theorem olderRequiredTable23Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    8 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable23Binary7Zeros olderRequiredTable23Binary7False
    olderRequiredTable23Binary7Certificates 7 (by decide) olderRequiredTable23Binary7_all_checked olderRequiredTable23Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable23Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    8 ≤ quboSupportSize q := by
  have h := olderRequiredTable23Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable23_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    8 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable23Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable23Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable23Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he5 he8 he9 he14 he15 hz0 hz4 hz6 hz10 hz13
  omega
theorem olderRequiredTable23Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 hz0 hz10
  have ha : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  omega
theorem olderRequiredTable23Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he4 he8 he9 he14 he15 hz1 hz5 hz7 hz11 hz12
  omega
theorem olderRequiredTable23Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 2| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he9 he14 hz1 hz5 hz7 hz11 hz12
  have ha : q 2 ≤ |q 2| := le_abs_self (q 2)
  omega
theorem olderRequiredTable23Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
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
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he8 he9 he15 hz0 hz4 hz6 hz11 hz12 hz14
  omega
theorem olderRequiredTable23Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary2_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 8| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he15 hz0 hz4 hz6 hz11 hz12
  have ha : q 8 ≤ |q 8| := le_abs_self (q 8)
  omega
theorem olderRequiredTable23Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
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
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he8 he9 he14 he15 hz1 hz5 hz7 hz10 hz13
  omega
theorem olderRequiredTable23Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary3_L1_dual q hn hz hb
  have ha0 : -q 0 ≤ |q 0| := neg_le_abs (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : -q 2 ≤ |q 2| := neg_le_abs (q 2)
  have ha3 : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable23Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 he15 hz1 hz5 hz7 hz10 hz13
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable23Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he14 he15 hz0 hz7 hz10 hz12
  omega
theorem olderRequiredTable23Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary4_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 5| := by
  have he2 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 2 := by
    have h := hb 2 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he8 hz0 hz10
  have ha : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  omega
theorem olderRequiredTable23Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he9 he14 he15 hz1 hz4 hz6 hz11 hz13
  omega
theorem olderRequiredTable23Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he9 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 9 := by
    have h := hb 9 (by decide)
    omega
  have he14 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 14 := by
    exact hn 14
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he9 he14 hz1 hz6 hz11 hz13
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable23Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he5 he8 he9 hz1 hz4 hz6 hz10 hz12 hz14
  omega
theorem olderRequiredTable23Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable23Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz6 := hz 6 (by decide : (6 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz10 := hz 10 (by decide : (10 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable23Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he8 hz1 hz4 hz6 hz10 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable23Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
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
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he2 he3 he4 he5 he8 he9 he15 hz0 hz7 hz11 hz13
  omega
theorem olderRequiredTable23Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : q 4 ≤ |q 4| := le_abs_self (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : -q 9 ≤ |q 9| := neg_le_abs (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable23Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable23Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable23Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 6| := by
  have he3 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 3 := by
    have h := hb 3 (by decide)
    omega
  have he5 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 5 := by
    exact hn 5
  have he8 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 8 := by
    have h := hb 8 (by decide)
    omega
  have he15 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 15 := by
    exact hn 15
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz7 := hz 7 (by decide : (7 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz11 := hz 11 (by decide : (11 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  have hz13 := hz 13 (by decide : (13 : Fin 16) ∈ olderRequiredTable23Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he3 he5 he8 he15 hz0 hz7 hz11 hz13
  have ha : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  omega
theorem olderRequiredTable23Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
    )
  exact h
theorem olderRequiredTable23Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
      · simp [olderRequiredTable23Binary0False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
    )
  exact h
theorem olderRequiredTable23Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
      · simp [olderRequiredTable23Binary1False] at hi
    )
  have hc := required183_vector_coefficient_bound q 2
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
    )
  exact h
theorem olderRequiredTable23Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
      · simp [olderRequiredTable23Binary2False] at hi
    )
  have hc := required183_vector_coefficient_bound q 8
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
    )
  exact h
theorem olderRequiredTable23Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
      · simp [olderRequiredTable23Binary3False] at hi
    )
  have hc := required183_vector_coefficient_bound q 3
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
    )
  exact h
theorem olderRequiredTable23Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
      · simp [olderRequiredTable23Binary4False] at hi
    )
  have hc := required183_vector_coefficient_bound q 5
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
    )
  exact h
theorem olderRequiredTable23Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
      · simp [olderRequiredTable23Binary5False] at hi
    )
  have hc := required183_vector_coefficient_bound q 0
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
    )
  exact h
theorem olderRequiredTable23Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable23Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
      · simp [olderRequiredTable23Binary6False] at hi
    )
  have hc := required183_vector_coefficient_bound q 9
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable23Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
    )
  exact h
theorem olderRequiredTable23Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable23Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable23Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc false false true true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable23Predicate henc true false false true (by decide)
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
      · simp [olderRequiredTable23Binary7False] at hi
    )
  have hc := required183_vector_coefficient_bound q 6
  have hthree : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast hthree
theorem olderRequiredTable23_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    12 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable23Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable23Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable23_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate))
    (hw : ∀ a b c, olderRequiredTable23Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable23Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable23Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable23SelectedWitness (a b c : Bool) : Bool := olderRequiredTable23Witness a b c
def olderRequiredTable23SelectedLiteral (a b c s : Bool) : Int := olderRequiredTable23Literal a b c s
def olderRequiredTable23SelectedTerms : List (QTerm 4) := olderRequiredTable23Terms
def olderRequiredTable23SelectedQubo : Quadratic 4 := olderRequiredTable23Qubo
theorem olderRequiredTable23Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable23SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable23SelectedLiteral a b c s := by
  exact olderRequiredTable23_literal_correct a b c s
theorem olderRequiredTable23Selected_literal_certificate : TernaryTableCertificate olderRequiredTable23SelectedLiteral olderRequiredTable23Predicate olderRequiredTable23SelectedWitness := olderRequiredTable23_literal_certificate
theorem olderRequiredTable23Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable23SelectedLiteral olderRequiredTable23Predicate olderRequiredTable23SelectedWitness := olderRequiredTable23_unit_cost_certificate
theorem olderRequiredTable23Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable23SelectedQubo)
    (fun x => if olderRequiredTable23Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable23Selected_literal_correct olderRequiredTable23Selected_unit_cost_certificate
theorem olderRequiredTable23Selected_metrics : quboSupportSize olderRequiredTable23SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable23SelectedQubo = 2 ∧
    olderRequiredTable23SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable23SelectedQubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable23_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable23Qubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable23_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable23Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable23Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable23Literal olderRequiredTable23Predicate olderRequiredTable23Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable23Qubo) (fun x => if olderRequiredTable23Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable23Qubo = 8 ∧ quboCoefficientBound olderRequiredTable23Qubo = 2 ∧ olderRequiredTable23Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable23Qubo (tableNonconstantIndex i)) = 12 ∧
    ternaryMinimumOneAuxiliary 237 ∧
    (∀ a b c s, olderRequiredTable23SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable23SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable23SelectedLiteral olderRequiredTable23Predicate olderRequiredTable23SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable23SelectedQubo) (fun x => if olderRequiredTable23Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable23SelectedQubo = 8 ∧ quboCoefficientBound olderRequiredTable23SelectedQubo = 2 ∧ olderRequiredTable23SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable23SelectedQubo (tableNonconstantIndex i)) = 12 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable23Predicate) →
      (∀ a b c, olderRequiredTable23Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable23Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable23SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable23SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable23SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable23_literal_correct, olderRequiredTable23_literal_certificate, olderRequiredTable23_realizes_unit_cost, olderRequiredTable23_coefficient_metrics.1,
    olderRequiredTable23_coefficient_metrics.2.1, olderRequiredTable23_coefficient_metrics.2.2, olderRequiredTable23_printed_L1, olderRequiredTable23_minimum_one_auxiliary,
    olderRequiredTable23Selected_literal_correct, olderRequiredTable23Selected_literal_certificate, olderRequiredTable23Selected_realizes_unit_cost,
    olderRequiredTable23Selected_metrics.1, olderRequiredTable23Selected_metrics.2.1, olderRequiredTable23Selected_metrics.2.2.1, olderRequiredTable23Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable23_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable23_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable23_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable23_coefficient_metrics.1, olderRequiredTable23Selected_metrics.1, olderRequiredTable23Selected_metrics.2.1, olderRequiredTable23Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
