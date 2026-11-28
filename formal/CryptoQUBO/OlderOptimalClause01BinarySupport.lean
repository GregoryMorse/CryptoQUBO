module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderOptimalClauses
public import CryptoQUBO.TernaryUniversality
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderOptimalClause01Binary0Zeros : Finset (Fin 16) := {2, 4, 6, 8, 10, 13, 15}
def olderOptimalClause01Binary0False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 4), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 6), (1, 8), (-1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary0Chunk0_check :
    olderOptimalClause01Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk0 olderOptimalClause01Binary0Chunk0_check
def olderOptimalClause01Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary0Chunk1_check :
    olderOptimalClause01Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk1 olderOptimalClause01Binary0Chunk1_check
def olderOptimalClause01Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary0Chunk2_check :
    olderOptimalClause01Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk2 olderOptimalClause01Binary0Chunk2_check
def olderOptimalClause01Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary0Chunk3_check :
    olderOptimalClause01Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk3 olderOptimalClause01Binary0Chunk3_check
def olderOptimalClause01Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary0Chunk4_check :
    olderOptimalClause01Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk4 olderOptimalClause01Binary0Chunk4_check
def olderOptimalClause01Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary0Chunk5_check :
    olderOptimalClause01Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk5 olderOptimalClause01Binary0Chunk5_check
def olderOptimalClause01Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary0Chunk6_check :
    olderOptimalClause01Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk6 olderOptimalClause01Binary0Chunk6_check
def olderOptimalClause01Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary0Chunk7_check :
    olderOptimalClause01Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk7 olderOptimalClause01Binary0Chunk7_check
def olderOptimalClause01Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary0Chunk8_check :
    olderOptimalClause01Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False) = true := by decide
theorem olderOptimalClause01Binary0Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary0Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False olderOptimalClause01Binary0Chunk8 olderOptimalClause01Binary0Chunk8_check
def olderOptimalClause01Binary0Certificates : List TableSupportCertificate := olderOptimalClause01Binary0Chunk0 ++ (olderOptimalClause01Binary0Chunk1 ++ (olderOptimalClause01Binary0Chunk2 ++ (olderOptimalClause01Binary0Chunk3 ++ (olderOptimalClause01Binary0Chunk4 ++ (olderOptimalClause01Binary0Chunk5 ++ (olderOptimalClause01Binary0Chunk6 ++ (olderOptimalClause01Binary0Chunk7 ++ (olderOptimalClause01Binary0Chunk8))))))))
theorem olderOptimalClause01Binary0_all_checked : ∀ c ∈ olderOptimalClause01Binary0Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False := by
  intro c hc
  simp only [olderOptimalClause01Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary0Chunk0_checked c h0
  · exact olderOptimalClause01Binary0Chunk1_checked c h1
  · exact olderOptimalClause01Binary0Chunk2_checked c h2
  · exact olderOptimalClause01Binary0Chunk3_checked c h3
  · exact olderOptimalClause01Binary0Chunk4_checked c h4
  · exact olderOptimalClause01Binary0Chunk5_checked c h5
  · exact olderOptimalClause01Binary0Chunk6_checked c h6
  · exact olderOptimalClause01Binary0Chunk7_checked c h7
  · exact olderOptimalClause01Binary0Chunk8_checked c h8
theorem olderOptimalClause01Binary0_support_list_exact :
    olderOptimalClause01Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary0Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary0_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary0Zeros olderOptimalClause01Binary0False
    olderOptimalClause01Binary0Certificates 4 (by decide) olderOptimalClause01Binary0_all_checked olderOptimalClause01Binary0_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
      · simp [olderOptimalClause01Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary1Zeros : Finset (Fin 16) := {3, 5, 7, 9, 11, 12, 14}
def olderOptimalClause01Binary1False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(2, 3), (-1, 5), (1, 9), (-2, 11), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 5), (1, 11), (-1, 14)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 7), (1, 9), (-1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(2, 3), (-1, 7), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(2, 3), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(2, 3), (-1, 5), (1, 9), (-2, 11), (1, 14)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(2, 3), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary1Chunk0_check :
    olderOptimalClause01Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk0 olderOptimalClause01Binary1Chunk0_check
def olderOptimalClause01Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(2, 3), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 5), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 1)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 3), (-1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 3), (1, 5), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 7), (-1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 3), (-1, 11), (1, 12)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary1Chunk1_check :
    olderOptimalClause01Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk1 olderOptimalClause01Binary1Chunk1_check
def olderOptimalClause01Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 3), (-1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 1)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(2, 5), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 5), (-1, 9), (1, 12)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 1)], [(1, 7), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 1)], [(1, 7), (1, 9), (-1, 11)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 3), (1, 5), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(2, 3), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 3), (-1, 11), (1, 14)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary1Chunk2_check :
    olderOptimalClause01Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk2 olderOptimalClause01Binary1Chunk2_check
def olderOptimalClause01Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 7, 8, 9}, [(2, 0)], [(2, 3), (1, 5), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 3), (-1, 7), (1, 12)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 3), (1, 5), (-2, 7), (1, 14)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(-1, 7), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 1)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(-1, 7), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 3), (-1, 7), (1, 12)]⟩]
theorem olderOptimalClause01Binary1Chunk3_check :
    olderOptimalClause01Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk3 olderOptimalClause01Binary1Chunk3_check
def olderOptimalClause01Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 3), (-1, 7), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(-1, 7), (2, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 1)], [(1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(2, 3), (-1, 7), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 3), (-1, 5), (1, 12)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 3), (-1, 5), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(-1, 5), (1, 9), (1, 12)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 1)], [(1, 5), (-1, 7), (1, 11)]⟩]
theorem olderOptimalClause01Binary1Chunk4_check :
    olderOptimalClause01Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk4 olderOptimalClause01Binary1Chunk4_check
def olderOptimalClause01Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11), (-1, 12), (1, 14)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 3), (-1, 7), (1, 14)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 1)], [(1, 5)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 1)], [(1, 9)]⟩]
theorem olderOptimalClause01Binary1Chunk5_check :
    olderOptimalClause01Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk5 olderOptimalClause01Binary1Chunk5_check
def olderOptimalClause01Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary1Chunk6_check :
    olderOptimalClause01Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk6 olderOptimalClause01Binary1Chunk6_check
def olderOptimalClause01Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 1)], [(1, 7)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 1)], [(1, 9)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 1)], [(1, 9)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 1)], [(1, 5)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 1)], [(1, 11)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 1)], [(1, 5), (-1, 7), (1, 11)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 12)]⟩]
theorem olderOptimalClause01Binary1Chunk7_check :
    olderOptimalClause01Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk7 olderOptimalClause01Binary1Chunk7_check
def olderOptimalClause01Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 12)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 12)]⟩]
theorem olderOptimalClause01Binary1Chunk8_check :
    olderOptimalClause01Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False) = true := by decide
theorem olderOptimalClause01Binary1Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary1Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False olderOptimalClause01Binary1Chunk8 olderOptimalClause01Binary1Chunk8_check
def olderOptimalClause01Binary1Certificates : List TableSupportCertificate := olderOptimalClause01Binary1Chunk0 ++ (olderOptimalClause01Binary1Chunk1 ++ (olderOptimalClause01Binary1Chunk2 ++ (olderOptimalClause01Binary1Chunk3 ++ (olderOptimalClause01Binary1Chunk4 ++ (olderOptimalClause01Binary1Chunk5 ++ (olderOptimalClause01Binary1Chunk6 ++ (olderOptimalClause01Binary1Chunk7 ++ (olderOptimalClause01Binary1Chunk8))))))))
theorem olderOptimalClause01Binary1_all_checked : ∀ c ∈ olderOptimalClause01Binary1Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False := by
  intro c hc
  simp only [olderOptimalClause01Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary1Chunk0_checked c h0
  · exact olderOptimalClause01Binary1Chunk1_checked c h1
  · exact olderOptimalClause01Binary1Chunk2_checked c h2
  · exact olderOptimalClause01Binary1Chunk3_checked c h3
  · exact olderOptimalClause01Binary1Chunk4_checked c h4
  · exact olderOptimalClause01Binary1Chunk5_checked c h5
  · exact olderOptimalClause01Binary1Chunk6_checked c h6
  · exact olderOptimalClause01Binary1Chunk7_checked c h7
  · exact olderOptimalClause01Binary1Chunk8_checked c h8
theorem olderOptimalClause01Binary1_support_list_exact :
    olderOptimalClause01Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary1Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary1_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary1Zeros olderOptimalClause01Binary1False
    olderOptimalClause01Binary1Certificates 4 (by decide) olderOptimalClause01Binary1_all_checked olderOptimalClause01Binary1_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause01Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
      · simp [olderOptimalClause01Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary2Zeros : Finset (Fin 16) := {2, 4, 6, 9, 11, 12, 14}
def olderOptimalClause01Binary2False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 4), (1, 11), (-1, 14)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 6), (1, 9), (-1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 4), (1, 11), (-1, 14)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary2Chunk0_check :
    olderOptimalClause01Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk0 olderOptimalClause01Binary2Chunk0_check
def olderOptimalClause01Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary2Chunk1_check :
    olderOptimalClause01Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk1 olderOptimalClause01Binary2Chunk1_check
def olderOptimalClause01Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary2Chunk2_check :
    olderOptimalClause01Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk2 olderOptimalClause01Binary2Chunk2_check
def olderOptimalClause01Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 2), (-1, 6), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩]
theorem olderOptimalClause01Binary2Chunk3_check :
    olderOptimalClause01Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk3 olderOptimalClause01Binary2Chunk3_check
def olderOptimalClause01Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary2Chunk4_check :
    olderOptimalClause01Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk4 olderOptimalClause01Binary2Chunk4_check
def olderOptimalClause01Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary2Chunk5_check :
    olderOptimalClause01Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk5 olderOptimalClause01Binary2Chunk5_check
def olderOptimalClause01Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary2Chunk6_check :
    olderOptimalClause01Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk6 olderOptimalClause01Binary2Chunk6_check
def olderOptimalClause01Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary2Chunk7_check :
    olderOptimalClause01Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk7 olderOptimalClause01Binary2Chunk7_check
def olderOptimalClause01Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary2Chunk8_check :
    olderOptimalClause01Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False) = true := by decide
theorem olderOptimalClause01Binary2Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary2Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False olderOptimalClause01Binary2Chunk8 olderOptimalClause01Binary2Chunk8_check
def olderOptimalClause01Binary2Certificates : List TableSupportCertificate := olderOptimalClause01Binary2Chunk0 ++ (olderOptimalClause01Binary2Chunk1 ++ (olderOptimalClause01Binary2Chunk2 ++ (olderOptimalClause01Binary2Chunk3 ++ (olderOptimalClause01Binary2Chunk4 ++ (olderOptimalClause01Binary2Chunk5 ++ (olderOptimalClause01Binary2Chunk6 ++ (olderOptimalClause01Binary2Chunk7 ++ (olderOptimalClause01Binary2Chunk8))))))))
theorem olderOptimalClause01Binary2_all_checked : ∀ c ∈ olderOptimalClause01Binary2Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False := by
  intro c hc
  simp only [olderOptimalClause01Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary2Chunk0_checked c h0
  · exact olderOptimalClause01Binary2Chunk1_checked c h1
  · exact olderOptimalClause01Binary2Chunk2_checked c h2
  · exact olderOptimalClause01Binary2Chunk3_checked c h3
  · exact olderOptimalClause01Binary2Chunk4_checked c h4
  · exact olderOptimalClause01Binary2Chunk5_checked c h5
  · exact olderOptimalClause01Binary2Chunk6_checked c h6
  · exact olderOptimalClause01Binary2Chunk7_checked c h7
  · exact olderOptimalClause01Binary2Chunk8_checked c h8
theorem olderOptimalClause01Binary2_support_list_exact :
    olderOptimalClause01Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary2Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary2_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary2Zeros olderOptimalClause01Binary2False
    olderOptimalClause01Binary2Certificates 4 (by decide) olderOptimalClause01Binary2_all_checked olderOptimalClause01Binary2_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause01Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
      · simp [olderOptimalClause01Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary3Zeros : Finset (Fin 16) := {3, 5, 7, 8, 10, 13, 15}
def olderOptimalClause01Binary3False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 7), (1, 8), (-1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 2, 9}, [(2, 0)], [(1, 3), (1, 5), (1, 8), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 7), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary3Chunk0_check :
    olderOptimalClause01Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk0 olderOptimalClause01Binary3Chunk0_check
def olderOptimalClause01Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{0, 1, 8, 9}, [(2, 0)], [(1, 3), (1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 3), (2, 8), (-1, 10), (-1, 13)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 7), (1, 8), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 5), (1, 10), (-1, 15)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 7), (1, 8), (-1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary3Chunk1_check :
    olderOptimalClause01Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk1 olderOptimalClause01Binary3Chunk1_check
def olderOptimalClause01Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 1)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 1)], [(1, 7)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary3Chunk2_check :
    olderOptimalClause01Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk2 olderOptimalClause01Binary3Chunk2_check
def olderOptimalClause01Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 7), (1, 10), (-1, 15)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 5), (-1, 7)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 5), (1, 10), (-1, 13)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary3Chunk3_check :
    olderOptimalClause01Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk3 olderOptimalClause01Binary3Chunk3_check
def olderOptimalClause01Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary3Chunk4_check :
    olderOptimalClause01Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk4 olderOptimalClause01Binary3Chunk4_check
def olderOptimalClause01Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary3Chunk5_check :
    olderOptimalClause01Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk5 olderOptimalClause01Binary3Chunk5_check
def olderOptimalClause01Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary3Chunk6_check :
    olderOptimalClause01Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk6 olderOptimalClause01Binary3Chunk6_check
def olderOptimalClause01Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary3Chunk7_check :
    olderOptimalClause01Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk7 olderOptimalClause01Binary3Chunk7_check
def olderOptimalClause01Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary3Chunk8_check :
    olderOptimalClause01Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False) = true := by decide
theorem olderOptimalClause01Binary3Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary3Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False olderOptimalClause01Binary3Chunk8 olderOptimalClause01Binary3Chunk8_check
def olderOptimalClause01Binary3Certificates : List TableSupportCertificate := olderOptimalClause01Binary3Chunk0 ++ (olderOptimalClause01Binary3Chunk1 ++ (olderOptimalClause01Binary3Chunk2 ++ (olderOptimalClause01Binary3Chunk3 ++ (olderOptimalClause01Binary3Chunk4 ++ (olderOptimalClause01Binary3Chunk5 ++ (olderOptimalClause01Binary3Chunk6 ++ (olderOptimalClause01Binary3Chunk7 ++ (olderOptimalClause01Binary3Chunk8))))))))
theorem olderOptimalClause01Binary3_all_checked : ∀ c ∈ olderOptimalClause01Binary3Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False := by
  intro c hc
  simp only [olderOptimalClause01Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary3Chunk0_checked c h0
  · exact olderOptimalClause01Binary3Chunk1_checked c h1
  · exact olderOptimalClause01Binary3Chunk2_checked c h2
  · exact olderOptimalClause01Binary3Chunk3_checked c h3
  · exact olderOptimalClause01Binary3Chunk4_checked c h4
  · exact olderOptimalClause01Binary3Chunk5_checked c h5
  · exact olderOptimalClause01Binary3Chunk6_checked c h6
  · exact olderOptimalClause01Binary3Chunk7_checked c h7
  · exact olderOptimalClause01Binary3Chunk8_checked c h8
theorem olderOptimalClause01Binary3_support_list_exact :
    olderOptimalClause01Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary3Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary3_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary3Zeros olderOptimalClause01Binary3False
    olderOptimalClause01Binary3Certificates 4 (by decide) olderOptimalClause01Binary3_all_checked olderOptimalClause01Binary3_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
      · simp [olderOptimalClause01Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary4Zeros : Finset (Fin 16) := {2, 5, 7, 8, 10, 12, 14}
def olderOptimalClause01Binary4False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 5), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 5), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 7), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 5), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary4Chunk0_check :
    olderOptimalClause01Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk0 olderOptimalClause01Binary4Chunk0_check
def olderOptimalClause01Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 2), (1, 8), (-1, 10)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 2), (-1, 10), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 2), (-1, 10), (1, 12)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary4Chunk1_check :
    olderOptimalClause01Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk1 olderOptimalClause01Binary4Chunk1_check
def olderOptimalClause01Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary4Chunk2_check :
    olderOptimalClause01Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk2 olderOptimalClause01Binary4Chunk2_check
def olderOptimalClause01Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary4Chunk3_check :
    olderOptimalClause01Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk3 olderOptimalClause01Binary4Chunk3_check
def olderOptimalClause01Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary4Chunk4_check :
    olderOptimalClause01Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk4 olderOptimalClause01Binary4Chunk4_check
def olderOptimalClause01Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary4Chunk5_check :
    olderOptimalClause01Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk5 olderOptimalClause01Binary4Chunk5_check
def olderOptimalClause01Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary4Chunk6_check :
    olderOptimalClause01Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk6 olderOptimalClause01Binary4Chunk6_check
def olderOptimalClause01Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary4Chunk7_check :
    olderOptimalClause01Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk7 olderOptimalClause01Binary4Chunk7_check
def olderOptimalClause01Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary4Chunk8_check :
    olderOptimalClause01Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False) = true := by decide
theorem olderOptimalClause01Binary4Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary4Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False olderOptimalClause01Binary4Chunk8 olderOptimalClause01Binary4Chunk8_check
def olderOptimalClause01Binary4Certificates : List TableSupportCertificate := olderOptimalClause01Binary4Chunk0 ++ (olderOptimalClause01Binary4Chunk1 ++ (olderOptimalClause01Binary4Chunk2 ++ (olderOptimalClause01Binary4Chunk3 ++ (olderOptimalClause01Binary4Chunk4 ++ (olderOptimalClause01Binary4Chunk5 ++ (olderOptimalClause01Binary4Chunk6 ++ (olderOptimalClause01Binary4Chunk7 ++ (olderOptimalClause01Binary4Chunk8))))))))
theorem olderOptimalClause01Binary4_all_checked : ∀ c ∈ olderOptimalClause01Binary4Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False := by
  intro c hc
  simp only [olderOptimalClause01Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary4Chunk0_checked c h0
  · exact olderOptimalClause01Binary4Chunk1_checked c h1
  · exact olderOptimalClause01Binary4Chunk2_checked c h2
  · exact olderOptimalClause01Binary4Chunk3_checked c h3
  · exact olderOptimalClause01Binary4Chunk4_checked c h4
  · exact olderOptimalClause01Binary4Chunk5_checked c h5
  · exact olderOptimalClause01Binary4Chunk6_checked c h6
  · exact olderOptimalClause01Binary4Chunk7_checked c h7
  · exact olderOptimalClause01Binary4Chunk8_checked c h8
theorem olderOptimalClause01Binary4_support_list_exact :
    olderOptimalClause01Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary4Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary4_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary4Zeros olderOptimalClause01Binary4False
    olderOptimalClause01Binary4Certificates 4 (by decide) olderOptimalClause01Binary4_all_checked olderOptimalClause01Binary4_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause01Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
      · simp [olderOptimalClause01Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary5Zeros : Finset (Fin 16) := {3, 4, 6, 9, 11, 13, 15}
def olderOptimalClause01Binary5False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 6), (1, 9), (-1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 3), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 6), (1, 9), (-1, 13)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary5Chunk0_check :
    olderOptimalClause01Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk0 olderOptimalClause01Binary5Chunk0_check
def olderOptimalClause01Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 7, 9}, [(2, 0)], [(1, 3), (1, 6), (1, 9), (-1, 15)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary5Chunk1_check :
    olderOptimalClause01Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk1 olderOptimalClause01Binary5Chunk1_check
def olderOptimalClause01Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary5Chunk2_check :
    olderOptimalClause01Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk2 olderOptimalClause01Binary5Chunk2_check
def olderOptimalClause01Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(-1, 3), (1, 6), (2, 9), (-1, 13)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 6), (1, 9), (-1, 15)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 1)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 4), (1, 11), (-1, 15)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 3), (1, 4), (-1, 6)]⟩]
theorem olderOptimalClause01Binary5Chunk3_check :
    olderOptimalClause01Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk3 olderOptimalClause01Binary5Chunk3_check
def olderOptimalClause01Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 6), (1, 9), (-1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 3), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 1)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 4), (1, 11), (-1, 13)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 1)], [(1, 3)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 1)], [(1, 11)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 13)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 1)], [(1, 11), (1, 13), (-1, 15)]⟩]
theorem olderOptimalClause01Binary5Chunk4_check :
    olderOptimalClause01Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk4 olderOptimalClause01Binary5Chunk4_check
def olderOptimalClause01Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 6), (1, 11), (-1, 15)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 3), (1, 9), (-1, 11)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary5Chunk5_check :
    olderOptimalClause01Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk5 olderOptimalClause01Binary5Chunk5_check
def olderOptimalClause01Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary5Chunk6_check :
    olderOptimalClause01Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk6 olderOptimalClause01Binary5Chunk6_check
def olderOptimalClause01Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary5Chunk7_check :
    olderOptimalClause01Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk7 olderOptimalClause01Binary5Chunk7_check
def olderOptimalClause01Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary5Chunk8_check :
    olderOptimalClause01Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False) = true := by decide
theorem olderOptimalClause01Binary5Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary5Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False olderOptimalClause01Binary5Chunk8 olderOptimalClause01Binary5Chunk8_check
def olderOptimalClause01Binary5Certificates : List TableSupportCertificate := olderOptimalClause01Binary5Chunk0 ++ (olderOptimalClause01Binary5Chunk1 ++ (olderOptimalClause01Binary5Chunk2 ++ (olderOptimalClause01Binary5Chunk3 ++ (olderOptimalClause01Binary5Chunk4 ++ (olderOptimalClause01Binary5Chunk5 ++ (olderOptimalClause01Binary5Chunk6 ++ (olderOptimalClause01Binary5Chunk7 ++ (olderOptimalClause01Binary5Chunk8))))))))
theorem olderOptimalClause01Binary5_all_checked : ∀ c ∈ olderOptimalClause01Binary5Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False := by
  intro c hc
  simp only [olderOptimalClause01Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary5Chunk0_checked c h0
  · exact olderOptimalClause01Binary5Chunk1_checked c h1
  · exact olderOptimalClause01Binary5Chunk2_checked c h2
  · exact olderOptimalClause01Binary5Chunk3_checked c h3
  · exact olderOptimalClause01Binary5Chunk4_checked c h4
  · exact olderOptimalClause01Binary5Chunk5_checked c h5
  · exact olderOptimalClause01Binary5Chunk6_checked c h6
  · exact olderOptimalClause01Binary5Chunk7_checked c h7
  · exact olderOptimalClause01Binary5Chunk8_checked c h8
theorem olderOptimalClause01Binary5_support_list_exact :
    olderOptimalClause01Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary5Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary5_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary5Zeros olderOptimalClause01Binary5False
    olderOptimalClause01Binary5Certificates 4 (by decide) olderOptimalClause01Binary5_all_checked olderOptimalClause01Binary5_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
      · simp [olderOptimalClause01Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary6Zeros : Finset (Fin 16) := {3, 4, 6, 8, 10, 12, 14}
def olderOptimalClause01Binary6False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 4), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 3), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 6), (1, 8), (-1, 14)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 1)], [(1, 3)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 6), (1, 8), (-1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0), (1, 15)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary6Chunk0_check :
    olderOptimalClause01Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk0 olderOptimalClause01Binary6Chunk0_check
def olderOptimalClause01Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 4), (1, 10), (-1, 12)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 6), (1, 10), (-1, 14)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary6Chunk1_check :
    olderOptimalClause01Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk1 olderOptimalClause01Binary6Chunk1_check
def olderOptimalClause01Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩]
theorem olderOptimalClause01Binary6Chunk2_check :
    olderOptimalClause01Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk2 olderOptimalClause01Binary6Chunk2_check
def olderOptimalClause01Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary6Chunk3_check :
    olderOptimalClause01Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk3 olderOptimalClause01Binary6Chunk3_check
def olderOptimalClause01Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 8)]⟩]
theorem olderOptimalClause01Binary6Chunk4_check :
    olderOptimalClause01Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk4 olderOptimalClause01Binary6Chunk4_check
def olderOptimalClause01Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 8)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary6Chunk5_check :
    olderOptimalClause01Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk5 olderOptimalClause01Binary6Chunk5_check
def olderOptimalClause01Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary6Chunk6_check :
    olderOptimalClause01Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk6 olderOptimalClause01Binary6Chunk6_check
def olderOptimalClause01Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary6Chunk7_check :
    olderOptimalClause01Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk7 olderOptimalClause01Binary6Chunk7_check
def olderOptimalClause01Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 3)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem olderOptimalClause01Binary6Chunk8_check :
    olderOptimalClause01Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False) = true := by decide
theorem olderOptimalClause01Binary6Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary6Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False olderOptimalClause01Binary6Chunk8 olderOptimalClause01Binary6Chunk8_check
def olderOptimalClause01Binary6Certificates : List TableSupportCertificate := olderOptimalClause01Binary6Chunk0 ++ (olderOptimalClause01Binary6Chunk1 ++ (olderOptimalClause01Binary6Chunk2 ++ (olderOptimalClause01Binary6Chunk3 ++ (olderOptimalClause01Binary6Chunk4 ++ (olderOptimalClause01Binary6Chunk5 ++ (olderOptimalClause01Binary6Chunk6 ++ (olderOptimalClause01Binary6Chunk7 ++ (olderOptimalClause01Binary6Chunk8))))))))
theorem olderOptimalClause01Binary6_all_checked : ∀ c ∈ olderOptimalClause01Binary6Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False := by
  intro c hc
  simp only [olderOptimalClause01Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary6Chunk0_checked c h0
  · exact olderOptimalClause01Binary6Chunk1_checked c h1
  · exact olderOptimalClause01Binary6Chunk2_checked c h2
  · exact olderOptimalClause01Binary6Chunk3_checked c h3
  · exact olderOptimalClause01Binary6Chunk4_checked c h4
  · exact olderOptimalClause01Binary6Chunk5_checked c h5
  · exact olderOptimalClause01Binary6Chunk6_checked c h6
  · exact olderOptimalClause01Binary6Chunk7_checked c h7
  · exact olderOptimalClause01Binary6Chunk8_checked c h8
theorem olderOptimalClause01Binary6_support_list_exact :
    olderOptimalClause01Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary6Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary6_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary6Zeros olderOptimalClause01Binary6False
    olderOptimalClause01Binary6Certificates 4 (by decide) olderOptimalClause01Binary6_all_checked olderOptimalClause01Binary6_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderOptimalClause01Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
      · simp [olderOptimalClause01Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderOptimalClause01Binary7Zeros : Finset (Fin 16) := {2, 5, 7, 9, 11, 13, 15}
def olderOptimalClause01Binary7False : Finset (Fin 16) := {0, 1}
def olderOptimalClause01Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 0)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary7Chunk0_check :
    olderOptimalClause01Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk0_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk0, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk0 olderOptimalClause01Binary7Chunk0_check
def olderOptimalClause01Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 0)], [(1, 2), (-1, 11), (1, 13)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 0)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary7Chunk1_check :
    olderOptimalClause01Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk1_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk1, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk1 olderOptimalClause01Binary7Chunk1_check
def olderOptimalClause01Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 0)], [(1, 7), (1, 11), (1, 13), (-2, 15)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary7Chunk2_check :
    olderOptimalClause01Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk2_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk2, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk2 olderOptimalClause01Binary7Chunk2_check
def olderOptimalClause01Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 0)], [(1, 2), (-1, 7), (1, 9), (-1, 11), (1, 15)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩]
theorem olderOptimalClause01Binary7Chunk3_check :
    olderOptimalClause01Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk3_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk3, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk3 olderOptimalClause01Binary7Chunk3_check
def olderOptimalClause01Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 0)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 0)], [(1, 7), (1, 11), (1, 13), (-2, 15)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary7Chunk4_check :
    olderOptimalClause01Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk4_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk4, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk4 olderOptimalClause01Binary7Chunk4_check
def olderOptimalClause01Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 0)], [(1, 2), (-1, 7), (1, 9)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩]
theorem olderOptimalClause01Binary7Chunk5_check :
    olderOptimalClause01Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk5_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk5, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk5 olderOptimalClause01Binary7Chunk5_check
def olderOptimalClause01Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 1)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 0)], [(1, 2), (1, 5), (-1, 7)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 0)], [(1, 2), (-1, 7), (-1, 11), (1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 0)], [(1, 2), (-1, 7), (1, 13)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 1)], [(1, 13)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 0)], [(1, 2), (-1, 11), (1, 13)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 1)], [(1, 7), (1, 13), (-1, 15)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 1)], [(1, 13)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 1)], [(1, 11), (1, 13), (-1, 15)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 13), (-1, 15)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 0)], [(1, 5), (1, 11), (-1, 15)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 0)], [(1, 5)]⟩]
theorem olderOptimalClause01Binary7Chunk6_check :
    olderOptimalClause01Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk6_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk6, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk6 olderOptimalClause01Binary7Chunk6_check
def olderOptimalClause01Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 0)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 0)], [(1, 5)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 0)], [(1, 7), (1, 9), (-1, 15)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary7Chunk7_check :
    olderOptimalClause01Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk7_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk7, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk7 olderOptimalClause01Binary7Chunk7_check
def olderOptimalClause01Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem olderOptimalClause01Binary7Chunk8_check :
    olderOptimalClause01Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False) = true := by decide
theorem olderOptimalClause01Binary7Chunk8_checked : ∀ c ∈ olderOptimalClause01Binary7Chunk8, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False olderOptimalClause01Binary7Chunk8 olderOptimalClause01Binary7Chunk8_check
def olderOptimalClause01Binary7Certificates : List TableSupportCertificate := olderOptimalClause01Binary7Chunk0 ++ (olderOptimalClause01Binary7Chunk1 ++ (olderOptimalClause01Binary7Chunk2 ++ (olderOptimalClause01Binary7Chunk3 ++ (olderOptimalClause01Binary7Chunk4 ++ (olderOptimalClause01Binary7Chunk5 ++ (olderOptimalClause01Binary7Chunk6 ++ (olderOptimalClause01Binary7Chunk7 ++ (olderOptimalClause01Binary7Chunk8))))))))
theorem olderOptimalClause01Binary7_all_checked : ∀ c ∈ olderOptimalClause01Binary7Certificates, c.Checked fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False := by
  intro c hc
  simp only [olderOptimalClause01Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact olderOptimalClause01Binary7Chunk0_checked c h0
  · exact olderOptimalClause01Binary7Chunk1_checked c h1
  · exact olderOptimalClause01Binary7Chunk2_checked c h2
  · exact olderOptimalClause01Binary7Chunk3_checked c h3
  · exact olderOptimalClause01Binary7Chunk4_checked c h4
  · exact olderOptimalClause01Binary7Chunk5_checked c h5
  · exact olderOptimalClause01Binary7Chunk6_checked c h6
  · exact olderOptimalClause01Binary7Chunk7_checked c h7
  · exact olderOptimalClause01Binary7Chunk8_checked c h8
theorem olderOptimalClause01Binary7_support_list_exact :
    olderOptimalClause01Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow6SupportList := by rfl
theorem olderOptimalClause01Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 → ∃ c ∈ olderOptimalClause01Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderOptimalClause01Binary7Certificates fixedNimplyRow6SupportList 4
    olderOptimalClause01Binary7_support_list_exact fixedNimplyRow6_coverage_check
theorem olderOptimalClause01Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderOptimalClause01Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderOptimalClause01Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderOptimalClause01Binary7Zeros olderOptimalClause01Binary7False
    olderOptimalClause01Binary7Certificates 4 (by decide) olderOptimalClause01Binary7_all_checked olderOptimalClause01Binary7_support_coverage q hn hz hb
  omega
theorem olderOptimalClause01Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    5 ≤ quboSupportSize q := by
  have h := olderOptimalClause01Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true true (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false true (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderOptimalClause01Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderOptimalClause01Predicate henc false false false true (by decide)
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
      · simp [olderOptimalClause01Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderOptimalClause01_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    5 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderOptimalClause01Binary0_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary1_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary2_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary3_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary4_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary5_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary6_minimum_qubo_support q henc hw
  · exact olderOptimalClause01Binary7_minimum_qubo_support q henc hw
theorem olderOptimalClause01_source_binary_support_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboSupportSize olderOptimalClause01Qubo ≤ quboSupportSize q := by
  rw [olderOptimalClause01_coefficient_metrics.1]
  exact olderOptimalClause01_source_binary_support_lower_bound fa fb fs q henc hw
theorem olderOptimalClause01_source_binary_magnitude_optimal
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate))
    (hw : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    quboCoefficientBound olderOptimalClause01Qubo ≤ quboCoefficientBound q := by
  rw [olderOptimalClause01_coefficient_metrics.2.1]
  apply qubo_nonzero_support_coefficient_bound
  have h := olderOptimalClause01_source_binary_support_lower_bound fa fb fs q henc hw
  omega

/-- Source-facing full original row: printed OR witness/literal, unit violation
cost, exact offset/metrics, minimum auxiliary count and both unbounded bounds
against EVERY admissible universal binary function of the chosen source pair. -/
theorem olderOptimalClause01_full_original_source_row :
    (∀ a b c s, olderOptimalClause01Qubo.eval (ternaryAuxiliaryAssignment a b c s) =
      olderOptimalClause01Literal a b c s) ∧
    TernaryTableCertificate olderOptimalClause01Literal olderOptimalClause01Predicate olderOptimalClause01Witness ∧
    RealizesCost (ternaryTableEnergy olderOptimalClause01Qubo)
      (fun x => if olderOptimalClause01Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    ternaryMinimumOneAuxiliary 254 ∧
    (quboSupportSize olderOptimalClause01Qubo = 5 ∧
      quboCoefficientBound olderOptimalClause01Qubo = 1 ∧ olderOptimalClause01Qubo.constant = 1) ∧
    (∀ (g : Bool → Bool → Bool),
      (∃ fa fb fs, ∀ a b, g a b = ternaryBinaryWitness fa fb fs a b) →
      ∀ q : Quadratic 4,
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderOptimalClause01Predicate) →
      (∀ a b c, olderOptimalClause01Predicate a b c = true →
        q.eval (ternaryAuxiliaryAssignment a b c (g a b)) = 0) →
      quboSupportSize olderOptimalClause01Qubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderOptimalClause01Qubo ≤ quboCoefficientBound q) := by
  refine ⟨olderOptimalClause01_literal_correct, olderOptimalClause01_literal_certificate,
    olderOptimalClause01_realizes_unit_cost, olderOptimalClause01_minimum_one_auxiliary,
    olderOptimalClause01_coefficient_metrics, ?_⟩
  intro g hg q henc hw
  obtain ⟨fa, fb, fs, heq⟩ := hg
  have hw' : ∀ a b c, olderOptimalClause01Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0 := by
    intro a b c hp
    rw [← heq a b]
    exact hw a b c hp
  exact ⟨olderOptimalClause01_source_binary_support_optimal fa fb fs q henc hw',
    olderOptimalClause01_source_binary_magnitude_optimal fa fb fs q henc hw'⟩
end CryptoQUBO
