module
public import CryptoQUBO.FixedNimplyTableOptimality
public import CryptoQUBO.OlderRequiredTables
public import CryptoQUBO.TernaryUniversality
public import CryptoQUBO.OlderSynthesisObjective
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
open scoped BigOperators
-- All eight source binary substitutions on (a,b); unbounded integer coefficients/offset.
-- Reuse the accepted universal features, arbitrary-support soundness, and size-four coverage.
def olderRequiredTable18Binary0Zeros : Finset (Fin 16) := {0, 2, 4, 8, 13, 15}
def olderRequiredTable18Binary0False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary0Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk0_check :
    olderRequiredTable18Binary0Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk0 olderRequiredTable18Binary0Chunk0_check
def olderRequiredTable18Binary0Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 11)], [(1, 0), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary0Chunk1_check :
    olderRequiredTable18Binary0Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk1 olderRequiredTable18Binary0Chunk1_check
def olderRequiredTable18Binary0Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk2_check :
    olderRequiredTable18Binary0Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk2 olderRequiredTable18Binary0Chunk2_check
def olderRequiredTable18Binary0Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary0Chunk3_check :
    olderRequiredTable18Binary0Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk3 olderRequiredTable18Binary0Chunk3_check
def olderRequiredTable18Binary0Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 8), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary0Chunk4_check :
    olderRequiredTable18Binary0Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk4 olderRequiredTable18Binary0Chunk4_check
def olderRequiredTable18Binary0Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11)], [(1, 0), (1, 8), (-1, 13), (2, 15)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11)], [(2, 0), (-1, 13), (2, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 11)], [(1, 0), (-1, 4), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 11)], [(1, 2), (-1, 4), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk5_check :
    olderRequiredTable18Binary0Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk5 olderRequiredTable18Binary0Chunk5_check
def olderRequiredTable18Binary0Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 11)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 0), (-1, 13), (2, 15)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary0Chunk6_check :
    olderRequiredTable18Binary0Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk6 olderRequiredTable18Binary0Chunk6_check
def olderRequiredTable18Binary0Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk7_check :
    olderRequiredTable18Binary0Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk7 olderRequiredTable18Binary0Chunk7_check
def olderRequiredTable18Binary0Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11)], [(2, 0), (-1, 13), (2, 15)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11)], [(1, 0), (1, 4), (-1, 13), (2, 15)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk8_check :
    olderRequiredTable18Binary0Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk8 olderRequiredTable18Binary0Chunk8_check
def olderRequiredTable18Binary0Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 7), (1, 10), (1, 11)], [(1, 0), (1, 2), (-1, 13), (2, 15)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 11)], [(1, 0), (1, 2), (-1, 13), (2, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 7), (1, 10), (1, 12)], [(2, 0), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary0Chunk9_check :
    olderRequiredTable18Binary0Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk9 olderRequiredTable18Binary0Chunk9_check
def olderRequiredTable18Binary0Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 7), (1, 10), (1, 11)], [(3, 0), (-1, 13), (2, 15)]⟩]
theorem olderRequiredTable18Binary0Chunk10_check :
    olderRequiredTable18Binary0Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False) = true := by decide
theorem olderRequiredTable18Binary0Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary0Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False olderRequiredTable18Binary0Chunk10 olderRequiredTable18Binary0Chunk10_check
def olderRequiredTable18Binary0Certificates : List TableSupportCertificate := olderRequiredTable18Binary0Chunk0 ++ (olderRequiredTable18Binary0Chunk1 ++ (olderRequiredTable18Binary0Chunk2 ++ (olderRequiredTable18Binary0Chunk3 ++ (olderRequiredTable18Binary0Chunk4 ++ (olderRequiredTable18Binary0Chunk5 ++ (olderRequiredTable18Binary0Chunk6 ++ (olderRequiredTable18Binary0Chunk7 ++ (olderRequiredTable18Binary0Chunk8 ++ (olderRequiredTable18Binary0Chunk9 ++ (olderRequiredTable18Binary0Chunk10))))))))))
theorem olderRequiredTable18Binary0_all_checked : ∀ c ∈ olderRequiredTable18Binary0Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False := by
  intro c hc
  simp only [olderRequiredTable18Binary0Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary0Chunk0_checked c h0
  · exact olderRequiredTable18Binary0Chunk1_checked c h1
  · exact olderRequiredTable18Binary0Chunk2_checked c h2
  · exact olderRequiredTable18Binary0Chunk3_checked c h3
  · exact olderRequiredTable18Binary0Chunk4_checked c h4
  · exact olderRequiredTable18Binary0Chunk5_checked c h5
  · exact olderRequiredTable18Binary0Chunk6_checked c h6
  · exact olderRequiredTable18Binary0Chunk7_checked c h7
  · exact olderRequiredTable18Binary0Chunk8_checked c h8
  · exact olderRequiredTable18Binary0Chunk9_checked c h9
  · exact olderRequiredTable18Binary0Chunk10_checked c h10
theorem olderRequiredTable18Binary0_support_list_exact :
    olderRequiredTable18Binary0Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary0_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary0Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary0Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary0_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary0_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary0Zeros olderRequiredTable18Binary0False
    olderRequiredTable18Binary0Certificates 5 (by decide) olderRequiredTable18Binary0_all_checked olderRequiredTable18Binary0_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary0_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary0_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary1Zeros : Finset (Fin 16) := {1, 3, 5, 9, 12, 14}
def olderRequiredTable18Binary1False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(1, 3), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(1, 3), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 11)], [(1, 9)]⟩]
theorem olderRequiredTable18Binary1Chunk0_check :
    olderRequiredTable18Binary1Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk0 olderRequiredTable18Binary1Chunk0_check
def olderRequiredTable18Binary1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk1_check :
    olderRequiredTable18Binary1Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk1 olderRequiredTable18Binary1Chunk1_check
def olderRequiredTable18Binary1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 1), (-1, 9), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 10)], [(1, 1), (-1, 5), (1, 12)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk2_check :
    olderRequiredTable18Binary1Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk2 olderRequiredTable18Binary1Chunk2_check
def olderRequiredTable18Binary1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 11)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk3_check :
    olderRequiredTable18Binary1Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk3 olderRequiredTable18Binary1Chunk3_check
def olderRequiredTable18Binary1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 7)], [(1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 7), (1, 11)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 5), (-1, 9), (1, 12), (1, 14)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 1), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩]
theorem olderRequiredTable18Binary1Chunk4_check :
    olderRequiredTable18Binary1Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk4 olderRequiredTable18Binary1Chunk4_check
def olderRequiredTable18Binary1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6), (1, 11)], [(-1, 1), (1, 3), (1, 9), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 1), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk5_check :
    olderRequiredTable18Binary1Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk5 olderRequiredTable18Binary1Chunk5_check
def olderRequiredTable18Binary1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 11)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 11)], [(1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩]
theorem olderRequiredTable18Binary1Chunk6_check :
    olderRequiredTable18Binary1Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk6 olderRequiredTable18Binary1Chunk6_check
def olderRequiredTable18Binary1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 11)], [(1, 9), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 5), (1, 9), (1, 12), (1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 1), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 10)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk7_check :
    olderRequiredTable18Binary1Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk7 olderRequiredTable18Binary1Chunk7_check
def olderRequiredTable18Binary1Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 12), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 12), (1, 14)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk8_check :
    olderRequiredTable18Binary1Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk8 olderRequiredTable18Binary1Chunk8_check
def olderRequiredTable18Binary1Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(-1, 1), (1, 3), (1, 5), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 7), (1, 11)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 7), (1, 11)], [(1, 5), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 7), (1, 11)], [(2, 3), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 7)], [(1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩]
theorem olderRequiredTable18Binary1Chunk9_check :
    olderRequiredTable18Binary1Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk9 olderRequiredTable18Binary1Chunk9_check
def olderRequiredTable18Binary1Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 7)], [(1, 3), (1, 5), (-1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 12), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 12), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 12), (1, 14)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩]
theorem olderRequiredTable18Binary1Chunk10_check :
    olderRequiredTable18Binary1Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False) = true := by decide
theorem olderRequiredTable18Binary1Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary1Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False olderRequiredTable18Binary1Chunk10 olderRequiredTable18Binary1Chunk10_check
def olderRequiredTable18Binary1Certificates : List TableSupportCertificate := olderRequiredTable18Binary1Chunk0 ++ (olderRequiredTable18Binary1Chunk1 ++ (olderRequiredTable18Binary1Chunk2 ++ (olderRequiredTable18Binary1Chunk3 ++ (olderRequiredTable18Binary1Chunk4 ++ (olderRequiredTable18Binary1Chunk5 ++ (olderRequiredTable18Binary1Chunk6 ++ (olderRequiredTable18Binary1Chunk7 ++ (olderRequiredTable18Binary1Chunk8 ++ (olderRequiredTable18Binary1Chunk9 ++ (olderRequiredTable18Binary1Chunk10))))))))))
theorem olderRequiredTable18Binary1_all_checked : ∀ c ∈ olderRequiredTable18Binary1Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False := by
  intro c hc
  simp only [olderRequiredTable18Binary1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary1Chunk0_checked c h0
  · exact olderRequiredTable18Binary1Chunk1_checked c h1
  · exact olderRequiredTable18Binary1Chunk2_checked c h2
  · exact olderRequiredTable18Binary1Chunk3_checked c h3
  · exact olderRequiredTable18Binary1Chunk4_checked c h4
  · exact olderRequiredTable18Binary1Chunk5_checked c h5
  · exact olderRequiredTable18Binary1Chunk6_checked c h6
  · exact olderRequiredTable18Binary1Chunk7_checked c h7
  · exact olderRequiredTable18Binary1Chunk8_checked c h8
  · exact olderRequiredTable18Binary1Chunk9_checked c h9
  · exact olderRequiredTable18Binary1Chunk10_checked c h10
theorem olderRequiredTable18Binary1_support_list_exact :
    olderRequiredTable18Binary1Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary1Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary1Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary1_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary1Zeros olderRequiredTable18Binary1False
    olderRequiredTable18Binary1Certificates 5 (by decide) olderRequiredTable18Binary1_all_checked olderRequiredTable18Binary1_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary1_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary1_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary2Zeros : Finset (Fin 16) := {0, 2, 4, 9, 12, 14}
def olderRequiredTable18Binary2False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 10)], [(1, 2), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(1, 2), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary2Chunk0_check :
    olderRequiredTable18Binary2Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk0 olderRequiredTable18Binary2Chunk0_check
def olderRequiredTable18Binary2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary2Chunk1_check :
    olderRequiredTable18Binary2Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk1 olderRequiredTable18Binary2Chunk1_check
def olderRequiredTable18Binary2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary2Chunk2_check :
    olderRequiredTable18Binary2Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk2 olderRequiredTable18Binary2Chunk2_check
def olderRequiredTable18Binary2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 10)], [(1, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 11)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary2Chunk3_check :
    olderRequiredTable18Binary2Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk3 olderRequiredTable18Binary2Chunk3_check
def olderRequiredTable18Binary2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 10)], [(1, 9), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary2Chunk4_check :
    olderRequiredTable18Binary2Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk4 olderRequiredTable18Binary2Chunk4_check
def olderRequiredTable18Binary2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 10)], [(1, 12)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩]
theorem olderRequiredTable18Binary2Chunk5_check :
    olderRequiredTable18Binary2Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk5 olderRequiredTable18Binary2Chunk5_check
def olderRequiredTable18Binary2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary2Chunk6_check :
    olderRequiredTable18Binary2Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk6 olderRequiredTable18Binary2Chunk6_check
def olderRequiredTable18Binary2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable18Binary2Chunk7_check :
    olderRequiredTable18Binary2Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk7 olderRequiredTable18Binary2Chunk7_check
def olderRequiredTable18Binary2Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 10)], [(1, 0), (-1, 4), (1, 14)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩]
theorem olderRequiredTable18Binary2Chunk8_check :
    olderRequiredTable18Binary2Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk8 olderRequiredTable18Binary2Chunk8_check
def olderRequiredTable18Binary2Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary2Chunk9_check :
    olderRequiredTable18Binary2Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk9 olderRequiredTable18Binary2Chunk9_check
def olderRequiredTable18Binary2Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 9), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable18Binary2Chunk10_check :
    olderRequiredTable18Binary2Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False) = true := by decide
theorem olderRequiredTable18Binary2Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary2Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False olderRequiredTable18Binary2Chunk10 olderRequiredTable18Binary2Chunk10_check
def olderRequiredTable18Binary2Certificates : List TableSupportCertificate := olderRequiredTable18Binary2Chunk0 ++ (olderRequiredTable18Binary2Chunk1 ++ (olderRequiredTable18Binary2Chunk2 ++ (olderRequiredTable18Binary2Chunk3 ++ (olderRequiredTable18Binary2Chunk4 ++ (olderRequiredTable18Binary2Chunk5 ++ (olderRequiredTable18Binary2Chunk6 ++ (olderRequiredTable18Binary2Chunk7 ++ (olderRequiredTable18Binary2Chunk8 ++ (olderRequiredTable18Binary2Chunk9 ++ (olderRequiredTable18Binary2Chunk10))))))))))
theorem olderRequiredTable18Binary2_all_checked : ∀ c ∈ olderRequiredTable18Binary2Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False := by
  intro c hc
  simp only [olderRequiredTable18Binary2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary2Chunk0_checked c h0
  · exact olderRequiredTable18Binary2Chunk1_checked c h1
  · exact olderRequiredTable18Binary2Chunk2_checked c h2
  · exact olderRequiredTable18Binary2Chunk3_checked c h3
  · exact olderRequiredTable18Binary2Chunk4_checked c h4
  · exact olderRequiredTable18Binary2Chunk5_checked c h5
  · exact olderRequiredTable18Binary2Chunk6_checked c h6
  · exact olderRequiredTable18Binary2Chunk7_checked c h7
  · exact olderRequiredTable18Binary2Chunk8_checked c h8
  · exact olderRequiredTable18Binary2Chunk9_checked c h9
  · exact olderRequiredTable18Binary2Chunk10_checked c h10
theorem olderRequiredTable18Binary2_support_list_exact :
    olderRequiredTable18Binary2Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary2Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary2Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary2_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary2Zeros olderRequiredTable18Binary2False
    olderRequiredTable18Binary2Certificates 5 (by decide) olderRequiredTable18Binary2_all_checked olderRequiredTable18Binary2_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary2_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary2_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary3Zeros : Finset (Fin 16) := {1, 3, 5, 8, 13, 15}
def olderRequiredTable18Binary3False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary3Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk0_check :
    olderRequiredTable18Binary3Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk0 olderRequiredTable18Binary3Chunk0_check
def olderRequiredTable18Binary3Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(-1, 1), (2, 5), (1, 8), (-1, 13)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 7), (1, 11)], [(1, 1), (-1, 13), (2, 15)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(-1, 3), (2, 5), (1, 8), (-2, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 7), (1, 11)], [(1, 1), (-1, 13), (2, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk1_check :
    olderRequiredTable18Binary3Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk1 olderRequiredTable18Binary3Chunk1_check
def olderRequiredTable18Binary3Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 10)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6), (1, 11)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6), (1, 11)], [(1, 1), (1, 8), (-2, 13), (2, 15)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6), (1, 11)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6), (2, 11)], [(2, 3), (-1, 5), (1, 8), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 7), (1, 11)], [(1, 1), (-1, 13), (2, 15)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk2_check :
    olderRequiredTable18Binary3Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk2 olderRequiredTable18Binary3Chunk2_check
def olderRequiredTable18Binary3Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 11)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 8), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk3_check :
    olderRequiredTable18Binary3Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk3 olderRequiredTable18Binary3Chunk3_check
def olderRequiredTable18Binary3Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 7), (1, 11)], [(1, 5), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 10)], [(-1, 3), (1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 5), (2, 8), (-2, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 7), (1, 10), (1, 11)], [(1, 1), (1, 8), (-1, 13), (2, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 10)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩]
theorem olderRequiredTable18Binary3Chunk4_check :
    olderRequiredTable18Binary3Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk4 olderRequiredTable18Binary3Chunk4_check
def olderRequiredTable18Binary3Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 5), (1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-2, 1), (1, 3), (1, 5), (1, 8)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(-2, 1), (1, 3), (2, 8), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk5_check :
    olderRequiredTable18Binary3Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk5 olderRequiredTable18Binary3Chunk5_check
def olderRequiredTable18Binary3Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 5), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary3Chunk6_check :
    olderRequiredTable18Binary3Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk6 olderRequiredTable18Binary3Chunk6_check
def olderRequiredTable18Binary3Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 5), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(-1, 1), (1, 5), (1, 8)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 8), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 8), (1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 10)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 1), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 1), (1, 5), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk7_check :
    olderRequiredTable18Binary3Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk7 olderRequiredTable18Binary3Chunk7_check
def olderRequiredTable18Binary3Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (-1, 5), (2, 8), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk8_check :
    olderRequiredTable18Binary3Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk8 olderRequiredTable18Binary3Chunk8_check
def olderRequiredTable18Binary3Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 5)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 11)], [(1, 1), (-1, 5), (1, 15)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 10)], [(1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 10)], [(1, 1), (-1, 3), (1, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (-1, 3), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary3Chunk9_check :
    olderRequiredTable18Binary3Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk9 olderRequiredTable18Binary3Chunk9_check
def olderRequiredTable18Binary3Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (-1, 3), (2, 8), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 8)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (-1, 3), (-1, 5), (2, 8), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 1), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary3Chunk10_check :
    olderRequiredTable18Binary3Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False) = true := by decide
theorem olderRequiredTable18Binary3Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary3Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False olderRequiredTable18Binary3Chunk10 olderRequiredTable18Binary3Chunk10_check
def olderRequiredTable18Binary3Certificates : List TableSupportCertificate := olderRequiredTable18Binary3Chunk0 ++ (olderRequiredTable18Binary3Chunk1 ++ (olderRequiredTable18Binary3Chunk2 ++ (olderRequiredTable18Binary3Chunk3 ++ (olderRequiredTable18Binary3Chunk4 ++ (olderRequiredTable18Binary3Chunk5 ++ (olderRequiredTable18Binary3Chunk6 ++ (olderRequiredTable18Binary3Chunk7 ++ (olderRequiredTable18Binary3Chunk8 ++ (olderRequiredTable18Binary3Chunk9 ++ (olderRequiredTable18Binary3Chunk10))))))))))
theorem olderRequiredTable18Binary3_all_checked : ∀ c ∈ olderRequiredTable18Binary3Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False := by
  intro c hc
  simp only [olderRequiredTable18Binary3Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary3Chunk0_checked c h0
  · exact olderRequiredTable18Binary3Chunk1_checked c h1
  · exact olderRequiredTable18Binary3Chunk2_checked c h2
  · exact olderRequiredTable18Binary3Chunk3_checked c h3
  · exact olderRequiredTable18Binary3Chunk4_checked c h4
  · exact olderRequiredTable18Binary3Chunk5_checked c h5
  · exact olderRequiredTable18Binary3Chunk6_checked c h6
  · exact olderRequiredTable18Binary3Chunk7_checked c h7
  · exact olderRequiredTable18Binary3Chunk8_checked c h8
  · exact olderRequiredTable18Binary3Chunk9_checked c h9
  · exact olderRequiredTable18Binary3Chunk10_checked c h10
theorem olderRequiredTable18Binary3_support_list_exact :
    olderRequiredTable18Binary3Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary3_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary3Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary3Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary3_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary3_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary3Zeros olderRequiredTable18Binary3False
    olderRequiredTable18Binary3Certificates 5 (by decide) olderRequiredTable18Binary3_all_checked olderRequiredTable18Binary3_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary3_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary3_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary4Zeros : Finset (Fin 16) := {0, 2, 5, 8, 12, 14}
def olderRequiredTable18Binary4False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary4Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 2), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6), (1, 11)], [(1, 5), (1, 8), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary4Chunk0_check :
    olderRequiredTable18Binary4Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk0 olderRequiredTable18Binary4Chunk0_check
def olderRequiredTable18Binary4Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 5), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩]
theorem olderRequiredTable18Binary4Chunk1_check :
    olderRequiredTable18Binary4Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk1 olderRequiredTable18Binary4Chunk1_check
def olderRequiredTable18Binary4Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 12)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩]
theorem olderRequiredTable18Binary4Chunk2_check :
    olderRequiredTable18Binary4Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk2 olderRequiredTable18Binary4Chunk2_check
def olderRequiredTable18Binary4Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 8)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary4Chunk3_check :
    olderRequiredTable18Binary4Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk3 olderRequiredTable18Binary4Chunk3_check
def olderRequiredTable18Binary4Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary4Chunk4_check :
    olderRequiredTable18Binary4Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk4 olderRequiredTable18Binary4Chunk4_check
def olderRequiredTable18Binary4Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6), (1, 11)], [(1, 2), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary4Chunk5_check :
    olderRequiredTable18Binary4Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk5 olderRequiredTable18Binary4Chunk5_check
def olderRequiredTable18Binary4Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 7)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary4Chunk6_check :
    olderRequiredTable18Binary4Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk6 olderRequiredTable18Binary4Chunk6_check
def olderRequiredTable18Binary4Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 10)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6)], [(1, 5), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable18Binary4Chunk7_check :
    olderRequiredTable18Binary4Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk7 olderRequiredTable18Binary4Chunk7_check
def olderRequiredTable18Binary4Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩]
theorem olderRequiredTable18Binary4Chunk8_check :
    olderRequiredTable18Binary4Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk8 olderRequiredTable18Binary4Chunk8_check
def olderRequiredTable18Binary4Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 2), (1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary4Chunk9_check :
    olderRequiredTable18Binary4Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk9 olderRequiredTable18Binary4Chunk9_check
def olderRequiredTable18Binary4Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(1, 5), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 0), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6)], [(1, 0), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 0), (1, 14)]⟩]
theorem olderRequiredTable18Binary4Chunk10_check :
    olderRequiredTable18Binary4Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False) = true := by decide
theorem olderRequiredTable18Binary4Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary4Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False olderRequiredTable18Binary4Chunk10 olderRequiredTable18Binary4Chunk10_check
def olderRequiredTable18Binary4Certificates : List TableSupportCertificate := olderRequiredTable18Binary4Chunk0 ++ (olderRequiredTable18Binary4Chunk1 ++ (olderRequiredTable18Binary4Chunk2 ++ (olderRequiredTable18Binary4Chunk3 ++ (olderRequiredTable18Binary4Chunk4 ++ (olderRequiredTable18Binary4Chunk5 ++ (olderRequiredTable18Binary4Chunk6 ++ (olderRequiredTable18Binary4Chunk7 ++ (olderRequiredTable18Binary4Chunk8 ++ (olderRequiredTable18Binary4Chunk9 ++ (olderRequiredTable18Binary4Chunk10))))))))))
theorem olderRequiredTable18Binary4_all_checked : ∀ c ∈ olderRequiredTable18Binary4Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False := by
  intro c hc
  simp only [olderRequiredTable18Binary4Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary4Chunk0_checked c h0
  · exact olderRequiredTable18Binary4Chunk1_checked c h1
  · exact olderRequiredTable18Binary4Chunk2_checked c h2
  · exact olderRequiredTable18Binary4Chunk3_checked c h3
  · exact olderRequiredTable18Binary4Chunk4_checked c h4
  · exact olderRequiredTable18Binary4Chunk5_checked c h5
  · exact olderRequiredTable18Binary4Chunk6_checked c h6
  · exact olderRequiredTable18Binary4Chunk7_checked c h7
  · exact olderRequiredTable18Binary4Chunk8_checked c h8
  · exact olderRequiredTable18Binary4Chunk9_checked c h9
  · exact olderRequiredTable18Binary4Chunk10_checked c h10
theorem olderRequiredTable18Binary4_support_list_exact :
    olderRequiredTable18Binary4Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary4_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary4Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary4Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary4_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary4_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary4Zeros olderRequiredTable18Binary4False
    olderRequiredTable18Binary4Certificates 5 (by decide) olderRequiredTable18Binary4_all_checked olderRequiredTable18Binary4_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary4_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary4_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary5Zeros : Finset (Fin 16) := {1, 3, 4, 9, 13, 15}
def olderRequiredTable18Binary5False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary5Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 11)], [(1, 1), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 11)], [(1, 1), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 11)], [(1, 3), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk0_check :
    olderRequiredTable18Binary5Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk0 olderRequiredTable18Binary5Chunk0_check
def olderRequiredTable18Binary5Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 7)], [(1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(1, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary5Chunk1_check :
    olderRequiredTable18Binary5Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk1 olderRequiredTable18Binary5Chunk1_check
def olderRequiredTable18Binary5Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 11)], [(1, 1), (-1, 4), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 15)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 11)], [(1, 3), (-1, 4), (1, 13)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 10)], [(-2, 1), (1, 3), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(-2, 1), (1, 3), (2, 4), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 10)], [(-2, 1), (1, 3), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk2_check :
    olderRequiredTable18Binary5Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk2 olderRequiredTable18Binary5Chunk2_check
def olderRequiredTable18Binary5Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 10)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 1), (-1, 13), (2, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (2, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 10)], [(-1, 1), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩]
theorem olderRequiredTable18Binary5Chunk3_check :
    olderRequiredTable18Binary5Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk3 olderRequiredTable18Binary5Chunk3_check
def olderRequiredTable18Binary5Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 10)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 4), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (2, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 4), (1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 13)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 10)], [(-1, 1), (1, 4), (1, 9)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 1), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 10)], [(1, 1), (-1, 3), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩]
theorem olderRequiredTable18Binary5Chunk4_check :
    olderRequiredTable18Binary5Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk4 olderRequiredTable18Binary5Chunk4_check
def olderRequiredTable18Binary5Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 1), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 1), (1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6), (1, 11)], [(1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk5_check :
    olderRequiredTable18Binary5Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk5 olderRequiredTable18Binary5Chunk5_check
def olderRequiredTable18Binary5Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 11)], [(1, 1), (-1, 4), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 7), (1, 10)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk6_check :
    olderRequiredTable18Binary5Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk6 olderRequiredTable18Binary5Chunk6_check
def olderRequiredTable18Binary5Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 6)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 11)], [(1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 4), (2, 9), (-2, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 6), (1, 7), (1, 11)], [(1, 1), (1, 4), (-1, 13), (2, 15)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 1), (-1, 13), (2, 15)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 6)], [(-1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk7_check :
    olderRequiredTable18Binary5Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk7 olderRequiredTable18Binary5Chunk7_check
def olderRequiredTable18Binary5Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 9), (1, 15)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 3), (1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (2, 4), (-1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 10)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(1, 3), (1, 4), (-1, 9)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 7)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 11)], [(1, 15)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (2, 4), (-1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk8_check :
    olderRequiredTable18Binary5Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk8 olderRequiredTable18Binary5Chunk8_check
def olderRequiredTable18Binary5Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 10)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 11)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 11)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 7)], [(1, 1), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 11)], [(-1, 1), (1, 3), (1, 9)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 11)], [(1, 3)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7), (1, 11)], [(1, 3), (1, 15)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 7)], [(1, 1), (-1, 9), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 10)], [(1, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 10)], [(-1, 3), (1, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 10)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 10)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary5Chunk9_check :
    olderRequiredTable18Binary5Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk9 olderRequiredTable18Binary5Chunk9_check
def olderRequiredTable18Binary5Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 4), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (-1, 3), (2, 4), (-1, 9), (1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(-1, 3), (2, 4), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 4)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 1), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 10)], [(2, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(3, 1), (-1, 3), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary5Chunk10_check :
    olderRequiredTable18Binary5Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False) = true := by decide
theorem olderRequiredTable18Binary5Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary5Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False olderRequiredTable18Binary5Chunk10 olderRequiredTable18Binary5Chunk10_check
def olderRequiredTable18Binary5Certificates : List TableSupportCertificate := olderRequiredTable18Binary5Chunk0 ++ (olderRequiredTable18Binary5Chunk1 ++ (olderRequiredTable18Binary5Chunk2 ++ (olderRequiredTable18Binary5Chunk3 ++ (olderRequiredTable18Binary5Chunk4 ++ (olderRequiredTable18Binary5Chunk5 ++ (olderRequiredTable18Binary5Chunk6 ++ (olderRequiredTable18Binary5Chunk7 ++ (olderRequiredTable18Binary5Chunk8 ++ (olderRequiredTable18Binary5Chunk9 ++ (olderRequiredTable18Binary5Chunk10))))))))))
theorem olderRequiredTable18Binary5_all_checked : ∀ c ∈ olderRequiredTable18Binary5Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False := by
  intro c hc
  simp only [olderRequiredTable18Binary5Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary5Chunk0_checked c h0
  · exact olderRequiredTable18Binary5Chunk1_checked c h1
  · exact olderRequiredTable18Binary5Chunk2_checked c h2
  · exact olderRequiredTable18Binary5Chunk3_checked c h3
  · exact olderRequiredTable18Binary5Chunk4_checked c h4
  · exact olderRequiredTable18Binary5Chunk5_checked c h5
  · exact olderRequiredTable18Binary5Chunk6_checked c h6
  · exact olderRequiredTable18Binary5Chunk7_checked c h7
  · exact olderRequiredTable18Binary5Chunk8_checked c h8
  · exact olderRequiredTable18Binary5Chunk9_checked c h9
  · exact olderRequiredTable18Binary5Chunk10_checked c h10
theorem olderRequiredTable18Binary5_support_list_exact :
    olderRequiredTable18Binary5Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary5_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary5Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary5Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary5_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary5_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary5Zeros olderRequiredTable18Binary5False
    olderRequiredTable18Binary5Certificates 5 (by decide) olderRequiredTable18Binary5_all_checked olderRequiredTable18Binary5_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary5_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary5_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary6Zeros : Finset (Fin 16) := {1, 3, 4, 8, 12, 14}
def olderRequiredTable18Binary6False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary6Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 11)], [(1, 3), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 11)], [(1, 1), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 11)], [(1, 3), (-1, 4), (1, 12)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩]
theorem olderRequiredTable18Binary6Chunk0_check :
    olderRequiredTable18Binary6Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk0 olderRequiredTable18Binary6Chunk0_check
def olderRequiredTable18Binary6Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 10)], [(1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 11)], [(1, 3), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 11)], [(1, 3), (-1, 4), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary6Chunk1_check :
    olderRequiredTable18Binary6Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk1 olderRequiredTable18Binary6Chunk1_check
def olderRequiredTable18Binary6Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 6)], [(1, 3)]⟩]
theorem olderRequiredTable18Binary6Chunk2_check :
    olderRequiredTable18Binary6Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk2 olderRequiredTable18Binary6Chunk2_check
def olderRequiredTable18Binary6Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary6Chunk3_check :
    olderRequiredTable18Binary6Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk3 olderRequiredTable18Binary6Chunk3_check
def olderRequiredTable18Binary6Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 8), (1, 14)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩]
theorem olderRequiredTable18Binary6Chunk4_check :
    olderRequiredTable18Binary6Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk4 olderRequiredTable18Binary6Chunk4_check
def olderRequiredTable18Binary6Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 8), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 7)], [(1, 3), (-1, 8), (1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 8)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩]
theorem olderRequiredTable18Binary6Chunk5_check :
    olderRequiredTable18Binary6Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk5 olderRequiredTable18Binary6Chunk5_check
def olderRequiredTable18Binary6Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 7)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 3)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 10)], [(1, 1), (-1, 4), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 4), (1, 8), (-1, 12), (1, 14)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 8)]⟩]
theorem olderRequiredTable18Binary6Chunk6_check :
    olderRequiredTable18Binary6Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk6 olderRequiredTable18Binary6Chunk6_check
def olderRequiredTable18Binary6Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 8), (1, 14)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 6)], [(1, 14)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 6)], [(1, 12)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 10)], [(1, 8)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 1)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩]
theorem olderRequiredTable18Binary6Chunk7_check :
    olderRequiredTable18Binary6Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk7 olderRequiredTable18Binary6Chunk7_check
def olderRequiredTable18Binary6Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (2, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 7)], [(1, 3)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 6)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(-1, 1), (1, 3), (1, 4), (1, 14)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 10)], [(-1, 1), (1, 3), (1, 4)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩]
theorem olderRequiredTable18Binary6Chunk8_check :
    olderRequiredTable18Binary6Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk8 olderRequiredTable18Binary6Chunk8_check
def olderRequiredTable18Binary6Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 3)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 10)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6), (1, 11)], [(1, 1), (1, 3), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 10)], [(1, 14)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 3), (1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 6), (1, 10)], [(2, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 6)], [(1, 4), (-1, 12), (1, 14)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 10)], [(1, 4)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩]
theorem olderRequiredTable18Binary6Chunk9_check :
    olderRequiredTable18Binary6Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk9 olderRequiredTable18Binary6Chunk9_check
def olderRequiredTable18Binary6Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 10)], [(1, 4)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 4)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 4), (1, 14)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 6)], [(1, 14)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 1)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 6), (1, 10)], [(2, 1), (-1, 12), (1, 14)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6)], [(1, 1), (-1, 12), (1, 14)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 6), (1, 10)], [(1, 1), (1, 14)]⟩]
theorem olderRequiredTable18Binary6Chunk10_check :
    olderRequiredTable18Binary6Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False) = true := by decide
theorem olderRequiredTable18Binary6Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary6Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False olderRequiredTable18Binary6Chunk10 olderRequiredTable18Binary6Chunk10_check
def olderRequiredTable18Binary6Certificates : List TableSupportCertificate := olderRequiredTable18Binary6Chunk0 ++ (olderRequiredTable18Binary6Chunk1 ++ (olderRequiredTable18Binary6Chunk2 ++ (olderRequiredTable18Binary6Chunk3 ++ (olderRequiredTable18Binary6Chunk4 ++ (olderRequiredTable18Binary6Chunk5 ++ (olderRequiredTable18Binary6Chunk6 ++ (olderRequiredTable18Binary6Chunk7 ++ (olderRequiredTable18Binary6Chunk8 ++ (olderRequiredTable18Binary6Chunk9 ++ (olderRequiredTable18Binary6Chunk10))))))))))
theorem olderRequiredTable18Binary6_all_checked : ∀ c ∈ olderRequiredTable18Binary6Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False := by
  intro c hc
  simp only [olderRequiredTable18Binary6Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary6Chunk0_checked c h0
  · exact olderRequiredTable18Binary6Chunk1_checked c h1
  · exact olderRequiredTable18Binary6Chunk2_checked c h2
  · exact olderRequiredTable18Binary6Chunk3_checked c h3
  · exact olderRequiredTable18Binary6Chunk4_checked c h4
  · exact olderRequiredTable18Binary6Chunk5_checked c h5
  · exact olderRequiredTable18Binary6Chunk6_checked c h6
  · exact olderRequiredTable18Binary6Chunk7_checked c h7
  · exact olderRequiredTable18Binary6Chunk8_checked c h8
  · exact olderRequiredTable18Binary6Chunk9_checked c h9
  · exact olderRequiredTable18Binary6Chunk10_checked c h10
theorem olderRequiredTable18Binary6_support_list_exact :
    olderRequiredTable18Binary6Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary6_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary6Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary6Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary6_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary6_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary6Zeros olderRequiredTable18Binary6False
    olderRequiredTable18Binary6Certificates 5 (by decide) olderRequiredTable18Binary6_all_checked olderRequiredTable18Binary6_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary6_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary6_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
def olderRequiredTable18Binary7Zeros : Finset (Fin 16) := {0, 2, 5, 9, 13, 15}
def olderRequiredTable18Binary7False : Finset (Fin 16) := {6, 7, 10, 11}
def olderRequiredTable18Binary7Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 10)], [(1, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 6)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 11)], [(1, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 10)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 11)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk0_check :
    olderRequiredTable18Binary7Chunk0.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk0_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk0, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk0 olderRequiredTable18Binary7Chunk0_check
def olderRequiredTable18Binary7Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 6)], [(1, 0), (-1, 9), (1, 13)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 6)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 10), (1, 11)], [(1, 0), (-1, 5), (1, 9), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 10)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 10)], [(1, 9)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk1_check :
    olderRequiredTable18Binary7Chunk1.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk1_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk1, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk1 olderRequiredTable18Binary7Chunk1_check
def olderRequiredTable18Binary7Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 7), (1, 11)], [(1, 0), (-1, 13), (2, 15)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 10)], [(1, 2), (-1, 5), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 11)], [(1, 15)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 13)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 6)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk2_check :
    olderRequiredTable18Binary7Chunk2.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk2_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk2, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk2 olderRequiredTable18Binary7Chunk2_check
def olderRequiredTable18Binary7Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 10)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 11)], [(1, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 11)], [(1, 2), (-1, 5), (1, 13)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩]
theorem olderRequiredTable18Binary7Chunk3_check :
    olderRequiredTable18Binary7Chunk3.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk3_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk3, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk3 olderRequiredTable18Binary7Chunk3_check
def olderRequiredTable18Binary7Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 7)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary7Chunk4_check :
    olderRequiredTable18Binary7Chunk4.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk4_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk4, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk4 olderRequiredTable18Binary7Chunk4_check
def olderRequiredTable18Binary7Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(2, 0), (-1, 5), (1, 15)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 6)], [(1, 2), (1, 5), (-1, 9)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 6)], [(1, 2), (-1, 9), (1, 13)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 7)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk5_check :
    olderRequiredTable18Binary7Chunk5.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk5_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk5, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk5 olderRequiredTable18Binary7Chunk5_check
def olderRequiredTable18Binary7Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 6)], [(-1, 0), (1, 2), (1, 5)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 10)], [(1, 2)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(2, 0), (1, 5), (-1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 6)], [(1, 0), (1, 5), (-1, 9)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 11)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 7)], [(1, 5)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 10)], [(1, 0)]⟩]
theorem olderRequiredTable18Binary7Chunk6_check :
    olderRequiredTable18Binary7Chunk6.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk6_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk6, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk6 olderRequiredTable18Binary7Chunk6_check
def olderRequiredTable18Binary7Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 7)], [(1, 15)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 10)], [(1, 0), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 6)], [(1, 5)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 5), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 7), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk7_check :
    olderRequiredTable18Binary7Chunk7.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk7_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk7, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk7 olderRequiredTable18Binary7Chunk7_check
def olderRequiredTable18Binary7Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 7)], [(1, 0), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 11)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 7)], [(1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk8_check :
    olderRequiredTable18Binary7Chunk8.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk8_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk8, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk8 olderRequiredTable18Binary7Chunk8_check
def olderRequiredTable18Binary7Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 10)], [(1, 2)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 2), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 2), (-1, 13), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (1, 2), (-1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 2), (-1, 9), (1, 15)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 6)], [(1, 2)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 2), (1, 15)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 2), (-1, 5), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 11)], [(1, 9)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 11)], [(1, 9), (-1, 13), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk9_check :
    olderRequiredTable18Binary7Chunk9.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk9_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk9, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk9 olderRequiredTable18Binary7Chunk9_check
def olderRequiredTable18Binary7Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 9), (1, 15)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 15)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 10)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 6), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 13), (1, 15)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 6)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 7), (1, 10)], [(1, 0), (1, 5), (-1, 13), (1, 15)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 6), (1, 11)], [(1, 0), (1, 9), (-1, 13), (1, 15)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 7), (1, 10)], [(2, 0), (-1, 9), (1, 15)]⟩]
theorem olderRequiredTable18Binary7Chunk10_check :
    olderRequiredTable18Binary7Chunk10.all (tableCertificateCheck fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False) = true := by decide
theorem olderRequiredTable18Binary7Chunk10_checked : ∀ c ∈ olderRequiredTable18Binary7Chunk10, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False :=
  table_certificate_list_sound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False olderRequiredTable18Binary7Chunk10 olderRequiredTable18Binary7Chunk10_check
def olderRequiredTable18Binary7Certificates : List TableSupportCertificate := olderRequiredTable18Binary7Chunk0 ++ (olderRequiredTable18Binary7Chunk1 ++ (olderRequiredTable18Binary7Chunk2 ++ (olderRequiredTable18Binary7Chunk3 ++ (olderRequiredTable18Binary7Chunk4 ++ (olderRequiredTable18Binary7Chunk5 ++ (olderRequiredTable18Binary7Chunk6 ++ (olderRequiredTable18Binary7Chunk7 ++ (olderRequiredTable18Binary7Chunk8 ++ (olderRequiredTable18Binary7Chunk9 ++ (olderRequiredTable18Binary7Chunk10))))))))))
theorem olderRequiredTable18Binary7_all_checked : ∀ c ∈ olderRequiredTable18Binary7Certificates, c.Checked fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False := by
  intro c hc
  simp only [olderRequiredTable18Binary7Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact olderRequiredTable18Binary7Chunk0_checked c h0
  · exact olderRequiredTable18Binary7Chunk1_checked c h1
  · exact olderRequiredTable18Binary7Chunk2_checked c h2
  · exact olderRequiredTable18Binary7Chunk3_checked c h3
  · exact olderRequiredTable18Binary7Chunk4_checked c h4
  · exact olderRequiredTable18Binary7Chunk5_checked c h5
  · exact olderRequiredTable18Binary7Chunk6_checked c h6
  · exact olderRequiredTable18Binary7Chunk7_checked c h7
  · exact olderRequiredTable18Binary7Chunk8_checked c h8
  · exact olderRequiredTable18Binary7Chunk9_checked c h9
  · exact olderRequiredTable18Binary7Chunk10_checked c h10
theorem olderRequiredTable18Binary7_support_list_exact :
    olderRequiredTable18Binary7Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem olderRequiredTable18Binary7_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 → ∃ c ∈ olderRequiredTable18Binary7Certificates, c.support = s :=
  table_certificate_cover_from_support_list olderRequiredTable18Binary7Certificates fixedNimplyRow1SupportList 5
    olderRequiredTable18Binary7_support_list_exact fixedNimplyRow1_coverage_check
theorem olderRequiredTable18Binary7_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures olderRequiredTable18Binary7Zeros olderRequiredTable18Binary7False
    olderRequiredTable18Binary7Certificates 5 (by decide) olderRequiredTable18Binary7_all_checked olderRequiredTable18Binary7_support_coverage q hn hz hb
  omega
theorem olderRequiredTable18Binary7_minimum_qubo_support (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    6 ≤ quboSupportSize q := by
  have h := olderRequiredTable18Binary7_support_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
    )
  rw [fixed_table_vector_support_card] at h
  exact h
theorem olderRequiredTable18_source_binary_support_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    6 ≤ quboSupportSize q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable18Binary0_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary1_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary2_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary3_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary4_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary5_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary6_minimum_qubo_support q henc hw
  · exact olderRequiredTable18Binary7_minimum_qubo_support q henc hw
theorem olderRequiredTable18Binary0_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (1) * q 4 + (1) * q 5 + (-1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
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
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  omega
theorem olderRequiredTable18Binary0_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary0_L1_dual q hn hz hb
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
theorem olderRequiredTable18Binary0_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary0Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary0False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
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
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary0Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 he12 he13 hz2 hz4 hz8 hz15
  have ha : q 3 ≤ |q 3| := le_abs_self (q 3)
  omega
theorem olderRequiredTable18Binary1_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 18 ≤ (-1) * q 0 + (-1) * q 1 + (-1) * q 2 + (-1) * q 3 + (1) * q 4 + (1) * q 5 + (1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz9 hz14
  omega
theorem olderRequiredTable18Binary1_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary1_L1_dual q hn hz hb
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
theorem olderRequiredTable18Binary1_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary1False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 3| := by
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary1Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he6 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz9 hz14
  have ha : -q 3 ≤ |q 3| := neg_le_abs (q 3)
  omega
theorem olderRequiredTable18Binary2_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (1) * q 7 + (1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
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
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he10 he11 he13 hz2 hz4 hz9 hz12 hz14
  omega
theorem olderRequiredTable18Binary2_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary2_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : q 7 ≤ |q 7| := le_abs_self (q 7)
  have ha8 : q 8 ≤ |q 8| := le_abs_self (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable18Binary2_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary2False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary2Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 hz2 hz4 hz9 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable18Binary3_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (-1) * q 0 + (1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (-1) * q 5 + (1) * q 6 + (1) * q 7 + (-1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 he11 he12 he13 hz1 hz3 hz5 hz8 hz15
  omega
theorem olderRequiredTable18Binary3_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary3_L1_dual q hn hz hb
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
theorem olderRequiredTable18Binary3_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary3Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary3False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 1| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary3Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he11 he12 hz3 hz8 hz15
  have ha : q 1 ≤ |q 1| := le_abs_self (q 1)
  omega
theorem olderRequiredTable18Binary4_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (1) * q 5 + (1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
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
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he13 hz2 hz5 hz8 hz12 hz14
  omega
theorem olderRequiredTable18Binary4_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary4_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : q 5 ≤ |q 5| := le_abs_self (q 5)
  have ha6 : q 6 ≤ |q 6| := le_abs_self (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable18Binary4_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary4Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary4False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 9| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary4Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he7 he10 hz2 hz5 hz8 hz12 hz14
  have ha : q 9 ≤ |q 9| := le_abs_self (q 9)
  omega
theorem olderRequiredTable18Binary5_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 14 ≤ (1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (-1) * q 4 + (1) * q 5 + (-1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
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
  have hz1 := hz 1 (by decide : (1 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he11 he12 he13 hz1 hz3 hz4 hz9 hz15
  omega
theorem olderRequiredTable18Binary5_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary5_L1_dual q hn hz hb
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
theorem olderRequiredTable18Binary5_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary5Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary5False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have he12 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 12 := by
    exact hn 12
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary5Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he11 he12 hz3 hz4 hz15
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem olderRequiredTable18Binary6_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ (-1) * q 0 + (-1) * q 1 + (1) * q 2 + (-1) * q 3 + (1) * q 4 + (-1) * q 5 + (1) * q 6 + (-1) * q 7 + (1) * q 8 + (-1) * q 9 := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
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
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he7 he10 he11 hz3 hz4 hz8 hz12 hz14
  omega
theorem olderRequiredTable18Binary6_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary6_L1_dual q hn hz hb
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
theorem olderRequiredTable18Binary6_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary6Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary6False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 6| := by
  have he0 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 0 := by
    exact hn 0
  have he6 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 6 := by
    have h := hb 6 (by decide)
    omega
  have he11 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 11 := by
    have h := hb 11 (by decide)
    omega
  have hz3 := hz 3 (by decide : (3 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz4 := hz 4 (by decide : (4 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz8 := hz 8 (by decide : (8 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz12 := hz 12 (by decide : (12 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  have hz14 := hz 14 (by decide : (14 : Fin 16) ∈ olderRequiredTable18Binary6Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he0 he6 he11 hz3 hz4 hz8 hz12 hz14
  have ha : q 6 ≤ |q 6| := le_abs_self (q 6)
  omega
theorem olderRequiredTable18Binary7_L1_dual
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 12 ≤ (1) * q 0 + (1) * q 1 + (1) * q 2 + (1) * q 3 + (-1) * q 4 + (-1) * q 5 + (-1) * q 6 + (-1) * q 7 + (-1) * q 8 + (1) * q 9 := by
  have he1 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 1 := by
    exact hn 1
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
  have hz0 := hz 0 (by decide : (0 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz9 := hz 9 (by decide : (9 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he1 he6 he7 he10 he11 he13 hz0 hz2 hz5 hz9 hz15
  omega
theorem olderRequiredTable18Binary7_L1_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 10 ≤ olderSynthesisL1 (fun i : Fin 10 => q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary7_L1_dual q hn hz hb
  have ha0 : q 0 ≤ |q 0| := le_abs_self (q 0)
  have ha1 : q 1 ≤ |q 1| := le_abs_self (q 1)
  have ha2 : q 2 ≤ |q 2| := le_abs_self (q 2)
  have ha3 : q 3 ≤ |q 3| := le_abs_self (q 3)
  have ha4 : -q 4 ≤ |q 4| := neg_le_abs (q 4)
  have ha5 : -q 5 ≤ |q 5| := neg_le_abs (q 5)
  have ha6 : -q 6 ≤ |q 6| := neg_le_abs (q 6)
  have ha7 : -q 7 ≤ |q 7| := neg_le_abs (q 7)
  have ha8 : -q 8 ≤ |q 8| := neg_le_abs (q 8)
  have ha9 : q 9 ≤ |q 9| := le_abs_self (q 9)
  simp [olderSynthesisL1, Fin.sum_univ_succ, tableNonconstantIndex]
  omega
theorem olderRequiredTable18Binary7_magnitude_lower_bound
    (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ olderRequiredTable18Binary7Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ olderRequiredTable18Binary7False, 0 < tableVectorEnergy fixedNimplyFeatures q i)
    : 2 ≤ |q 0| := by
  have he7 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 7 := by
    have h := hb 7 (by decide)
    omega
  have he10 : 1 ≤ tableVectorEnergy fixedNimplyFeatures q 10 := by
    have h := hb 10 (by decide)
    omega
  have he13 : 0 ≤ tableVectorEnergy fixedNimplyFeatures q 13 := by
    exact hn 13
  have hz2 := hz 2 (by decide : (2 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz5 := hz 5 (by decide : (5 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  have hz15 := hz 15 (by decide : (15 : Fin 16) ∈ olderRequiredTable18Binary7Zeros)
  simp [tableVectorEnergy, fixedNimplyFeatures, Fin.sum_univ_succ] at he7 he10 he13 hz2 hz5 hz15
  have ha : q 0 ≤ |q 0| := le_abs_self (q 0)
  omega
theorem required215_abs_fold_member (ls : List Int) (b : Nat) (v : Int)
    (hv : v ∈ ls) : v.natAbs ≤ tableAbsFold ls b := by
  induction ls generalizing b with
  | nil => simp at hv
  | cons w ws ih =>
    change v.natAbs ≤ tableAbsFold ws (max b w.natAbs)
    rcases List.mem_cons.mp hv with rfl | hv
    · exact Nat.le_trans (Nat.le_max_right b v.natAbs) (table_abs_fold_ge ws _)
    · exact ih _ hv
theorem required215_vector_coefficient_bound (q : Quadratic 4) (i : Fin 10) :
    |fixedTableQuadraticVector q (tableNonconstantIndex i)| ≤ (quboCoefficientBound q : Int) := by
  have hm : fixedTableQuadraticVector q (tableNonconstantIndex i) ∈ quboNonconstantCoefficients q := by
    fin_cases i <;> simp [fixedTableQuadraticVector, tableNonconstantIndex, quboNonconstantCoefficients, List.ofFn_succ, List.ofFn_zero]
  have h := required215_abs_fold_member (quboNonconstantCoefficients q) 0 _ hm
  change _ ≤ quboCoefficientBound q at h
  have hc := Int.ofNat_le.mpr h
  simpa only [Int.natCast_natAbs] using hc
theorem olderRequiredTable18Binary0_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary0_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
    )
  exact h
theorem olderRequiredTable18Binary0_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary0_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary0Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
      · simp [olderRequiredTable18Binary0False] at hi
    )
  have hc := required215_vector_coefficient_bound q 3
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary1_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary1_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
    )
  exact h
theorem olderRequiredTable18Binary1_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary1_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary1Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
      · simp [olderRequiredTable18Binary1False] at hi
    )
  have hc := required215_vector_coefficient_bound q 3
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary2_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary2_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
    )
  exact h
theorem olderRequiredTable18Binary2_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary2_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary2Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
      · simp [olderRequiredTable18Binary2False] at hi
    )
  have hc := required215_vector_coefficient_bound q 9
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary3_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary3_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
    )
  exact h
theorem olderRequiredTable18Binary3_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness false true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary3_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary3Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
      · simp [olderRequiredTable18Binary3False] at hi
    )
  have hc := required215_vector_coefficient_bound q 1
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary4_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary4_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
    )
  exact h
theorem olderRequiredTable18Binary4_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary4_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary4Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
      · simp [olderRequiredTable18Binary4False] at hi
    )
  have hc := required215_vector_coefficient_bound q 9
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary5_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary5_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
    )
  exact h
theorem olderRequiredTable18Binary5_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true false true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary5_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary5Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
      · simp [olderRequiredTable18Binary5False] at hi
    )
  have hc := required215_vector_coefficient_bound q 0
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary6_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary6_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
    )
  exact h
theorem olderRequiredTable18Binary6_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true false a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary6_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
      · simp [olderRequiredTable18Binary6Zeros] at hi
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
      · simp [olderRequiredTable18Binary6False] at hi
    )
  have hc := required215_vector_coefficient_bound q 6
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18Binary7_qubo_L1_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  have h := olderRequiredTable18Binary7_L1_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
    )
  exact h
theorem olderRequiredTable18Binary7_qubo_magnitude_lower_bound (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness true true true a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  have h := olderRequiredTable18Binary7_magnitude_lower_bound (fixedTableQuadraticVector q)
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
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false false true (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw false true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true false false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true false (by decide)
      · simp [olderRequiredTable18Binary7Zeros] at hi
      · simpa [fixedTableAssignment, ternaryBinaryWitness] using hw true true true (by decide)
    )
    (by
      intro i hi
      rw [fixed_table_vector_eval]
      fin_cases i
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc false true true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true false (by decide)
      · simpa [fixedTableAssignment] using fixed_table_false_positive q olderRequiredTable18Predicate henc true false true true (by decide)
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
      · simp [olderRequiredTable18Binary7False] at hi
    )
  have hc := required215_vector_coefficient_bound q 0
  have htwo : (2 : Int) ≤ (quboCoefficientBound q : Int) := le_trans h hc
  exact_mod_cast htwo
theorem olderRequiredTable18_source_binary_L1_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    10 ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i)) := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable18Binary0_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary1_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary2_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary3_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary4_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary5_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary6_qubo_L1_lower_bound q henc hw
  · exact olderRequiredTable18Binary7_qubo_L1_lower_bound q henc hw
theorem olderRequiredTable18_source_binary_magnitude_lower_bound
    (fa fb fs : Bool) (q : Quadratic 4)
    (henc : Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate))
    (hw : ∀ a b c, olderRequiredTable18Predicate a b c = true →
      q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) :
    2 ≤ quboCoefficientBound q := by
  cases fa <;> cases fb <;> cases fs
  · exact olderRequiredTable18Binary0_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary1_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary2_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary3_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary4_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary5_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary6_qubo_magnitude_lower_bound q henc hw
  · exact olderRequiredTable18Binary7_qubo_magnitude_lower_bound q henc hw
def olderRequiredTable18SelectedWitness (a b c : Bool) : Bool := ternaryBinaryWitness true true false a b
def olderRequiredTable18SelectedLiteral (a b c s : Bool) : Int := 2 * bit c - bit a * bit c - bit b * bit c + 2 * bit a * bit s + 2 * bit b * bit s - 2 * bit c * bit s
def olderRequiredTable18SelectedTerms : List (QTerm 4) := [.linear 2 2, .product (-1) 0 2, .product (-1) 1 2, .product 2 0 3, .product 2 1 3, .product (-2) 2 3]
def olderRequiredTable18SelectedQubo : Quadratic 4 := termsCompile olderRequiredTable18SelectedTerms
theorem olderRequiredTable18Selected_literal_correct (a b c s : Bool) :
    olderRequiredTable18SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable18SelectedLiteral a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide
theorem olderRequiredTable18Selected_literal_certificate : TernaryTableCertificate olderRequiredTable18SelectedLiteral olderRequiredTable18Predicate olderRequiredTable18SelectedWitness := by decide
theorem olderRequiredTable18Selected_unit_cost_certificate : TernaryUnitCostCertificate olderRequiredTable18SelectedLiteral olderRequiredTable18Predicate olderRequiredTable18SelectedWitness := by decide
theorem olderRequiredTable18Selected_realizes_unit_cost : RealizesCost (ternaryTableEnergy olderRequiredTable18SelectedQubo)
    (fun x => if olderRequiredTable18Predicate x.1 x.2.1 x.2.2 then 0 else 1) :=
  ternary_table_realizes_cost olderRequiredTable18Selected_literal_correct olderRequiredTable18Selected_unit_cost_certificate
theorem olderRequiredTable18Selected_metrics : quboSupportSize olderRequiredTable18SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable18SelectedQubo = 2 ∧
    olderRequiredTable18SelectedQubo.constant = 0 ∧ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable18SelectedQubo (tableNonconstantIndex i)) = 10 := by decide
theorem olderRequiredTable18_printed_L1 : olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable18Qubo (tableNonconstantIndex i)) = 12 := by decide
theorem olderRequiredTable18_full_original_and_selected_source_row :
    (∀ a b c s, olderRequiredTable18Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable18Literal a b c s) ∧
    TernaryTableCertificate olderRequiredTable18Literal olderRequiredTable18Predicate olderRequiredTable18Witness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable18Qubo) (fun x => if olderRequiredTable18Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable18Qubo = 6 ∧ quboCoefficientBound olderRequiredTable18Qubo = 4 ∧ olderRequiredTable18Qubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable18Qubo (tableNonconstantIndex i)) = 12 ∧
    ternaryMinimumOneAuxiliary 215 ∧
    (∀ a b c s, olderRequiredTable18SelectedQubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable18SelectedLiteral a b c s) ∧
    TernaryTableCertificate olderRequiredTable18SelectedLiteral olderRequiredTable18Predicate olderRequiredTable18SelectedWitness ∧
    RealizesCost (ternaryTableEnergy olderRequiredTable18SelectedQubo) (fun x => if olderRequiredTable18Predicate x.1 x.2.1 x.2.2 then 0 else 1) ∧
    quboSupportSize olderRequiredTable18SelectedQubo = 6 ∧ quboCoefficientBound olderRequiredTable18SelectedQubo = 2 ∧ olderRequiredTable18SelectedQubo.constant = 0 ∧
    olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable18SelectedQubo (tableNonconstantIndex i)) = 10 ∧
    (∀ (fa fb fs : Bool) (q : Quadratic 4),
      Encodes (ternaryTableEnergy q) (ternaryTablePredicate olderRequiredTable18Predicate) →
      (∀ a b c, olderRequiredTable18Predicate a b c = true → q.eval (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = 0) →
      quboSupportSize olderRequiredTable18Qubo ≤ quboSupportSize q ∧ quboSupportSize olderRequiredTable18SelectedQubo ≤ quboSupportSize q ∧
      quboCoefficientBound olderRequiredTable18SelectedQubo ≤ quboCoefficientBound q ∧
      olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector olderRequiredTable18SelectedQubo (tableNonconstantIndex i)) ≤ olderSynthesisL1 (fun i : Fin 10 => fixedTableQuadraticVector q (tableNonconstantIndex i))) := by
  refine ⟨olderRequiredTable18_literal_correct, olderRequiredTable18_literal_certificate, olderRequiredTable18_realizes_unit_cost, olderRequiredTable18_coefficient_metrics.1,
    olderRequiredTable18_coefficient_metrics.2.1, olderRequiredTable18_coefficient_metrics.2.2, olderRequiredTable18_printed_L1, olderRequiredTable18_minimum_one_auxiliary,
    olderRequiredTable18Selected_literal_correct, olderRequiredTable18Selected_literal_certificate, olderRequiredTable18Selected_realizes_unit_cost,
    olderRequiredTable18Selected_metrics.1, olderRequiredTable18Selected_metrics.2.1, olderRequiredTable18Selected_metrics.2.2.1, olderRequiredTable18Selected_metrics.2.2.2, ?_⟩
  intro fa fb fs q henc hw
  have hs := olderRequiredTable18_source_binary_support_lower_bound fa fb fs q henc hw
  have hm := olderRequiredTable18_source_binary_magnitude_lower_bound fa fb fs q henc hw
  have hl := olderRequiredTable18_source_binary_L1_lower_bound fa fb fs q henc hw
  simpa only [olderRequiredTable18_coefficient_metrics.1, olderRequiredTable18Selected_metrics.1, olderRequiredTable18Selected_metrics.2.1, olderRequiredTable18Selected_metrics.2.2.2] using And.intro hs (And.intro hs (And.intro hm hl))
end CryptoQUBO
