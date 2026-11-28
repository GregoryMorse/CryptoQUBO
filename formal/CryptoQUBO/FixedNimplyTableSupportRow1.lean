module
public import CryptoQUBO.FixedNimplyTableFeatures
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow1Zeros : Finset (Fin 16) := {2, 4, 6, 9, 11, 12, 14}
def fixedNimplyRow1False : Finset (Fin 16) := {0, 1}
def fixedNimplyRow1Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 0)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 0)], [(1, 4), (1, 11), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 0)], [(1, 6), (1, 9), (-1, 14)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 0)], [(1, 4), (1, 9), (-1, 12)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(2, 0)], [(1, 2), (1, 4), (1, 9), (-1, 14)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk0_check :
    fixedNimplyRow1Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk0_checked : ∀ c ∈ fixedNimplyRow1Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk0 fixedNimplyRow1Chunk0_check

def fixedNimplyRow1Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk1_check :
    fixedNimplyRow1Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk1_checked : ∀ c ∈ fixedNimplyRow1Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk1 fixedNimplyRow1Chunk1_check

def fixedNimplyRow1Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩]
theorem fixedNimplyRow1Chunk2_check :
    fixedNimplyRow1Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk2_checked : ∀ c ∈ fixedNimplyRow1Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk2 fixedNimplyRow1Chunk2_check

def fixedNimplyRow1Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk3_check :
    fixedNimplyRow1Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk3_checked : ∀ c ∈ fixedNimplyRow1Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk3 fixedNimplyRow1Chunk3_check

def fixedNimplyRow1Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk4_check :
    fixedNimplyRow1Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk4_checked : ∀ c ∈ fixedNimplyRow1Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk4 fixedNimplyRow1Chunk4_check

def fixedNimplyRow1Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 0)], [(1, 2), (-1, 6), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 1)], [(1, 9)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 0)], [(1, 9)]⟩]
theorem fixedNimplyRow1Chunk5_check :
    fixedNimplyRow1Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk5_checked : ∀ c ∈ fixedNimplyRow1Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk5 fixedNimplyRow1Chunk5_check

def fixedNimplyRow1Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 0)], [(1, 2), (1, 4), (-1, 6)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 0)], [(1, 2), (-1, 6), (1, 9), (-1, 11), (1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 0)], [(1, 2), (-1, 6), (1, 12)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 0)], [(1, 2), (1, 9), (-1, 11)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 0), (1, 13)], [(1, 9), (1, 12)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 0)], [(1, 2), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 0)], [(1, 9)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk6_check :
    fixedNimplyRow1Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk6_checked : ∀ c ∈ fixedNimplyRow1Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk6 fixedNimplyRow1Chunk6_check

def fixedNimplyRow1Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk7_check :
    fixedNimplyRow1Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk7_checked : ∀ c ∈ fixedNimplyRow1Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk7 fixedNimplyRow1Chunk7_check

def fixedNimplyRow1Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩]
theorem fixedNimplyRow1Chunk8_check :
    fixedNimplyRow1Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk8_checked : ∀ c ∈ fixedNimplyRow1Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk8 fixedNimplyRow1Chunk8_check

def fixedNimplyRow1Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 0)], [(1, 4)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk9_check :
    fixedNimplyRow1Chunk9.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk9_checked : ∀ c ∈ fixedNimplyRow1Chunk9, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk9 fixedNimplyRow1Chunk9_check

def fixedNimplyRow1Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 0)], [(1, 2)]⟩]
theorem fixedNimplyRow1Chunk10_check :
    fixedNimplyRow1Chunk10.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False) = true := by decide
theorem fixedNimplyRow1Chunk10_checked : ∀ c ∈ fixedNimplyRow1Chunk10, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False fixedNimplyRow1Chunk10 fixedNimplyRow1Chunk10_check

def fixedNimplyRow1Certificates : List TableSupportCertificate := fixedNimplyRow1Chunk0 ++ (fixedNimplyRow1Chunk1 ++ (fixedNimplyRow1Chunk2 ++ (fixedNimplyRow1Chunk3 ++ (fixedNimplyRow1Chunk4 ++ (fixedNimplyRow1Chunk5 ++ (fixedNimplyRow1Chunk6 ++ (fixedNimplyRow1Chunk7 ++ (fixedNimplyRow1Chunk8 ++ (fixedNimplyRow1Chunk9 ++ (fixedNimplyRow1Chunk10))))))))))
theorem fixedNimplyRow1_all_checked : ∀ c ∈ fixedNimplyRow1Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False := by
  intro c hc
  simp only [fixedNimplyRow1Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact fixedNimplyRow1Chunk0_checked c h0
  · exact fixedNimplyRow1Chunk1_checked c h1
  · exact fixedNimplyRow1Chunk2_checked c h2
  · exact fixedNimplyRow1Chunk3_checked c h3
  · exact fixedNimplyRow1Chunk4_checked c h4
  · exact fixedNimplyRow1Chunk5_checked c h5
  · exact fixedNimplyRow1Chunk6_checked c h6
  · exact fixedNimplyRow1Chunk7_checked c h7
  · exact fixedNimplyRow1Chunk8_checked c h8
  · exact fixedNimplyRow1Chunk9_checked c h9
  · exact fixedNimplyRow1Chunk10_checked c h10
def fixedNimplyRow1SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3, 4},
  {0, 1, 2, 3, 5},
  {0, 1, 2, 3, 6},
  {0, 1, 2, 3, 7},
  {0, 1, 2, 3, 8},
  {0, 1, 2, 3, 9},
  {0, 1, 2, 4, 5},
  {0, 1, 2, 4, 6},
  {0, 1, 2, 4, 7},
  {0, 1, 2, 4, 8},
  {0, 1, 2, 4, 9},
  {0, 1, 2, 5, 6},
  {0, 1, 2, 5, 7},
  {0, 1, 2, 5, 8},
  {0, 1, 2, 5, 9},
  {0, 1, 2, 6, 7},
  {0, 1, 2, 6, 8},
  {0, 1, 2, 6, 9},
  {0, 1, 2, 7, 8},
  {0, 1, 2, 7, 9},
  {0, 1, 2, 8, 9},
  {0, 1, 3, 4, 5},
  {0, 1, 3, 4, 6},
  {0, 1, 3, 4, 7},
  {0, 1, 3, 4, 8},
  {0, 1, 3, 4, 9},
  {0, 1, 3, 5, 6},
  {0, 1, 3, 5, 7},
  {0, 1, 3, 5, 8},
  {0, 1, 3, 5, 9},
  {0, 1, 3, 6, 7},
  {0, 1, 3, 6, 8},
  {0, 1, 3, 6, 9},
  {0, 1, 3, 7, 8},
  {0, 1, 3, 7, 9},
  {0, 1, 3, 8, 9},
  {0, 1, 4, 5, 6},
  {0, 1, 4, 5, 7},
  {0, 1, 4, 5, 8},
  {0, 1, 4, 5, 9},
  {0, 1, 4, 6, 7},
  {0, 1, 4, 6, 8},
  {0, 1, 4, 6, 9},
  {0, 1, 4, 7, 8},
  {0, 1, 4, 7, 9},
  {0, 1, 4, 8, 9},
  {0, 1, 5, 6, 7},
  {0, 1, 5, 6, 8},
  {0, 1, 5, 6, 9},
  {0, 1, 5, 7, 8},
  {0, 1, 5, 7, 9},
  {0, 1, 5, 8, 9},
  {0, 1, 6, 7, 8},
  {0, 1, 6, 7, 9},
  {0, 1, 6, 8, 9},
  {0, 1, 7, 8, 9},
  {0, 2, 3, 4, 5},
  {0, 2, 3, 4, 6},
  {0, 2, 3, 4, 7},
  {0, 2, 3, 4, 8},
  {0, 2, 3, 4, 9},
  {0, 2, 3, 5, 6},
  {0, 2, 3, 5, 7},
  {0, 2, 3, 5, 8},
  {0, 2, 3, 5, 9},
  {0, 2, 3, 6, 7},
  {0, 2, 3, 6, 8},
  {0, 2, 3, 6, 9},
  {0, 2, 3, 7, 8},
  {0, 2, 3, 7, 9},
  {0, 2, 3, 8, 9},
  {0, 2, 4, 5, 6},
  {0, 2, 4, 5, 7},
  {0, 2, 4, 5, 8},
  {0, 2, 4, 5, 9},
  {0, 2, 4, 6, 7},
  {0, 2, 4, 6, 8},
  {0, 2, 4, 6, 9},
  {0, 2, 4, 7, 8},
  {0, 2, 4, 7, 9},
  {0, 2, 4, 8, 9},
  {0, 2, 5, 6, 7},
  {0, 2, 5, 6, 8},
  {0, 2, 5, 6, 9},
  {0, 2, 5, 7, 8},
  {0, 2, 5, 7, 9},
  {0, 2, 5, 8, 9},
  {0, 2, 6, 7, 8},
  {0, 2, 6, 7, 9},
  {0, 2, 6, 8, 9},
  {0, 2, 7, 8, 9},
  {0, 3, 4, 5, 6},
  {0, 3, 4, 5, 7},
  {0, 3, 4, 5, 8},
  {0, 3, 4, 5, 9},
  {0, 3, 4, 6, 7},
  {0, 3, 4, 6, 8},
  {0, 3, 4, 6, 9},
  {0, 3, 4, 7, 8},
  {0, 3, 4, 7, 9},
  {0, 3, 4, 8, 9},
  {0, 3, 5, 6, 7},
  {0, 3, 5, 6, 8},
  {0, 3, 5, 6, 9},
  {0, 3, 5, 7, 8},
  {0, 3, 5, 7, 9},
  {0, 3, 5, 8, 9},
  {0, 3, 6, 7, 8},
  {0, 3, 6, 7, 9},
  {0, 3, 6, 8, 9},
  {0, 3, 7, 8, 9},
  {0, 4, 5, 6, 7},
  {0, 4, 5, 6, 8},
  {0, 4, 5, 6, 9},
  {0, 4, 5, 7, 8},
  {0, 4, 5, 7, 9},
  {0, 4, 5, 8, 9},
  {0, 4, 6, 7, 8},
  {0, 4, 6, 7, 9},
  {0, 4, 6, 8, 9},
  {0, 4, 7, 8, 9},
  {0, 5, 6, 7, 8},
  {0, 5, 6, 7, 9},
  {0, 5, 6, 8, 9},
  {0, 5, 7, 8, 9},
  {0, 6, 7, 8, 9},
  {1, 2, 3, 4, 5},
  {1, 2, 3, 4, 6},
  {1, 2, 3, 4, 7},
  {1, 2, 3, 4, 8},
  {1, 2, 3, 4, 9},
  {1, 2, 3, 5, 6},
  {1, 2, 3, 5, 7},
  {1, 2, 3, 5, 8},
  {1, 2, 3, 5, 9},
  {1, 2, 3, 6, 7},
  {1, 2, 3, 6, 8},
  {1, 2, 3, 6, 9},
  {1, 2, 3, 7, 8},
  {1, 2, 3, 7, 9},
  {1, 2, 3, 8, 9},
  {1, 2, 4, 5, 6},
  {1, 2, 4, 5, 7},
  {1, 2, 4, 5, 8},
  {1, 2, 4, 5, 9},
  {1, 2, 4, 6, 7},
  {1, 2, 4, 6, 8},
  {1, 2, 4, 6, 9},
  {1, 2, 4, 7, 8},
  {1, 2, 4, 7, 9},
  {1, 2, 4, 8, 9},
  {1, 2, 5, 6, 7},
  {1, 2, 5, 6, 8},
  {1, 2, 5, 6, 9},
  {1, 2, 5, 7, 8},
  {1, 2, 5, 7, 9},
  {1, 2, 5, 8, 9},
  {1, 2, 6, 7, 8},
  {1, 2, 6, 7, 9},
  {1, 2, 6, 8, 9},
  {1, 2, 7, 8, 9},
  {1, 3, 4, 5, 6},
  {1, 3, 4, 5, 7},
  {1, 3, 4, 5, 8},
  {1, 3, 4, 5, 9},
  {1, 3, 4, 6, 7},
  {1, 3, 4, 6, 8},
  {1, 3, 4, 6, 9},
  {1, 3, 4, 7, 8},
  {1, 3, 4, 7, 9},
  {1, 3, 4, 8, 9},
  {1, 3, 5, 6, 7},
  {1, 3, 5, 6, 8},
  {1, 3, 5, 6, 9},
  {1, 3, 5, 7, 8},
  {1, 3, 5, 7, 9},
  {1, 3, 5, 8, 9},
  {1, 3, 6, 7, 8},
  {1, 3, 6, 7, 9},
  {1, 3, 6, 8, 9},
  {1, 3, 7, 8, 9},
  {1, 4, 5, 6, 7},
  {1, 4, 5, 6, 8},
  {1, 4, 5, 6, 9},
  {1, 4, 5, 7, 8},
  {1, 4, 5, 7, 9},
  {1, 4, 5, 8, 9},
  {1, 4, 6, 7, 8},
  {1, 4, 6, 7, 9},
  {1, 4, 6, 8, 9},
  {1, 4, 7, 8, 9},
  {1, 5, 6, 7, 8},
  {1, 5, 6, 7, 9},
  {1, 5, 6, 8, 9},
  {1, 5, 7, 8, 9},
  {1, 6, 7, 8, 9},
  {2, 3, 4, 5, 6},
  {2, 3, 4, 5, 7},
  {2, 3, 4, 5, 8},
  {2, 3, 4, 5, 9},
  {2, 3, 4, 6, 7},
  {2, 3, 4, 6, 8},
  {2, 3, 4, 6, 9},
  {2, 3, 4, 7, 8},
  {2, 3, 4, 7, 9},
  {2, 3, 4, 8, 9},
  {2, 3, 5, 6, 7},
  {2, 3, 5, 6, 8},
  {2, 3, 5, 6, 9},
  {2, 3, 5, 7, 8},
  {2, 3, 5, 7, 9},
  {2, 3, 5, 8, 9},
  {2, 3, 6, 7, 8},
  {2, 3, 6, 7, 9},
  {2, 3, 6, 8, 9},
  {2, 3, 7, 8, 9},
  {2, 4, 5, 6, 7},
  {2, 4, 5, 6, 8},
  {2, 4, 5, 6, 9},
  {2, 4, 5, 7, 8},
  {2, 4, 5, 7, 9},
  {2, 4, 5, 8, 9},
  {2, 4, 6, 7, 8},
  {2, 4, 6, 7, 9},
  {2, 4, 6, 8, 9},
  {2, 4, 7, 8, 9},
  {2, 5, 6, 7, 8},
  {2, 5, 6, 7, 9},
  {2, 5, 6, 8, 9},
  {2, 5, 7, 8, 9},
  {2, 6, 7, 8, 9},
  {3, 4, 5, 6, 7},
  {3, 4, 5, 6, 8},
  {3, 4, 5, 6, 9},
  {3, 4, 5, 7, 8},
  {3, 4, 5, 7, 9},
  {3, 4, 5, 8, 9},
  {3, 4, 6, 7, 8},
  {3, 4, 6, 7, 9},
  {3, 4, 6, 8, 9},
  {3, 4, 7, 8, 9},
  {3, 5, 6, 7, 8},
  {3, 5, 6, 7, 9},
  {3, 5, 6, 8, 9},
  {3, 5, 7, 8, 9},
  {3, 6, 7, 8, 9},
  {4, 5, 6, 7, 8},
  {4, 5, 6, 7, 9},
  {4, 5, 6, 8, 9},
  {4, 5, 7, 8, 9},
  {4, 6, 7, 8, 9},
  {5, 6, 7, 8, 9}]
theorem fixedNimplyRow1_support_list_exact : fixedNimplyRow1Certificates.map TableSupportCertificate.support = fixedNimplyRow1SupportList := by rfl
theorem fixedNimplyRow1_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow1SupportList 5 = true := by decide
theorem fixedNimplyRow1_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 →
      ∃ c ∈ fixedNimplyRow1Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow1Certificates fixedNimplyRow1SupportList 5 fixedNimplyRow1_support_list_exact fixedNimplyRow1_coverage_check
theorem fixedNimplyRow1_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow1Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow1False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow1Zeros fixedNimplyRow1False
    fixedNimplyRow1Certificates 5 (by decide) fixedNimplyRow1_all_checked
    fixedNimplyRow1_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
