module
public import CryptoQUBO.FixedNimplyTableSupportRow1
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow2Zeros : Finset (Fin 16) := {0, 4, 6, 9, 11, 12, 14}
def fixedNimplyRow2False : Finset (Fin 16) := {2, 3}
def fixedNimplyRow2Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3, 4}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 5}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 3, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 3, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 5}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 4, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 4, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 7}, [(1, 2)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{0, 1, 2, 5, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 5, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 2, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 7, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 1, 2, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{0, 1, 3, 4, 5}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 6}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 7}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk0_check :
    fixedNimplyRow2Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk0_checked : ∀ c ∈ fixedNimplyRow2Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk0 fixedNimplyRow2Chunk0_check

def fixedNimplyRow2Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 3, 4, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 4, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 6}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 5, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 3, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 6}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 5, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 4, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk1_check :
    fixedNimplyRow2Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk1_checked : ∀ c ∈ fixedNimplyRow2Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk1 fixedNimplyRow2Chunk1_check

def fixedNimplyRow2Chunk2 : List TableSupportCertificate := [
  ⟨{0, 1, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 1, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 2, 3, 4, 5}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 6}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 3, 4, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 4, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 6}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 7}, [(1, 2)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 3, 5, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 5, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 3, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 3, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 3, 7, 9}, [(1, 3)], [(1, 0), (1, 11), (-1, 12)]⟩,
  ⟨{0, 2, 3, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 5, 6}, [(1, 2)], [(1, 6)]⟩]
theorem fixedNimplyRow2Chunk2_check :
    fixedNimplyRow2Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk2_checked : ∀ c ∈ fixedNimplyRow2Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk2 fixedNimplyRow2Chunk2_check

def fixedNimplyRow2Chunk3 : List TableSupportCertificate := [
  ⟨{0, 2, 4, 5, 7}, [(1, 2)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 4, 5, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 5, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 4, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 4, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 4, 7, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 4, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 5, 6, 7}, [(1, 2)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{0, 2, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 5, 7, 8}, [(1, 2)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{0, 2, 5, 7, 9}, [(1, 3)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{0, 2, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 6, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 6, 7, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 2, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{0, 2, 7, 8, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{0, 3, 4, 5, 6}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 5, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 7}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk3_check :
    fixedNimplyRow2Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk3_checked : ∀ c ∈ fixedNimplyRow2Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk3 fixedNimplyRow2Chunk3_check

def fixedNimplyRow2Chunk4 : List TableSupportCertificate := [
  ⟨{0, 3, 4, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 4, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 3, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk4_check :
    fixedNimplyRow2Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk4_checked : ∀ c ∈ fixedNimplyRow2Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk4 fixedNimplyRow2Chunk4_check

def fixedNimplyRow2Chunk5 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{0, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 2, 3, 4, 5}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 4, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 4, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 7}, [(1, 2)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 3, 5, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 5, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 3, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 7, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{1, 2, 3, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 6}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 5, 7}, [(1, 2)], [(-1, 4), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{1, 2, 4, 5, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩]
theorem fixedNimplyRow2Chunk5_check :
    fixedNimplyRow2Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk5_checked : ∀ c ∈ fixedNimplyRow2Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk5 fixedNimplyRow2Chunk5_check

def fixedNimplyRow2Chunk6 : List TableSupportCertificate := [
  ⟨{1, 2, 4, 5, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 4, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 4, 7, 8}, [(1, 2)], [(1, 11)]⟩,
  ⟨{1, 2, 4, 7, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{1, 2, 4, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 5, 6, 7}, [(1, 2)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 5, 6, 8}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 5, 6, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 5, 7, 8}, [(1, 2)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 5, 7, 9}, [(1, 3)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{1, 2, 5, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 6, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 6, 7, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 6, 8, 9}, [(1, 2)], [(1, 0), (-1, 4), (1, 6)]⟩,
  ⟨{1, 2, 7, 8, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{1, 3, 4, 5, 6}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 5, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 6, 9}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk6_check :
    fixedNimplyRow2Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk6_checked : ∀ c ∈ fixedNimplyRow2Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk6 fixedNimplyRow2Chunk6_check

def fixedNimplyRow2Chunk7 : List TableSupportCertificate := [
  ⟨{1, 3, 4, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 4, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 3, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk7_check :
    fixedNimplyRow2Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk7_checked : ∀ c ∈ fixedNimplyRow2Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk7 fixedNimplyRow2Chunk7_check

def fixedNimplyRow2Chunk8 : List TableSupportCertificate := [
  ⟨{1, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{1, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{2, 3, 4, 5, 6}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5, 7}, [(1, 2)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 3, 4, 5, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 6, 7}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 4, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 4, 7, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{2, 3, 4, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 5, 6, 7}, [(1, 2)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{2, 3, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 5, 7, 8}, [(1, 2)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{2, 3, 5, 7, 9}, [(1, 3)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{2, 3, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 6, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 6, 7, 9}, [(1, 2), (1, 15)], [(1, 11), (1, 14)]⟩,
  ⟨{2, 3, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 8, 9}, [(1, 3)], [(1, 11)]⟩]
theorem fixedNimplyRow2Chunk8_check :
    fixedNimplyRow2Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk8_checked : ∀ c ∈ fixedNimplyRow2Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk8 fixedNimplyRow2Chunk8_check

def fixedNimplyRow2Chunk9 : List TableSupportCertificate := [
  ⟨{2, 4, 5, 6, 7}, [(1, 2)], [(1, 6), (-1, 9), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 4, 5, 6, 8}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 4, 5, 6, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 4, 5, 7, 8}, [(1, 2)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 4, 5, 7, 9}, [(1, 3)], [(-1, 0), (1, 6), (1, 11), (1, 12), (-1, 14)]⟩,
  ⟨{2, 4, 5, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 4, 6, 7, 8}, [(1, 2)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 4, 6, 7, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 4, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 4, 7, 8, 9}, [(1, 3)], [(1, 11)]⟩,
  ⟨{2, 5, 6, 7, 8}, [(1, 2)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{2, 5, 6, 7, 9}, [(1, 3)], [(1, 0), (1, 6), (-1, 9), (1, 11), (-1, 14)]⟩,
  ⟨{2, 5, 6, 8, 9}, [(1, 2)], [(1, 6)]⟩,
  ⟨{2, 5, 7, 8, 9}, [(1, 3)], [(1, 6), (1, 11), (-1, 14)]⟩,
  ⟨{2, 6, 7, 8, 9}, [(1, 3)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{3, 4, 5, 6, 7}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 6, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 5, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 4, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk9_check :
    fixedNimplyRow2Chunk9.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk9_checked : ∀ c ∈ fixedNimplyRow2Chunk9, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk9 fixedNimplyRow2Chunk9_check

def fixedNimplyRow2Chunk10 : List TableSupportCertificate := [
  ⟨{3, 4, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{3, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 8}, [(1, 2)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 7, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{4, 5, 6, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{4, 5, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{4, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩,
  ⟨{5, 6, 7, 8, 9}, [(1, 2)], [(1, 0)]⟩]
theorem fixedNimplyRow2Chunk10_check :
    fixedNimplyRow2Chunk10.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False) = true := by decide
theorem fixedNimplyRow2Chunk10_checked : ∀ c ∈ fixedNimplyRow2Chunk10, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False fixedNimplyRow2Chunk10 fixedNimplyRow2Chunk10_check

def fixedNimplyRow2Certificates : List TableSupportCertificate := fixedNimplyRow2Chunk0 ++ (fixedNimplyRow2Chunk1 ++ (fixedNimplyRow2Chunk2 ++ (fixedNimplyRow2Chunk3 ++ (fixedNimplyRow2Chunk4 ++ (fixedNimplyRow2Chunk5 ++ (fixedNimplyRow2Chunk6 ++ (fixedNimplyRow2Chunk7 ++ (fixedNimplyRow2Chunk8 ++ (fixedNimplyRow2Chunk9 ++ (fixedNimplyRow2Chunk10))))))))))
theorem fixedNimplyRow2_all_checked : ∀ c ∈ fixedNimplyRow2Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False := by
  intro c hc
  simp only [fixedNimplyRow2Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8 | h9 | h10
  · exact fixedNimplyRow2Chunk0_checked c h0
  · exact fixedNimplyRow2Chunk1_checked c h1
  · exact fixedNimplyRow2Chunk2_checked c h2
  · exact fixedNimplyRow2Chunk3_checked c h3
  · exact fixedNimplyRow2Chunk4_checked c h4
  · exact fixedNimplyRow2Chunk5_checked c h5
  · exact fixedNimplyRow2Chunk6_checked c h6
  · exact fixedNimplyRow2Chunk7_checked c h7
  · exact fixedNimplyRow2Chunk8_checked c h8
  · exact fixedNimplyRow2Chunk9_checked c h9
  · exact fixedNimplyRow2Chunk10_checked c h10
def fixedNimplyRow2SupportList : List (Finset (Fin 10)) := [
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
theorem fixedNimplyRow2_support_list_exact : fixedNimplyRow2Certificates.map TableSupportCertificate.support = fixedNimplyRow2SupportList := by rfl
theorem fixedNimplyRow2_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow2SupportList 5 = true := by decide
theorem fixedNimplyRow2_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 5 →
      ∃ c ∈ fixedNimplyRow2Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow2Certificates fixedNimplyRow2SupportList 5 fixedNimplyRow2_support_list_exact fixedNimplyRow2_coverage_check
theorem fixedNimplyRow2_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow2Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow2False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    6 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow2Zeros fixedNimplyRow2False
    fixedNimplyRow2Certificates 5 (by decide) fixedNimplyRow2_all_checked
    fixedNimplyRow2_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
