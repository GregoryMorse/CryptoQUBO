module
public import CryptoQUBO.FixedNimplyTableSupportRow7
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyRow8Zeros : Finset (Fin 16) := {0, 2, 4, 6, 9, 11, 12}
def fixedNimplyRow8False : Finset (Fin 16) := {14, 15}
def fixedNimplyRow8Chunk0 : List TableSupportCertificate := [
  ⟨{0, 1, 2, 3}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 5}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 2, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 1, 2, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 2, 8}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 2, 9}, [(1, 14)], [(-2, 0), (1, 2), (1, 4), (1, 9)]⟩,
  ⟨{0, 1, 3, 4}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 3, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 3, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 3, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 3, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 1, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 1, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{0, 1, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{0, 1, 6, 8}, [(1, 14)], [(1, 12)]⟩]
theorem fixedNimplyRow8Chunk0_check :
    fixedNimplyRow8Chunk0.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk0_checked : ∀ c ∈ fixedNimplyRow8Chunk0, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk0 fixedNimplyRow8Chunk0_check

def fixedNimplyRow8Chunk1 : List TableSupportCertificate := [
  ⟨{0, 1, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 1, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 1, 8, 9}, [(1, 14)], [(-1, 0), (1, 4), (1, 9)]⟩,
  ⟨{0, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 3, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 3, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{0, 2, 5, 8}, [(1, 14)], [(1, 11)]⟩,
  ⟨{0, 2, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 2, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{0, 2, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{0, 2, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩]
theorem fixedNimplyRow8Chunk1_check :
    fixedNimplyRow8Chunk1.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk1_checked : ∀ c ∈ fixedNimplyRow8Chunk1, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk1 fixedNimplyRow8Chunk1_check

def fixedNimplyRow8Chunk2 : List TableSupportCertificate := [
  ⟨{0, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 9)]⟩,
  ⟨{0, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 4, 6}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 3, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 3, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 3, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 3, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 3, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 5, 9}, [(1, 15)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩]
theorem fixedNimplyRow8Chunk2_check :
    fixedNimplyRow8Chunk2.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk2_checked : ∀ c ∈ fixedNimplyRow8Chunk2, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk2 fixedNimplyRow8Chunk2_check

def fixedNimplyRow8Chunk3 : List TableSupportCertificate := [
  ⟨{0, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{0, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{0, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{0, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 11)]⟩,
  ⟨{0, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{0, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{0, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 9)]⟩,
  ⟨{1, 2, 3, 4}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 3, 5}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 2, 3, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 3, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 3, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 3, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 4, 5}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 2, 4, 6}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 2, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{1, 2, 5, 6}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩]
theorem fixedNimplyRow8Chunk3_check :
    fixedNimplyRow8Chunk3.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk3_checked : ∀ c ∈ fixedNimplyRow8Chunk3, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk3 fixedNimplyRow8Chunk3_check

def fixedNimplyRow8Chunk4 : List TableSupportCertificate := [
  ⟨{1, 2, 5, 7}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{1, 2, 5, 8}, [(1, 14)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 2, 6, 7}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 2, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 2, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 4)]⟩,
  ⟨{1, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 3, 4, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 3, 4, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 4, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 3, 5, 6}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 5, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 3, 5, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 3, 6, 8}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 3, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 3, 8, 9}, [(1, 14)], [(1, 4)]⟩]
theorem fixedNimplyRow8Chunk4_check :
    fixedNimplyRow8Chunk4.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk4_checked : ∀ c ∈ fixedNimplyRow8Chunk4, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk4 fixedNimplyRow8Chunk4_check

def fixedNimplyRow8Chunk5 : List TableSupportCertificate := [
  ⟨{1, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 4), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{1, 4, 6, 7}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 6, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 4, 7, 8}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 7, 9}, [(1, 14)], [(-1, 4), (1, 6), (1, 12)]⟩,
  ⟨{1, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{1, 5, 6, 7}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 8}, [(1, 14)], [(1, 4), (-1, 9), (1, 11)]⟩,
  ⟨{1, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 4), (1, 11)]⟩,
  ⟨{1, 5, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{1, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 4), (1, 11)]⟩,
  ⟨{1, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{1, 6, 8, 9}, [(1, 14)], [(1, 4)]⟩,
  ⟨{1, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 4, 5}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 3, 4, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 3, 4, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩]
theorem fixedNimplyRow8Chunk5_check :
    fixedNimplyRow8Chunk5.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk5_checked : ∀ c ∈ fixedNimplyRow8Chunk5, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk5 fixedNimplyRow8Chunk5_check

def fixedNimplyRow8Chunk6 : List TableSupportCertificate := [
  ⟨{2, 3, 4, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 3, 5, 6}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 5, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 3, 5, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 6, 7}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 3, 6, 8}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 3, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{2, 3, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 3, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 4, 5, 6}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 7}, [(1, 14)], [(-1, 0), (-1, 2), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 8}, [(1, 14)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{2, 4, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 6, 8}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 6, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{2, 4, 8, 9}, [(1, 14)], [(-1, 0), (1, 2), (1, 12)]⟩,
  ⟨{2, 5, 6, 7}, [(1, 14)], [(1, 0), (-1, 2), (1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{2, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩]
theorem fixedNimplyRow8Chunk6_check :
    fixedNimplyRow8Chunk6.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk6_checked : ∀ c ∈ fixedNimplyRow8Chunk6, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk6 fixedNimplyRow8Chunk6_check

def fixedNimplyRow8Chunk7 : List TableSupportCertificate := [
  ⟨{2, 5, 7, 8}, [(1, 14)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 7, 9}, [(1, 15)], [(-1, 2), (1, 6), (1, 11)]⟩,
  ⟨{2, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 2), (1, 11)]⟩,
  ⟨{2, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 7, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{2, 6, 8, 9}, [(1, 14)], [(1, 2)]⟩,
  ⟨{2, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{3, 4, 5, 6}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 5, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 7}, [(1, 15)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 6, 8}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 4, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{3, 4, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{3, 4, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{3, 5, 6, 7}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 5, 6, 8}, [(1, 14)], [(1, 0), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 6, 9}, [(1, 15)], [(1, 11)]⟩,
  ⟨{3, 5, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{3, 5, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 0), (1, 11)]⟩,
  ⟨{3, 6, 7, 8}, [(1, 14)], [(1, 6)]⟩]
theorem fixedNimplyRow8Chunk7_check :
    fixedNimplyRow8Chunk7.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk7_checked : ∀ c ∈ fixedNimplyRow8Chunk7, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk7 fixedNimplyRow8Chunk7_check

def fixedNimplyRow8Chunk8 : List TableSupportCertificate := [
  ⟨{3, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{3, 6, 8, 9}, [(1, 14)], [(1, 0)]⟩,
  ⟨{3, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩,
  ⟨{4, 5, 6, 7}, [(1, 14)], [(-1, 0), (1, 6), (-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 8}, [(1, 14)], [(-1, 9), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 6, 9}, [(1, 15)], [(-1, 0), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 8}, [(1, 14)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 7, 9}, [(1, 15)], [(-2, 0), (1, 6), (1, 11), (1, 12)]⟩,
  ⟨{4, 5, 8, 9}, [(1, 3), (1, 14)], [(1, 11), (1, 12)]⟩,
  ⟨{4, 6, 7, 8}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 7, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{4, 6, 8, 9}, [(1, 14)], [(1, 12)]⟩,
  ⟨{4, 7, 8, 9}, [(1, 14)], [(-1, 0), (1, 6), (1, 12)]⟩,
  ⟨{5, 6, 7, 8}, [(1, 14)], [(1, 6), (-1, 9), (1, 11)]⟩,
  ⟨{5, 6, 7, 9}, [(1, 15)], [(-1, 0), (1, 6), (1, 11)]⟩,
  ⟨{5, 6, 8, 9}, [(1, 3), (1, 14)], [(2, 0), (-1, 9), (1, 11)]⟩,
  ⟨{5, 7, 8, 9}, [(1, 3), (1, 14)], [(1, 6), (1, 11)]⟩,
  ⟨{6, 7, 8, 9}, [(1, 14)], [(1, 6)]⟩]
theorem fixedNimplyRow8Chunk8_check :
    fixedNimplyRow8Chunk8.all (tableCertificateCheck fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False) = true := by decide
theorem fixedNimplyRow8Chunk8_checked : ∀ c ∈ fixedNimplyRow8Chunk8, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False :=
  table_certificate_list_sound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False fixedNimplyRow8Chunk8 fixedNimplyRow8Chunk8_check

def fixedNimplyRow8Certificates : List TableSupportCertificate := fixedNimplyRow8Chunk0 ++ (fixedNimplyRow8Chunk1 ++ (fixedNimplyRow8Chunk2 ++ (fixedNimplyRow8Chunk3 ++ (fixedNimplyRow8Chunk4 ++ (fixedNimplyRow8Chunk5 ++ (fixedNimplyRow8Chunk6 ++ (fixedNimplyRow8Chunk7 ++ (fixedNimplyRow8Chunk8))))))))
theorem fixedNimplyRow8_all_checked : ∀ c ∈ fixedNimplyRow8Certificates, c.Checked fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False := by
  intro c hc
  simp only [fixedNimplyRow8Certificates, List.mem_append] at hc
  rcases hc with h0 | h1 | h2 | h3 | h4 | h5 | h6 | h7 | h8
  · exact fixedNimplyRow8Chunk0_checked c h0
  · exact fixedNimplyRow8Chunk1_checked c h1
  · exact fixedNimplyRow8Chunk2_checked c h2
  · exact fixedNimplyRow8Chunk3_checked c h3
  · exact fixedNimplyRow8Chunk4_checked c h4
  · exact fixedNimplyRow8Chunk5_checked c h5
  · exact fixedNimplyRow8Chunk6_checked c h6
  · exact fixedNimplyRow8Chunk7_checked c h7
  · exact fixedNimplyRow8Chunk8_checked c h8
def fixedNimplyRow8SupportList : List (Finset (Fin 10)) := [
  {0, 1, 2, 3},
  {0, 1, 2, 4},
  {0, 1, 2, 5},
  {0, 1, 2, 6},
  {0, 1, 2, 7},
  {0, 1, 2, 8},
  {0, 1, 2, 9},
  {0, 1, 3, 4},
  {0, 1, 3, 5},
  {0, 1, 3, 6},
  {0, 1, 3, 7},
  {0, 1, 3, 8},
  {0, 1, 3, 9},
  {0, 1, 4, 5},
  {0, 1, 4, 6},
  {0, 1, 4, 7},
  {0, 1, 4, 8},
  {0, 1, 4, 9},
  {0, 1, 5, 6},
  {0, 1, 5, 7},
  {0, 1, 5, 8},
  {0, 1, 5, 9},
  {0, 1, 6, 7},
  {0, 1, 6, 8},
  {0, 1, 6, 9},
  {0, 1, 7, 8},
  {0, 1, 7, 9},
  {0, 1, 8, 9},
  {0, 2, 3, 4},
  {0, 2, 3, 5},
  {0, 2, 3, 6},
  {0, 2, 3, 7},
  {0, 2, 3, 8},
  {0, 2, 3, 9},
  {0, 2, 4, 5},
  {0, 2, 4, 6},
  {0, 2, 4, 7},
  {0, 2, 4, 8},
  {0, 2, 4, 9},
  {0, 2, 5, 6},
  {0, 2, 5, 7},
  {0, 2, 5, 8},
  {0, 2, 5, 9},
  {0, 2, 6, 7},
  {0, 2, 6, 8},
  {0, 2, 6, 9},
  {0, 2, 7, 8},
  {0, 2, 7, 9},
  {0, 2, 8, 9},
  {0, 3, 4, 5},
  {0, 3, 4, 6},
  {0, 3, 4, 7},
  {0, 3, 4, 8},
  {0, 3, 4, 9},
  {0, 3, 5, 6},
  {0, 3, 5, 7},
  {0, 3, 5, 8},
  {0, 3, 5, 9},
  {0, 3, 6, 7},
  {0, 3, 6, 8},
  {0, 3, 6, 9},
  {0, 3, 7, 8},
  {0, 3, 7, 9},
  {0, 3, 8, 9},
  {0, 4, 5, 6},
  {0, 4, 5, 7},
  {0, 4, 5, 8},
  {0, 4, 5, 9},
  {0, 4, 6, 7},
  {0, 4, 6, 8},
  {0, 4, 6, 9},
  {0, 4, 7, 8},
  {0, 4, 7, 9},
  {0, 4, 8, 9},
  {0, 5, 6, 7},
  {0, 5, 6, 8},
  {0, 5, 6, 9},
  {0, 5, 7, 8},
  {0, 5, 7, 9},
  {0, 5, 8, 9},
  {0, 6, 7, 8},
  {0, 6, 7, 9},
  {0, 6, 8, 9},
  {0, 7, 8, 9},
  {1, 2, 3, 4},
  {1, 2, 3, 5},
  {1, 2, 3, 6},
  {1, 2, 3, 7},
  {1, 2, 3, 8},
  {1, 2, 3, 9},
  {1, 2, 4, 5},
  {1, 2, 4, 6},
  {1, 2, 4, 7},
  {1, 2, 4, 8},
  {1, 2, 4, 9},
  {1, 2, 5, 6},
  {1, 2, 5, 7},
  {1, 2, 5, 8},
  {1, 2, 5, 9},
  {1, 2, 6, 7},
  {1, 2, 6, 8},
  {1, 2, 6, 9},
  {1, 2, 7, 8},
  {1, 2, 7, 9},
  {1, 2, 8, 9},
  {1, 3, 4, 5},
  {1, 3, 4, 6},
  {1, 3, 4, 7},
  {1, 3, 4, 8},
  {1, 3, 4, 9},
  {1, 3, 5, 6},
  {1, 3, 5, 7},
  {1, 3, 5, 8},
  {1, 3, 5, 9},
  {1, 3, 6, 7},
  {1, 3, 6, 8},
  {1, 3, 6, 9},
  {1, 3, 7, 8},
  {1, 3, 7, 9},
  {1, 3, 8, 9},
  {1, 4, 5, 6},
  {1, 4, 5, 7},
  {1, 4, 5, 8},
  {1, 4, 5, 9},
  {1, 4, 6, 7},
  {1, 4, 6, 8},
  {1, 4, 6, 9},
  {1, 4, 7, 8},
  {1, 4, 7, 9},
  {1, 4, 8, 9},
  {1, 5, 6, 7},
  {1, 5, 6, 8},
  {1, 5, 6, 9},
  {1, 5, 7, 8},
  {1, 5, 7, 9},
  {1, 5, 8, 9},
  {1, 6, 7, 8},
  {1, 6, 7, 9},
  {1, 6, 8, 9},
  {1, 7, 8, 9},
  {2, 3, 4, 5},
  {2, 3, 4, 6},
  {2, 3, 4, 7},
  {2, 3, 4, 8},
  {2, 3, 4, 9},
  {2, 3, 5, 6},
  {2, 3, 5, 7},
  {2, 3, 5, 8},
  {2, 3, 5, 9},
  {2, 3, 6, 7},
  {2, 3, 6, 8},
  {2, 3, 6, 9},
  {2, 3, 7, 8},
  {2, 3, 7, 9},
  {2, 3, 8, 9},
  {2, 4, 5, 6},
  {2, 4, 5, 7},
  {2, 4, 5, 8},
  {2, 4, 5, 9},
  {2, 4, 6, 7},
  {2, 4, 6, 8},
  {2, 4, 6, 9},
  {2, 4, 7, 8},
  {2, 4, 7, 9},
  {2, 4, 8, 9},
  {2, 5, 6, 7},
  {2, 5, 6, 8},
  {2, 5, 6, 9},
  {2, 5, 7, 8},
  {2, 5, 7, 9},
  {2, 5, 8, 9},
  {2, 6, 7, 8},
  {2, 6, 7, 9},
  {2, 6, 8, 9},
  {2, 7, 8, 9},
  {3, 4, 5, 6},
  {3, 4, 5, 7},
  {3, 4, 5, 8},
  {3, 4, 5, 9},
  {3, 4, 6, 7},
  {3, 4, 6, 8},
  {3, 4, 6, 9},
  {3, 4, 7, 8},
  {3, 4, 7, 9},
  {3, 4, 8, 9},
  {3, 5, 6, 7},
  {3, 5, 6, 8},
  {3, 5, 6, 9},
  {3, 5, 7, 8},
  {3, 5, 7, 9},
  {3, 5, 8, 9},
  {3, 6, 7, 8},
  {3, 6, 7, 9},
  {3, 6, 8, 9},
  {3, 7, 8, 9},
  {4, 5, 6, 7},
  {4, 5, 6, 8},
  {4, 5, 6, 9},
  {4, 5, 7, 8},
  {4, 5, 7, 9},
  {4, 5, 8, 9},
  {4, 6, 7, 8},
  {4, 6, 7, 9},
  {4, 6, 8, 9},
  {4, 7, 8, 9},
  {5, 6, 7, 8},
  {5, 6, 7, 9},
  {5, 6, 8, 9},
  {5, 7, 8, 9},
  {6, 7, 8, 9}]
theorem fixedNimplyRow8_support_list_exact : fixedNimplyRow8Certificates.map TableSupportCertificate.support = fixedNimplyRow8SupportList := by rfl
theorem fixedNimplyRow8_coverage_check :
    tableSupportListCoverageCheck fixedNimplyRow8SupportList 4 = true := by decide
theorem fixedNimplyRow8_support_coverage :
    ∀ s : Finset (Fin 10), s.card = 4 →
      ∃ c ∈ fixedNimplyRow8Certificates, c.support = s :=
  table_certificate_cover_from_support_list fixedNimplyRow8Certificates fixedNimplyRow8SupportList 4 fixedNimplyRow8_support_list_exact fixedNimplyRow8_coverage_check
theorem fixedNimplyRow8_support_lower_bound (q : TableCoefficients)
    (hn : ∀ i, 0 ≤ tableVectorEnergy fixedNimplyFeatures q i)
    (hz : ∀ i ∈ fixedNimplyRow8Zeros, tableVectorEnergy fixedNimplyFeatures q i = 0)
    (hb : ∀ i ∈ fixedNimplyRow8False, 0 < tableVectorEnergy fixedNimplyFeatures q i) :
    5 ≤ (tableVectorSupport q).card := by
  have h := table_support_family_lower_bound fixedNimplyFeatures fixedNimplyRow8Zeros fixedNimplyRow8False
    fixedNimplyRow8Certificates 4 (by decide) fixedNimplyRow8_all_checked
    fixedNimplyRow8_support_coverage
    q hn hz hb
  omega

end CryptoQUBO
