module
public import CryptoQUBO.ShaSourceTables
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def sha1SourceFeedForward (initial result : Sha1Registers) : Sha1Registers :=
  ⟨initial.a+result.a,initial.b+result.b,initial.c+result.c,initial.d+result.d,initial.e+result.e⟩
def sha1FipsFeedForward (initial result : Sha1Registers) : Sha1Registers :=
  ⟨result.a+initial.a,result.b+initial.b,result.c+initial.c,result.d+initial.d,result.e+initial.e⟩
def sha256SourceFeedForward (initial result : Sha256Registers) : Sha256Registers :=
  ⟨initial.a+result.a,initial.b+result.b,initial.c+result.c,initial.d+result.d,
    initial.e+result.e,initial.f+result.f,initial.g+result.g,initial.h+result.h⟩
def sha256FipsFeedForward (initial result : Sha256Registers) : Sha256Registers :=
  ⟨result.a+initial.a,result.b+initial.b,result.c+initial.c,result.d+initial.d,
    result.e+initial.e,result.f+initial.f,result.g+initial.g,result.h+initial.h⟩

theorem sha1_feedforward (initial result : Sha1Registers) :
    sha1SourceFeedForward initial result=sha1FipsFeedForward initial result := by
  simp only [sha1SourceFeedForward,sha1FipsFeedForward,BitVec.add_comm]
theorem sha256_feedforward (initial result : Sha256Registers) :
    sha256SourceFeedForward initial result=sha256FipsFeedForward initial result := by
  simp only [sha256SourceFeedForward,sha256FipsFeedForward,BitVec.add_comm]

def sha1PythonCompress (initial : Sha1Registers) (block : ShaBlock) : Sha1Registers :=
  sha1SourceFeedForward initial (sha1Run sha1SourceStep sha1PythonKeys (sha1SourceSchedule block) 80 0 initial)
def sha1FipsCompress (initial : Sha1Registers) (block : ShaBlock) : Sha1Registers :=
  sha1FipsFeedForward initial (sha1Run sha1FipsStep sha1FipsKeys (sha1FipsSchedule block) 80 0 initial)
def sha256PythonCompress (initial : Sha256Registers) (block : ShaBlock) : Sha256Registers :=
  sha256SourceFeedForward initial (sha256Run sha256SourceStep sha256PythonKeys (sha256SourceSchedule block) 64 0 initial)
def sha256FipsCompress (initial : Sha256Registers) (block : ShaBlock) : Sha256Registers :=
  sha256FipsFeedForward initial (sha256Run sha256FipsStep sha256FipsKeys (sha256FipsSchedule block) 64 0 initial)

theorem sha1_full_compress (initial : Sha1Registers) (block : ShaBlock) :
    sha1PythonCompress initial block=sha1FipsCompress initial block := by
  rw [sha1PythonCompress,sha1FipsCompress,sha1_feedforward,sha1_all_rounds,
    sha1_python_keys_fips,sha1_all_schedule]
theorem sha256_full_compress (initial : Sha256Registers) (block : ShaBlock) :
    sha256PythonCompress initial block=sha256FipsCompress initial block := by
  rw [sha256PythonCompress,sha256FipsCompress,sha256_feedforward,sha256_all_rounds,
    sha256_python_keys_fips,sha256_all_schedule]

def sha1PythonBlocks (blocks : List ShaBlock) : Sha1Registers := blocks.foldl sha1PythonCompress sha1PythonInitial
def sha1FipsBlocks (blocks : List ShaBlock) : Sha1Registers := blocks.foldl sha1FipsCompress sha1FipsInitial
def sha256PythonBlocks (blocks : List ShaBlock) : Sha256Registers := blocks.foldl sha256PythonCompress sha256PythonInitial
def sha256FipsBlocks (blocks : List ShaBlock) : Sha256Registers := blocks.foldl sha256FipsCompress sha256FipsInitial

theorem sha1_all_blocks (blocks : List ShaBlock) : sha1PythonBlocks blocks=sha1FipsBlocks blocks := by
  have h : sha1PythonCompress=sha1FipsCompress := by funext initial block;exact sha1_full_compress initial block
  simp only [sha1PythonBlocks,sha1FipsBlocks,h,sha1_python_initial_fips]
theorem sha256_all_blocks (blocks : List ShaBlock) : sha256PythonBlocks blocks=sha256FipsBlocks blocks := by
  have h : sha256PythonCompress=sha256FipsCompress := by funext initial block;exact sha256_full_compress initial block
  simp only [sha256PythonBlocks,sha256FipsBlocks,h,sha256_python_initial_fips]

theorem sha1_round_lookup_bounds (block : ShaBlock) (round : Fin 80) :
    round.val<sha1PythonKeys.length ∧ round.val<(sha1SourceSchedule block).length := by
  simp only [sha1_python_key_length,sha1_schedule_length]
  exact ⟨round.isLt,round.isLt⟩
theorem sha256_round_lookup_bounds (block : ShaBlock) (round : Fin 64) :
    round.val<sha256PythonKeys.length ∧ round.val<(sha256SourceSchedule block).length := by
  simp only [sha256_python_key_length,sha256_schedule_length]
  exact ⟨round.isLt,round.isLt⟩

end CryptoQUBO
