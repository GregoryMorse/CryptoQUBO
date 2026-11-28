module
public import CryptoQUBO.Md5SourceCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def md5PythonProgram : List Md5Operation :=
  [⟨.f, .abcd, ⟨0, by decide⟩, 7, 3614090360⟩,
   ⟨.f, .dabc, ⟨1, by decide⟩, 12, 3905402710⟩,
   ⟨.f, .cdab, ⟨2, by decide⟩, 17, 606105819⟩,
   ⟨.f, .bcda, ⟨3, by decide⟩, 22, 3250441966⟩,
   ⟨.f, .abcd, ⟨4, by decide⟩, 7, 4118548399⟩,
   ⟨.f, .dabc, ⟨5, by decide⟩, 12, 1200080426⟩,
   ⟨.f, .cdab, ⟨6, by decide⟩, 17, 2821735955⟩,
   ⟨.f, .bcda, ⟨7, by decide⟩, 22, 4249261313⟩,
   ⟨.f, .abcd, ⟨8, by decide⟩, 7, 1770035416⟩,
   ⟨.f, .dabc, ⟨9, by decide⟩, 12, 2336552879⟩,
   ⟨.f, .cdab, ⟨10, by decide⟩, 17, 4294925233⟩,
   ⟨.f, .bcda, ⟨11, by decide⟩, 22, 2304563134⟩,
   ⟨.f, .abcd, ⟨12, by decide⟩, 7, 1804603682⟩,
   ⟨.f, .dabc, ⟨13, by decide⟩, 12, 4254626195⟩,
   ⟨.f, .cdab, ⟨14, by decide⟩, 17, 2792965006⟩,
   ⟨.f, .bcda, ⟨15, by decide⟩, 22, 1236535329⟩,
   ⟨.g, .abcd, ⟨1, by decide⟩, 5, 4129170786⟩,
   ⟨.g, .dabc, ⟨6, by decide⟩, 9, 3225465664⟩,
   ⟨.g, .cdab, ⟨11, by decide⟩, 14, 643717713⟩,
   ⟨.g, .bcda, ⟨0, by decide⟩, 20, 3921069994⟩,
   ⟨.g, .abcd, ⟨5, by decide⟩, 5, 3593408605⟩,
   ⟨.g, .dabc, ⟨10, by decide⟩, 9, 38016083⟩,
   ⟨.g, .cdab, ⟨15, by decide⟩, 14, 3634488961⟩,
   ⟨.g, .bcda, ⟨4, by decide⟩, 20, 3889429448⟩,
   ⟨.g, .abcd, ⟨9, by decide⟩, 5, 568446438⟩,
   ⟨.g, .dabc, ⟨14, by decide⟩, 9, 3275163606⟩,
   ⟨.g, .cdab, ⟨3, by decide⟩, 14, 4107603335⟩,
   ⟨.g, .bcda, ⟨8, by decide⟩, 20, 1163531501⟩,
   ⟨.g, .abcd, ⟨13, by decide⟩, 5, 2850285829⟩,
   ⟨.g, .dabc, ⟨2, by decide⟩, 9, 4243563512⟩,
   ⟨.g, .cdab, ⟨7, by decide⟩, 14, 1735328473⟩,
   ⟨.g, .bcda, ⟨12, by decide⟩, 20, 2368359562⟩,
   ⟨.h, .abcd, ⟨5, by decide⟩, 4, 4294588738⟩,
   ⟨.h, .dabc, ⟨8, by decide⟩, 11, 2272392833⟩,
   ⟨.h, .cdab, ⟨11, by decide⟩, 16, 1839030562⟩,
   ⟨.h, .bcda, ⟨14, by decide⟩, 23, 4259657740⟩,
   ⟨.h, .abcd, ⟨1, by decide⟩, 4, 2763975236⟩,
   ⟨.h, .dabc, ⟨4, by decide⟩, 11, 1272893353⟩,
   ⟨.h, .cdab, ⟨7, by decide⟩, 16, 4139469664⟩,
   ⟨.h, .bcda, ⟨10, by decide⟩, 23, 3200236656⟩,
   ⟨.h, .abcd, ⟨13, by decide⟩, 4, 681279174⟩,
   ⟨.h, .dabc, ⟨0, by decide⟩, 11, 3936430074⟩,
   ⟨.h, .cdab, ⟨3, by decide⟩, 16, 3572445317⟩,
   ⟨.h, .bcda, ⟨6, by decide⟩, 23, 76029189⟩,
   ⟨.h, .abcd, ⟨9, by decide⟩, 4, 3654602809⟩,
   ⟨.h, .dabc, ⟨12, by decide⟩, 11, 3873151461⟩,
   ⟨.h, .cdab, ⟨15, by decide⟩, 16, 530742520⟩,
   ⟨.h, .bcda, ⟨2, by decide⟩, 23, 3299628645⟩,
   ⟨.i, .abcd, ⟨0, by decide⟩, 6, 4096336452⟩,
   ⟨.i, .dabc, ⟨7, by decide⟩, 10, 1126891415⟩,
   ⟨.i, .cdab, ⟨14, by decide⟩, 15, 2878612391⟩,
   ⟨.i, .bcda, ⟨5, by decide⟩, 21, 4237533241⟩,
   ⟨.i, .abcd, ⟨12, by decide⟩, 6, 1700485571⟩,
   ⟨.i, .dabc, ⟨3, by decide⟩, 10, 2399980690⟩,
   ⟨.i, .cdab, ⟨10, by decide⟩, 15, 4293915773⟩,
   ⟨.i, .bcda, ⟨1, by decide⟩, 21, 2240044497⟩,
   ⟨.i, .abcd, ⟨8, by decide⟩, 6, 1873313359⟩,
   ⟨.i, .dabc, ⟨15, by decide⟩, 10, 4264355552⟩,
   ⟨.i, .cdab, ⟨6, by decide⟩, 15, 2734768916⟩,
   ⟨.i, .bcda, ⟨13, by decide⟩, 21, 1309151649⟩,
   ⟨.i, .abcd, ⟨4, by decide⟩, 6, 4149444226⟩,
   ⟨.i, .dabc, ⟨11, by decide⟩, 10, 3174756917⟩,
   ⟨.i, .cdab, ⟨2, by decide⟩, 15, 718787259⟩,
   ⟨.i, .bcda, ⟨9, by decide⟩, 21, 3951481745⟩]

def md5RFCProgram : List Md5Operation :=
  [⟨.f, .abcd, ⟨0, by decide⟩, 7, 3614090360⟩,
   ⟨.f, .dabc, ⟨1, by decide⟩, 12, 3905402710⟩,
   ⟨.f, .cdab, ⟨2, by decide⟩, 17, 606105819⟩,
   ⟨.f, .bcda, ⟨3, by decide⟩, 22, 3250441966⟩,
   ⟨.f, .abcd, ⟨4, by decide⟩, 7, 4118548399⟩,
   ⟨.f, .dabc, ⟨5, by decide⟩, 12, 1200080426⟩,
   ⟨.f, .cdab, ⟨6, by decide⟩, 17, 2821735955⟩,
   ⟨.f, .bcda, ⟨7, by decide⟩, 22, 4249261313⟩,
   ⟨.f, .abcd, ⟨8, by decide⟩, 7, 1770035416⟩,
   ⟨.f, .dabc, ⟨9, by decide⟩, 12, 2336552879⟩,
   ⟨.f, .cdab, ⟨10, by decide⟩, 17, 4294925233⟩,
   ⟨.f, .bcda, ⟨11, by decide⟩, 22, 2304563134⟩,
   ⟨.f, .abcd, ⟨12, by decide⟩, 7, 1804603682⟩,
   ⟨.f, .dabc, ⟨13, by decide⟩, 12, 4254626195⟩,
   ⟨.f, .cdab, ⟨14, by decide⟩, 17, 2792965006⟩,
   ⟨.f, .bcda, ⟨15, by decide⟩, 22, 1236535329⟩,
   ⟨.g, .abcd, ⟨1, by decide⟩, 5, 4129170786⟩,
   ⟨.g, .dabc, ⟨6, by decide⟩, 9, 3225465664⟩,
   ⟨.g, .cdab, ⟨11, by decide⟩, 14, 643717713⟩,
   ⟨.g, .bcda, ⟨0, by decide⟩, 20, 3921069994⟩,
   ⟨.g, .abcd, ⟨5, by decide⟩, 5, 3593408605⟩,
   ⟨.g, .dabc, ⟨10, by decide⟩, 9, 38016083⟩,
   ⟨.g, .cdab, ⟨15, by decide⟩, 14, 3634488961⟩,
   ⟨.g, .bcda, ⟨4, by decide⟩, 20, 3889429448⟩,
   ⟨.g, .abcd, ⟨9, by decide⟩, 5, 568446438⟩,
   ⟨.g, .dabc, ⟨14, by decide⟩, 9, 3275163606⟩,
   ⟨.g, .cdab, ⟨3, by decide⟩, 14, 4107603335⟩,
   ⟨.g, .bcda, ⟨8, by decide⟩, 20, 1163531501⟩,
   ⟨.g, .abcd, ⟨13, by decide⟩, 5, 2850285829⟩,
   ⟨.g, .dabc, ⟨2, by decide⟩, 9, 4243563512⟩,
   ⟨.g, .cdab, ⟨7, by decide⟩, 14, 1735328473⟩,
   ⟨.g, .bcda, ⟨12, by decide⟩, 20, 2368359562⟩,
   ⟨.h, .abcd, ⟨5, by decide⟩, 4, 4294588738⟩,
   ⟨.h, .dabc, ⟨8, by decide⟩, 11, 2272392833⟩,
   ⟨.h, .cdab, ⟨11, by decide⟩, 16, 1839030562⟩,
   ⟨.h, .bcda, ⟨14, by decide⟩, 23, 4259657740⟩,
   ⟨.h, .abcd, ⟨1, by decide⟩, 4, 2763975236⟩,
   ⟨.h, .dabc, ⟨4, by decide⟩, 11, 1272893353⟩,
   ⟨.h, .cdab, ⟨7, by decide⟩, 16, 4139469664⟩,
   ⟨.h, .bcda, ⟨10, by decide⟩, 23, 3200236656⟩,
   ⟨.h, .abcd, ⟨13, by decide⟩, 4, 681279174⟩,
   ⟨.h, .dabc, ⟨0, by decide⟩, 11, 3936430074⟩,
   ⟨.h, .cdab, ⟨3, by decide⟩, 16, 3572445317⟩,
   ⟨.h, .bcda, ⟨6, by decide⟩, 23, 76029189⟩,
   ⟨.h, .abcd, ⟨9, by decide⟩, 4, 3654602809⟩,
   ⟨.h, .dabc, ⟨12, by decide⟩, 11, 3873151461⟩,
   ⟨.h, .cdab, ⟨15, by decide⟩, 16, 530742520⟩,
   ⟨.h, .bcda, ⟨2, by decide⟩, 23, 3299628645⟩,
   ⟨.i, .abcd, ⟨0, by decide⟩, 6, 4096336452⟩,
   ⟨.i, .dabc, ⟨7, by decide⟩, 10, 1126891415⟩,
   ⟨.i, .cdab, ⟨14, by decide⟩, 15, 2878612391⟩,
   ⟨.i, .bcda, ⟨5, by decide⟩, 21, 4237533241⟩,
   ⟨.i, .abcd, ⟨12, by decide⟩, 6, 1700485571⟩,
   ⟨.i, .dabc, ⟨3, by decide⟩, 10, 2399980690⟩,
   ⟨.i, .cdab, ⟨10, by decide⟩, 15, 4293915773⟩,
   ⟨.i, .bcda, ⟨1, by decide⟩, 21, 2240044497⟩,
   ⟨.i, .abcd, ⟨8, by decide⟩, 6, 1873313359⟩,
   ⟨.i, .dabc, ⟨15, by decide⟩, 10, 4264355552⟩,
   ⟨.i, .cdab, ⟨6, by decide⟩, 15, 2734768916⟩,
   ⟨.i, .bcda, ⟨13, by decide⟩, 21, 1309151649⟩,
   ⟨.i, .abcd, ⟨4, by decide⟩, 6, 4149444226⟩,
   ⟨.i, .dabc, ⟨11, by decide⟩, 10, 3174756917⟩,
   ⟨.i, .cdab, ⟨2, by decide⟩, 15, 718787259⟩,
   ⟨.i, .bcda, ⟨9, by decide⟩, 21, 3951481745⟩]

def md5PythonInitial : Md5Registers :=
  ⟨BitVec.ofNat 32 1732584193, BitVec.ofNat 32 4023233417, BitVec.ofNat 32 2562383102, BitVec.ofNat 32 271733878⟩

def md5RFCInitial : Md5Registers :=
  ⟨BitVec.ofNat 32 1732584193, BitVec.ofNat 32 4023233417, BitVec.ofNat 32 2562383102, BitVec.ofNat 32 271733878⟩

theorem md5_python_program_rfc : md5PythonProgram = md5RFCProgram := by decide +kernel

theorem md5_python_initial_rfc : md5PythonInitial = md5RFCInitial := by decide +kernel

theorem md5_python_program_phases : md5PhaseCorrect .abcd md5PythonProgram := by decide +kernel

theorem md5_python_program_end : md5PhaseEnd .abcd md5PythonProgram = .abcd := by decide +kernel

theorem md5_python_program_length : md5PythonProgram.length=64 := by decide +kernel

theorem md5_python_all_rounds (block : Md5Block) (initial : Md5Registers) :
    md5SourceRun block md5PythonProgram initial = md5ReferenceRun block md5RFCProgram initial := by
  have h := md5_source_run_phase block md5PythonProgram .abcd md5_python_program_phases initial
  rw [md5_python_program_end] at h
  change md5SourceRun block md5PythonProgram initial =
    md5ReferenceRun block md5PythonProgram initial at h
  simpa only [md5_python_program_rfc] using h

def md5PythonCompress (initial : Md5Registers) (block : Md5Block) : Md5Registers :=
  md5FeedForward initial (md5SourceRun block md5PythonProgram initial)

def md5RFCCompress (initial : Md5Registers) (block : Md5Block) : Md5Registers :=
  md5FeedForward initial (md5ReferenceRun block md5RFCProgram initial)

theorem md5_python_compress (initial : Md5Registers) (block : Md5Block) :
    md5PythonCompress initial block = md5RFCCompress initial block := by
  rw [md5PythonCompress,md5RFCCompress,md5_python_all_rounds]

def md5PythonBlocks (blocks : List Md5Block) : Md5Registers :=
  blocks.foldl md5PythonCompress md5PythonInitial

def md5RFCBlocks (blocks : List Md5Block) : Md5Registers :=
  blocks.foldl md5RFCCompress md5RFCInitial

theorem md5_python_all_blocks (blocks : List Md5Block) :
    md5PythonBlocks blocks = md5RFCBlocks blocks := by
  unfold md5PythonBlocks md5RFCBlocks
  rw [md5_python_initial_rfc]
  have h : md5PythonCompress=md5RFCCompress := by
    funext state block
    exact md5_python_compress state block
  rw [h]

end CryptoQUBO
