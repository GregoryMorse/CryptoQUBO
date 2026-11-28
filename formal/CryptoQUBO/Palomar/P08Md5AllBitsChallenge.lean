module
public import Std
public import Init.Data.BitVec.Lemmas

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-! The mathematical MD5 word operations use the concrete two register
orders. The ordered program and reference program specify all 64 rounds.
The final equality retains every finite bit message and low-64-bit length
padding, including messages that do not end at a byte boundary. -/

abbrev Md5Word := BitVec 32
abbrev Md5Block := Fin 16 → Md5Word
structure Md5Registers where
  a : Md5Word
  b : Md5Word
  c : Md5Word
  d : Md5Word
  deriving DecidableEq
inductive Md5Kind where | f | g | h | i deriving DecidableEq
inductive Md5Phase where | abcd | dabc | cdab | bcda deriving DecidableEq
structure Md5Operation where
  kind : Md5Kind
  phase : Md5Phase
  word : Fin 16
  shift : Nat
  addConstant : Nat
  deriving DecidableEq

def md5NextPhase : Md5Phase → Md5Phase
  | .abcd => .dabc | .dabc => .cdab | .cdab => .bcda | .bcda => .abcd

def md5Normalize : Md5Phase → Md5Registers → Md5Registers
  | .abcd, r => r
  | .dabc, r => ⟨r.d,r.a,r.b,r.c⟩
  | .cdab, r => ⟨r.c,r.d,r.a,r.b⟩
  | .bcda, r => ⟨r.b,r.c,r.d,r.a⟩

/-- RFC auxiliary functions, independent of the source operand order. -/
def md5ReferenceFunction : Md5Kind → Md5Word → Md5Word → Md5Word → Md5Word
  | .f, x,y,z => (x &&& y) ||| ((~~~x) &&& z)
  | .g, x,y,z => (x &&& z) ||| (y &&& (~~~z))
  | .h, x,y,z => (x ^^^ y) ^^^ z
  | .i, x,y,z => y ^^^ (x ||| (~~~z))

/-- Literal ordered source branch operations on 32-bit words. -/
def md5SourceFunction : Md5Kind → Md5Word → Md5Word → Md5Word → Md5Word
  | .f, b,c,d => (b &&& c) ||| ((~~~b) &&& d)
  | .g, b,c,d => (d &&& b) ||| ((~~~d) &&& c)
  | .h, b,c,d => (b ^^^ c) ^^^ d
  | .i, b,c,d => c ^^^ (b ||| (~~~d))

theorem md5_source_function (kind : Md5Kind) (b c d : Md5Word) :
    md5SourceFunction kind b c d = md5ReferenceFunction kind b c d := by
  cases kind <;> simp only [md5SourceFunction,md5ReferenceFunction,BitVec.and_comm]

def md5SourceRotate (x : Md5Word) (s : Nat) : Md5Word :=
  (x <<< s) ||| (x >>> (32-s))

theorem md5_source_rotate (x : Md5Word) (s : Nat) (hs : s<32) :
    md5SourceRotate x s = x.rotateLeft s := by
  rw [BitVec.rotateLeft_def,Nat.mod_eq_of_lt hs]
  rfl

theorem md5_word_sum_order (f a k m : Md5Word) :
    ((f+a)+k)+m = ((a+f)+m)+k := by
  apply BitVec.eq_of_toNat_eq
  simp only [BitVec.toNat_add, Nat.mod_add_mod]
  congr 1
  omega

def md5SourceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + md5SourceRotate (((md5SourceFunction op.kind b c d + a) +
    BitVec.ofNat 32 op.addConstant) + message) op.shift

def md5ReferenceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + (((a + md5ReferenceFunction op.kind b c d) + message) +
    BitVec.ofNat 32 op.addConstant).rotateLeft op.shift

theorem md5_source_update (op : Md5Operation) (hs : op.shift<32)
    (a b c d message : Md5Word) :
    md5SourceUpdate op a b c d message = md5ReferenceUpdate op a b c d message := by
  rw [md5SourceUpdate,md5ReferenceUpdate,md5_source_function,md5_word_sum_order,
    md5_source_rotate _ _ hs]

def md5SourceStep (message : Md5Block) (op : Md5Operation) (r : Md5Registers) : Md5Registers :=
  ⟨r.d,md5SourceUpdate op r.a r.b r.c r.d (message op.word),r.b,r.c⟩

def md5ReferenceStep (message : Md5Block) (op : Md5Operation)
    (r : Md5Registers) : Md5Registers :=
  match op.phase with
  | .abcd => ⟨md5ReferenceUpdate op r.a r.b r.c r.d (message op.word),r.b,r.c,r.d⟩
  | .dabc => ⟨r.a,r.b,r.c,md5ReferenceUpdate op r.d r.a r.b r.c (message op.word)⟩
  | .cdab => ⟨r.a,r.b,md5ReferenceUpdate op r.c r.d r.a r.b (message op.word),r.d⟩
  | .bcda => ⟨r.a,md5ReferenceUpdate op r.b r.c r.d r.a (message op.word),r.c,r.d⟩

theorem md5_source_step_phase (message : Md5Block) (op : Md5Operation)
    (hs : op.shift<32) (r : Md5Registers) :
    md5SourceStep message op (md5Normalize op.phase r) =
      md5Normalize (md5NextPhase op.phase) (md5ReferenceStep message op r) := by
  cases hp : op.phase <;>
    simp only [md5SourceStep,md5Normalize,hp,md5NextPhase,md5ReferenceStep,
      md5_source_update op hs]

def md5PhaseCorrect : Md5Phase → List Md5Operation → Prop
  | _, [] => True
  | phase, op::ops => op.phase=phase ∧ op.shift<32 ∧ md5PhaseCorrect (md5NextPhase phase) ops

instance md5PhaseCorrectDecidable (phase : Md5Phase) (ops : List Md5Operation) :
    Decidable (md5PhaseCorrect phase ops) :=
  match ops with
  | [] => isTrue trivial
  | op::rest =>
    haveI := md5PhaseCorrectDecidable (md5NextPhase phase) rest
    inferInstanceAs (Decidable (op.phase=phase ∧ op.shift<32 ∧ md5PhaseCorrect (md5NextPhase phase) rest))

def md5PhaseEnd : Md5Phase → List Md5Operation → Md5Phase
  | phase, [] => phase
  | phase, _::ops => md5PhaseEnd (md5NextPhase phase) ops

def md5SourceRun (message : Md5Block) : List Md5Operation → Md5Registers → Md5Registers
  | [],r => r
  | op::ops,r => md5SourceRun message ops (md5SourceStep message op r)

def md5ReferenceRun (message : Md5Block) : List Md5Operation → Md5Registers → Md5Registers
  | [],r => r
  | op::ops,r => md5ReferenceRun message ops (md5ReferenceStep message op r)

theorem md5_source_run_phase (message : Md5Block) (ops : List Md5Operation)
    (phase : Md5Phase) (h : md5PhaseCorrect phase ops) (r : Md5Registers) :
    md5SourceRun message ops (md5Normalize phase r) =
      md5Normalize (md5PhaseEnd phase ops) (md5ReferenceRun message ops r) := by
  induction ops generalizing phase r with
  | nil => rfl
  | cons op ops ih =>
    obtain ⟨hp,hs,ht⟩ := h
    change md5SourceRun message ops (md5SourceStep message op (md5Normalize phase r)) =
      md5Normalize (md5PhaseEnd (md5NextPhase phase) ops)
        (md5ReferenceRun message ops (md5ReferenceStep message op r))
    rw [←hp,md5_source_step_phase message op hs]
    exact ih (md5NextPhase op.phase) (by simpa only [hp] using ht) _

def md5FeedForward (initial result : Md5Registers) : Md5Registers :=
  ⟨initial.a+result.a,initial.b+result.b,initial.c+result.c,initial.d+result.d⟩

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

/-! Both executions use the following bit padding and serialization. -/

abbrev Md5Byte := BitVec 8

def md5LengthBytes (bits : Nat) : List Md5Byte :=
  List.ofFn (fun i : Fin 8 => BitVec.ofNat 8 ((BitVec.ofNat 64 bits).toNat >>> (8*i.val)))

def md5LittleEndianWord (message : List Md5Byte) (offset : Nat) : Md5Word :=
  BitVec.ofNat 32 ((message.getD offset 0).toNat +
    256*(message.getD (offset+1) 0).toNat +
    65536*(message.getD (offset+2) 0).toNat +
    16777216*(message.getD (offset+3) 0).toNat)

def md5ByteBlocks (message : List Md5Byte) : List Md5Block :=
  List.ofFn (fun chunk : Fin (message.length/64) =>
    fun word : Fin 16 => md5LittleEndianWord message (64*chunk.val+4*word.val))

def md5ZeroBitCount (n : Nat) : Nat := (959-n%512)%512

def md5RFCBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false

def md5WordBytes (word : Md5Word) : List Md5Byte :=
  List.ofFn (fun byte : Fin 4 => BitVec.ofNat 8 (word.toNat >>> (8*byte.val)))

def md5DigestBytes (state : Md5Registers) : List Md5Byte :=
  md5WordBytes state.a ++ md5WordBytes state.b ++ md5WordBytes state.c ++ md5WordBytes state.d

-- Lean shares this list matcher with the hexadecimal serializer below.
def md5NatFromBytes (bytes : List Md5Byte) : Nat :=
  match bytes with
  | [] => 0
  | b::bytes => b.toNat+256*md5NatFromBytes bytes

def md5HexDigit (digit : Fin 16) : Char :=
  ['0','1','2','3','4','5','6','7','8','9','a','b','c','d','e','f'].getD digit.val '0'

def md5HexHigh (byte : Md5Byte) : Fin 16 := ⟨byte.toNat/16,by have h:=byte.isLt;omega⟩

-- Retain the canonical bounds when compiling the word and byte code together.
theorem md5HexLow._proof_1 : 0 < 16 := by decide

theorem md5HexLow._proof_2 (byte : Md5Byte) : byte.toNat % 16 < 16 :=
  Nat.mod_lt byte.toNat md5HexLow._proof_1

def md5HexLow (byte : Md5Byte) : Fin 16 := ⟨byte.toNat % 16, md5HexLow._proof_2 byte⟩

def md5HexBytes : List Md5Byte → List Char
  | [] => []
  | byte::bytes => md5HexDigit (md5HexHigh byte)::md5HexDigit (md5HexLow byte)::md5HexBytes bytes

abbrev ShaByte := BitVec 8

def shaVectorBits {width : Nat} (word : BitVec width) : List Bool :=
  List.ofFn (fun i : Fin width => word.getMsbD i.val)

def shaBitsVector (width : Nat) (bits : List Bool) (offset : Nat) : BitVec width :=
  (BitVec.ofBoolListBE (List.ofFn (fun i : Fin width => bits.getD (offset+i.val) false))).cast (by simp)

def hashByteBits (bytes : List ShaByte) : List Bool := bytes.flatMap shaVectorBits

def hashBitsBytes (bits : List Bool) : List ShaByte :=
  List.ofFn (fun i : Fin (bits.length / 8) => shaBitsVector 8 bits (8 * i.val))

def md5RFCFullBitPadding (message : List Bool) : List Bool :=
  md5RFCBitPadding message ++ hashByteBits (md5LengthBytes message.length)

def md5BitBlocks (bits : List Bool) : List (Fin 16 → Md5Word) :=
  md5ByteBlocks (hashBitsBytes bits)

def md5RFCBitDigest (message : List Bool) : List Char :=
  md5HexBytes (md5DigestBytes (md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding message))))

def md5ModelBitDigest (message : List Bool) : List Char :=
  md5HexBytes (md5DigestBytes (md5PythonBlocks (md5BitBlocks (md5RFCFullBitPadding message))))

/-- The model and RFC MD5 digest agree for every finite bit message. -/
theorem md5_model_all_bits (message : List Bool) :
    md5ModelBitDigest message = md5RFCBitDigest message := by
  let blocks := md5BitBlocks (md5RFCFullBitPadding message)
  exact congrArg (fun state => md5HexBytes (md5DigestBytes state)) (md5_python_all_blocks blocks)

end CryptoQUBO
