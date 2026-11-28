module
public import CryptoQUBO.Basic
public import Init.Data.BitVec.Lemmas
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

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
  simp only [BitVec.toNat_add,Nat.add_mod_mod,Nat.mod_add_mod]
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

end CryptoQUBO
