module
public import CryptoQUBO.Md5SourceProgramBridge
public import Mathlib.Data.Int.Bitwise
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Python's two's-complement integer bits, including negative intermediates. -/
theorem md5_int_word_bit (x : Int) (i : Nat) (hi : i<32) :
    (BitVec.ofInt 32 x).getLsbD i = Int.testBit x i := by
  cases x <;> simp only [Int.ofNat_eq_natCast,BitVec.ofInt_natCast,BitVec.ofInt_negSucc_eq_not_ofNat,
    BitVec.getLsbD_not,BitVec.getLsbD_ofNat,hi,decide_true,Bool.true_and,Int.testBit]

theorem md5_int_word_and (x y : Int) :
    BitVec.ofInt 32 (Int.land x y) = (BitVec.ofInt 32 x) &&& (BitVec.ofInt 32 y) := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [md5_int_word_bit _ _ hi,Int.testBit_land,BitVec.getLsbD_and]

theorem md5_int_word_or (x y : Int) :
    BitVec.ofInt 32 (Int.lor x y) = (BitVec.ofInt 32 x) ||| (BitVec.ofInt 32 y) := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [md5_int_word_bit _ _ hi,Int.testBit_lor,BitVec.getLsbD_or]

theorem md5_int_word_xor (x y : Int) :
    BitVec.ofInt 32 (Int.xor x y) = (BitVec.ofInt 32 x) ^^^ (BitVec.ofInt 32 y) := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [md5_int_word_bit _ _ hi,Int.testBit_lxor,BitVec.getLsbD_xor]

theorem md5_int_word_not (x : Int) :
    BitVec.ofInt 32 (Int.lnot x) = ~~~(BitVec.ofInt 32 x) := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [md5_int_word_bit _ _ hi,Int.testBit_lnot,BitVec.getLsbD_not,
    hi,decide_true,Bool.true_and]

def md5PythonIntFunction : Md5Kind → Int → Int → Int → Int
  | .f,b,c,d => Int.lor (Int.land b c) (Int.land (Int.lnot b) d)
  | .g,b,c,d => Int.lor (Int.land d b) (Int.land (Int.lnot d) c)
  | .h,b,c,d => Int.xor (Int.xor b c) d
  | .i,b,c,d => Int.xor c (Int.lor b (Int.lnot d))

theorem md5_python_int_function (kind : Md5Kind) (b c d : Int) :
    BitVec.ofInt 32 (md5PythonIntFunction kind b c d) =
      md5SourceFunction kind (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  cases kind <;> simp only [md5PythonIntFunction,md5SourceFunction,
    md5_int_word_and,md5_int_word_or,md5_int_word_xor,md5_int_word_not]

def md5PythonMask (x : Int) : Int := Int.land x (Int.ofNat (2^32-1))

theorem md5_python_mask_nonnegative (x : Int) : 0≤md5PythonMask x := by
  cases x <;> simp [md5PythonMask,Int.land]

theorem md5_python_mask_bound (x : Int) : md5PythonMask x<2^32 := by
  cases x with
  | ofNat n =>
    simp only [md5PythonMask,Int.land,Int.ofNat_eq_natCast]
    exact_mod_cast Nat.and_lt_two_pow n (by omega : 2^32-1<2^32)
  | negSucc n =>
    simp only [md5PythonMask,Int.land,Int.ofNat_eq_natCast]
    have h : Nat.ldiff (2^32-1) n≤2^32-1 := by
      apply Nat.le_of_testBit
      intro i hi
      simp only [Nat.testBit_ldiff,Bool.and_eq_true] at hi
      exact hi.1
    omega

theorem md5_python_mask_word (x : Int) :
    BitVec.ofInt 32 (md5PythonMask x)=BitVec.ofInt 32 x := by
  rw [md5PythonMask,md5_int_word_and]
  have h : BitVec.ofInt 32 (Int.ofNat (2^32-1)) = BitVec.allOnes 32 := by decide +kernel
  rw [h,BitVec.and_allOnes]

theorem md5_python_mask_exact (x : Int) :
    md5PythonMask x = ((BitVec.ofInt 32 x).toNat : Int) := by
  have hn := md5_python_mask_nonnegative x
  have hb := md5_python_mask_bound x
  have hb' : md5PythonMask x<((2^32 : Nat) : Int) := by simpa using hb
  rw [←md5_python_mask_word x]
  simp only [BitVec.toNat_ofInt,Int.emod_eq_of_lt hn hb']
  exact (Int.toNat_of_nonneg hn).symm

/-- The source leftrotate receives the already masked nonnegative F value. -/
def md5PythonNatRotate (x s : Nat) : Nat :=
  ((x <<< s) ||| (x >>> (32-s))) &&& (2^32-1)

theorem md5_python_nat_rotate (x : Md5Word) (s : Nat) :
    BitVec.ofNat 32 (md5PythonNatRotate x.toNat s)=md5SourceRotate x s := by
  apply BitVec.eq_of_toNat_eq
  simp only [md5PythonNatRotate,Nat.and_two_pow_sub_one_eq_mod,BitVec.toNat_ofNat,
    Nat.mod_mod,md5SourceRotate,BitVec.toNat_or,BitVec.toNat_shiftLeft,BitVec.toNat_ushiftRight]
  rw [Nat.or_mod_two_pow,Nat.mod_eq_of_lt (Nat.lt_of_le_of_lt (Nat.shiftRight_le _ _) x.isLt)]

def md5PythonIntRotate (x : Int) (s : Nat) : Int :=
  md5PythonMask (Int.lor (x <<< s) (x >>> (32-s)))

theorem md5_python_int_rotate_nonnegative (x s : Nat) :
    md5PythonIntRotate (x : Int) s = (md5PythonNatRotate x s : Int) := by
  rfl

def md5PythonIntUpdate (op : Md5Operation) (a b c d message : Int) : Int :=
  md5PythonMask (b + md5PythonIntRotate
    (md5PythonMask (((md5PythonIntFunction op.kind b c d+a)+(op.addConstant : Int))+message))
    op.shift)

theorem md5_python_int_update (op : Md5Operation) (a b c d message : Int) :
    BitVec.ofInt 32 (md5PythonIntUpdate op a b c d message)=
      md5SourceUpdate op (BitVec.ofInt 32 a) (BitVec.ofInt 32 b)
        (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) (BitVec.ofInt 32 message) := by
  unfold md5PythonIntUpdate md5SourceUpdate
  rw [md5_python_mask_word,BitVec.ofInt_add,md5_python_mask_exact,
    md5_python_int_rotate_nonnegative,BitVec.ofInt_natCast]
  simp only [md5_python_nat_rotate,BitVec.ofInt_add,
    md5_python_int_function,BitVec.ofInt_natCast]

structure Md5IntRegisters where
  a : Int
  b : Int
  c : Int
  d : Int

def md5IntRegistersWords (r : Md5IntRegisters) : Md5Registers :=
  ⟨BitVec.ofInt 32 r.a,BitVec.ofInt 32 r.b,BitVec.ofInt 32 r.c,BitVec.ofInt 32 r.d⟩

def md5PythonIntStep (message : Fin 16 → Int) (op : Md5Operation) (r : Md5IntRegisters) : Md5IntRegisters :=
  ⟨r.d,md5PythonIntUpdate op r.a r.b r.c r.d (message op.word),r.b,r.c⟩

theorem md5_python_int_step (message : Fin 16 → Int) (op : Md5Operation) (r : Md5IntRegisters) :
    md5IntRegistersWords (md5PythonIntStep message op r) =
      md5SourceStep (fun i => BitVec.ofInt 32 (message i)) op (md5IntRegistersWords r) := by
  simp only [md5IntRegistersWords,md5PythonIntStep,md5SourceStep,md5_python_int_update]

def md5PythonIntRun (message : Fin 16 → Int) : List Md5Operation → Md5IntRegisters → Md5IntRegisters
  | [],r => r
  | op::ops,r => md5PythonIntRun message ops (md5PythonIntStep message op r)

theorem md5_python_int_run (message : Fin 16 → Int) (ops : List Md5Operation) (r : Md5IntRegisters) :
    md5IntRegistersWords (md5PythonIntRun message ops r) =
      md5SourceRun (fun i => BitVec.ofInt 32 (message i)) ops (md5IntRegistersWords r) := by
  induction ops generalizing r with
  | nil => rfl
  | cons op ops ih =>
    simp only [md5PythonIntRun,md5SourceRun,ih,md5_python_int_step]

theorem md5_python_int_all_rounds (message : Fin 16 → Int) (r : Md5IntRegisters) :
    md5IntRegistersWords (md5PythonIntRun message md5PythonProgram r) =
      md5ReferenceRun (fun i => BitVec.ofInt 32 (message i)) md5RFCProgram (md5IntRegistersWords r) := by
  rw [md5_python_int_run,md5_python_all_rounds]

def md5PythonIntFeedForward (initial result : Md5IntRegisters) : Md5IntRegisters :=
  ⟨md5PythonMask (initial.a+result.a),md5PythonMask (initial.b+result.b),
    md5PythonMask (initial.c+result.c),md5PythonMask (initial.d+result.d)⟩

theorem md5_python_int_feedforward (initial result : Md5IntRegisters) :
    md5IntRegistersWords (md5PythonIntFeedForward initial result)=
      md5FeedForward (md5IntRegistersWords initial) (md5IntRegistersWords result) := by
  simp only [md5IntRegistersWords,md5PythonIntFeedForward,md5FeedForward,
    md5_python_mask_word,BitVec.ofInt_add]

def md5PythonIntCompress (initial : Md5IntRegisters) (message : Fin 16 → Int) : Md5IntRegisters :=
  md5PythonIntFeedForward initial (md5PythonIntRun message md5PythonProgram initial)

theorem md5_python_int_compress (initial : Md5IntRegisters) (message : Fin 16 → Int) :
    md5IntRegistersWords (md5PythonIntCompress initial message)=
      md5PythonCompress (md5IntRegistersWords initial) (fun i => BitVec.ofInt 32 (message i)) := by
  simp only [md5PythonIntCompress,md5_python_int_feedforward,md5_python_int_run,md5PythonCompress]

theorem md5_python_int_blocks_fold (blocks : List (Fin 16 → Int)) (initial : Md5IntRegisters) :
    md5IntRegistersWords (blocks.foldl md5PythonIntCompress initial)=
      (blocks.map (fun block i => BitVec.ofInt 32 (block i))).foldl
        md5PythonCompress (md5IntRegistersWords initial) := by
  induction blocks generalizing initial with
  | nil => rfl
  | cons block blocks ih =>
    simp only [List.foldl,List.map_cons,ih,md5_python_int_compress]

def md5PythonIntInitial : Md5IntRegisters := ⟨1732584193,4023233417,2562383102,271733878⟩

theorem md5_python_int_initial : md5IntRegistersWords md5PythonIntInitial=md5PythonInitial := by
  decide +kernel

theorem md5_python_int_all_blocks (blocks : List (Fin 16 → Int)) :
    md5IntRegistersWords (blocks.foldl md5PythonIntCompress md5PythonIntInitial)=
      md5RFCBlocks (blocks.map (fun block i => BitVec.ofInt 32 (block i))) := by
  rw [md5_python_int_blocks_fold,md5_python_int_initial,←md5PythonBlocks,md5_python_all_blocks]

def md5IntRegistersInRange (r : Md5IntRegisters) : Prop :=
  (0≤r.a ∧ r.a<2^32) ∧ (0≤r.b ∧ r.b<2^32) ∧
    (0≤r.c ∧ r.c<2^32) ∧ (0≤r.d ∧ r.d<2^32)

theorem md5_python_int_step_range (message : Fin 16 → Int) (op : Md5Operation)
    (r : Md5IntRegisters) (h : md5IntRegistersInRange r) :
    md5IntRegistersInRange (md5PythonIntStep message op r) := by
  obtain ⟨ha,hb,hc,hd⟩ := h
  exact ⟨hd,⟨md5_python_mask_nonnegative _,md5_python_mask_bound _⟩,hb,hc⟩

theorem md5_python_int_run_range (message : Fin 16 → Int) (ops : List Md5Operation)
    (r : Md5IntRegisters) (h : md5IntRegistersInRange r) :
    md5IntRegistersInRange (md5PythonIntRun message ops r) := by
  induction ops generalizing r with
  | nil => exact h
  | cons op ops ih => exact ih _ (md5_python_int_step_range message op r h)

theorem md5_python_int_compress_range (r : Md5IntRegisters) (message : Fin 16 → Int) :
    md5IntRegistersInRange (md5PythonIntCompress r message) := by
  exact ⟨⟨md5_python_mask_nonnegative _,md5_python_mask_bound _⟩,
    ⟨md5_python_mask_nonnegative _,md5_python_mask_bound _⟩,
    ⟨md5_python_mask_nonnegative _,md5_python_mask_bound _⟩,
    ⟨md5_python_mask_nonnegative _,md5_python_mask_bound _⟩⟩

end CryptoQUBO
