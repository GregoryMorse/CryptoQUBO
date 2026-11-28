module
public import Std
public import Init.Data.BitVec.Lemmas
public import Mathlib.Data.Int.Bitwise

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-! The SHA-1 and SHA-256 mathematical executions use the same finite
message blocks and big-endian length field. Both digest equalities include
non-byte-aligned messages and the out-of-domain result at length 2^64. -/

/-! Word arithmetic and hexadecimal serialization. -/

abbrev Md5Word := BitVec 32

def md5SourceRotate (x : Md5Word) (s : Nat) : Md5Word :=
  (x <<< s) ||| (x >>> (32-s))

theorem md5_source_rotate (x : Md5Word) (s : Nat) (hs : s<32) :
    md5SourceRotate x s = x.rotateLeft s := by
  rw [BitVec.rotateLeft_def,Nat.mod_eq_of_lt hs]
  rfl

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

def md5PythonMask (x : Int) : Int := Int.land x (Int.ofNat (2^32-1))

theorem md5_python_mask_word (x : Int) :
    BitVec.ofInt 32 (md5PythonMask x)=BitVec.ofInt 32 x := by
  rw [md5PythonMask,md5_int_word_and]
  have h : BitVec.ofInt 32 (Int.ofNat (2^32-1)) = BitVec.allOnes 32 := by decide +kernel
  rw [h,BitVec.and_allOnes]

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

abbrev Md5Byte := BitVec 8

def md5ZeroBitCount (n : Nat) : Nat := (959-n%512)%512

def md5WordBytes (word : Md5Word) : List Md5Byte :=
  List.ofFn (fun byte : Fin 4 => BitVec.ofNat 8 (word.toNat >>> (8*byte.val)))

def md5NatFromBytes (bytes : List Md5Byte) : Nat :=
  match bytes with
  | [] => 0
  | b::bytes => b.toNat+256*md5NatFromBytes bytes

def md5HexDigit (digit : Fin 16) : Char :=
  ['0','1','2','3','4','5','6','7','8','9','a','b','c','d','e','f'].getD digit.val '0'

def md5HexHigh (byte : Md5Byte) : Fin 16 := ⟨byte.toNat/16,by have h:=byte.isLt;omega⟩

-- Use the same proof names as the canonical hexadecimal codec.
set_option linter.auxLemma false in
theorem md5HexLow._proof_1 : 0 < 16 := by decide

set_option linter.auxLemma false in
theorem md5HexLow._proof_2 (byte : Md5Byte) : byte.toNat % 16 < 16 :=
  Nat.mod_lt byte.toNat md5HexLow._proof_1

set_option linter.auxLemma false in
def md5HexLow (byte : Md5Byte) : Fin 16 := ⟨byte.toNat % 16, md5HexLow._proof_2 byte⟩

def md5HexBytes : List Md5Byte → List Char
  | [] => []
  | byte::bytes => md5HexDigit (md5HexHigh byte)::md5HexDigit (md5HexLow byte)::md5HexBytes bytes

/-! Schedules, round functions, constants and compression. -/

abbrev ShaWord := BitVec 32

abbrev ShaBlock := Fin 16 → ShaWord

def shaSourceRightRotate (x : ShaWord) (s : Nat) : ShaWord :=
  (x >>> s) ||| (x <<< (32-s))

theorem sha_source_right_rotate (x : ShaWord) (s : Nat) (hs : s<32) :
    shaSourceRightRotate x s=x.rotateRight s := by
  rw [BitVec.rotateRight_def,Nat.mod_eq_of_lt hs]
  rfl

def shaSourceChoice (b c d : ShaWord) : ShaWord := (b &&& c) ||| ((~~~b) &&& d)

def shaFipsChoice (b c d : ShaWord) : ShaWord := (b &&& c) ^^^ ((~~~b) &&& d)

def shaSourceMajority (b c d : ShaWord) : ShaWord := ((b &&& c) ||| (b &&& d)) ||| (c &&& d)

def shaFipsMajority (b c d : ShaWord) : ShaWord := ((b &&& c) ^^^ (b &&& d)) ^^^ (c &&& d)

theorem sha_source_choice (b c d : ShaWord) : shaSourceChoice b c d=shaFipsChoice b c d := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [shaSourceChoice,shaFipsChoice,BitVec.getLsbD_and,BitVec.getLsbD_or,
    BitVec.getLsbD_xor,BitVec.getLsbD_not,hi,decide_true,Bool.true_and]
  cases b.getLsbD i <;> cases c.getLsbD i <;> cases d.getLsbD i <;> rfl

theorem sha_source_majority (b c d : ShaWord) : shaSourceMajority b c d=shaFipsMajority b c d := by
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  simp only [shaSourceMajority,shaFipsMajority,BitVec.getLsbD_and,BitVec.getLsbD_or,BitVec.getLsbD_xor]
  cases b.getLsbD i <;> cases c.getLsbD i <;> cases d.getLsbD i <;> rfl

def sha256SourceSmall0 (x : ShaWord) : ShaWord :=
  (shaSourceRightRotate x 7 ^^^ shaSourceRightRotate x 18) ^^^ (x >>> 3)

def sha256FipsSmall0 (x : ShaWord) : ShaWord := (x.rotateRight 7 ^^^ x.rotateRight 18) ^^^ (x >>> 3)

def sha256SourceSmall1 (x : ShaWord) : ShaWord :=
  (shaSourceRightRotate x 17 ^^^ shaSourceRightRotate x 19) ^^^ (x >>> 10)

def sha256FipsSmall1 (x : ShaWord) : ShaWord := (x.rotateRight 17 ^^^ x.rotateRight 19) ^^^ (x >>> 10)

def sha256SourceBig0 (x : ShaWord) : ShaWord :=
  (shaSourceRightRotate x 2 ^^^ shaSourceRightRotate x 13) ^^^ shaSourceRightRotate x 22

def sha256FipsBig0 (x : ShaWord) : ShaWord := (x.rotateRight 2 ^^^ x.rotateRight 13) ^^^ x.rotateRight 22

def sha256SourceBig1 (x : ShaWord) : ShaWord :=
  (shaSourceRightRotate x 6 ^^^ shaSourceRightRotate x 11) ^^^ shaSourceRightRotate x 25

def sha256FipsBig1 (x : ShaWord) : ShaWord := (x.rotateRight 6 ^^^ x.rotateRight 11) ^^^ x.rotateRight 25

theorem sha256_small0 (x : ShaWord) : sha256SourceSmall0 x=sha256FipsSmall0 x := by
  simp only [sha256SourceSmall0,sha256FipsSmall0,sha_source_right_rotate _ _ (by decide : 7<32),sha_source_right_rotate _ _ (by decide : 18<32)]

theorem sha256_small1 (x : ShaWord) : sha256SourceSmall1 x=sha256FipsSmall1 x := by
  simp only [sha256SourceSmall1,sha256FipsSmall1,sha_source_right_rotate _ _ (by decide : 17<32),sha_source_right_rotate _ _ (by decide : 19<32)]

theorem sha256_big0 (x : ShaWord) : sha256SourceBig0 x=sha256FipsBig0 x := by
  simp only [sha256SourceBig0,sha256FipsBig0,sha_source_right_rotate _ _ (by decide : 2<32),sha_source_right_rotate _ _ (by decide : 13<32),sha_source_right_rotate _ _ (by decide : 22<32)]

theorem sha256_big1 (x : ShaWord) : sha256SourceBig1 x=sha256FipsBig1 x := by
  simp only [sha256SourceBig1,sha256FipsBig1,sha_source_right_rotate _ _ (by decide : 6<32),sha_source_right_rotate _ _ (by decide : 11<32),sha_source_right_rotate _ _ (by decide : 25<32)]

def sha1SourceNext (words : List ShaWord) : ShaWord :=
  md5SourceRotate (((words.getD (words.length-3) 0 ^^^ words.getD (words.length-8) 0) ^^^
    words.getD (words.length-14) 0) ^^^ words.getD (words.length-16) 0) 1

def sha1FipsNext (words : List ShaWord) : ShaWord :=
  (((words.getD (words.length-3) 0 ^^^ words.getD (words.length-8) 0) ^^^
    words.getD (words.length-14) 0) ^^^ words.getD (words.length-16) 0).rotateLeft 1

def sha256SourceNext (words : List ShaWord) : ShaWord :=
  ((words.getD (words.length-16) 0 + sha256SourceSmall0 (words.getD (words.length-15) 0))+
    words.getD (words.length-7) 0)+sha256SourceSmall1 (words.getD (words.length-2) 0)

def sha256FipsNext (words : List ShaWord) : ShaWord :=
  ((sha256FipsSmall1 (words.getD (words.length-2) 0)+words.getD (words.length-7) 0)+
    sha256FipsSmall0 (words.getD (words.length-15) 0))+words.getD (words.length-16) 0

theorem sha1_schedule_next (words : List ShaWord) : sha1SourceNext words=sha1FipsNext words := by
  exact md5_source_rotate _ _ (by decide)

theorem sha256_schedule_next (words : List ShaWord) : sha256SourceNext words=sha256FipsNext words := by
  unfold sha256SourceNext sha256FipsNext
  rw [sha256_small0,sha256_small1]
  apply BitVec.eq_of_toNat_eq
  simp only [BitVec.toNat_add,Nat.mod_add_mod]
  congr 1
  omega

def shaScheduleExtend (next : List ShaWord → ShaWord) : Nat → List ShaWord → List ShaWord
  | 0,words => words
  | n+1,words => shaScheduleExtend next n (words++[next words])

theorem sha_schedule_extend_congr (source standard : List ShaWord → ShaWord)
    (h : ∀ words,source words=standard words) (rounds : Nat) (words : List ShaWord) :
    shaScheduleExtend source rounds words=shaScheduleExtend standard rounds words := by
  induction rounds generalizing words with
  | zero => rfl
  | succ rounds ih => simp only [shaScheduleExtend,h,ih]

def sha1SourceSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha1SourceNext 64 (List.ofFn block)

def sha1FipsSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha1FipsNext 64 (List.ofFn block)

def sha256SourceSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha256SourceNext 48 (List.ofFn block)

def sha256FipsSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha256FipsNext 48 (List.ofFn block)

theorem sha1_all_schedule (block : ShaBlock) : sha1SourceSchedule block=sha1FipsSchedule block := by
  exact sha_schedule_extend_congr _ _ sha1_schedule_next _ _

theorem sha256_all_schedule (block : ShaBlock) : sha256SourceSchedule block=sha256FipsSchedule block := by
  exact sha_schedule_extend_congr _ _ sha256_schedule_next _ _

structure Sha1Registers where
  a : ShaWord
  b : ShaWord
  c : ShaWord
  d : ShaWord
  e : ShaWord

structure Sha256Registers where
  a : ShaWord
  b : ShaWord
  c : ShaWord
  d : ShaWord
  e : ShaWord
  f : ShaWord
  g : ShaWord
  h : ShaWord

def sha1SourceFunction (round : Nat) (b c d : ShaWord) : ShaWord :=
  if round≤19 then shaSourceChoice b c d else if round≤39 then (b ^^^ c) ^^^ d
  else if round≤59 then shaSourceMajority b c d else (b ^^^ c) ^^^ d

def sha1FipsFunction (round : Nat) (b c d : ShaWord) : ShaWord :=
  if round≤19 then shaFipsChoice b c d else if round≤39 then (b ^^^ c) ^^^ d
  else if round≤59 then shaFipsMajority b c d else (b ^^^ c) ^^^ d

theorem sha1_round_function (round : Nat) (b c d : ShaWord) :
    sha1SourceFunction round b c d=sha1FipsFunction round b c d := by
  simp only [sha1SourceFunction,sha1FipsFunction,sha_source_choice,sha_source_majority]

def sha1SourceStep (round : Nat) (key message : ShaWord) (r : Sha1Registers) : Sha1Registers :=
  ⟨(((md5SourceRotate r.a 5+sha1SourceFunction round r.b r.c r.d)+r.e)+key)+message,
    r.a,md5SourceRotate r.b 30,r.c,r.d⟩

def sha1FipsStep (round : Nat) (key message : ShaWord) (r : Sha1Registers) : Sha1Registers :=
  ⟨(((r.a.rotateLeft 5+sha1FipsFunction round r.b r.c r.d)+r.e)+key)+message,
    r.a,r.b.rotateLeft 30,r.c,r.d⟩

theorem sha1_round_step (round : Nat) (key message : ShaWord) (r : Sha1Registers) :
    sha1SourceStep round key message r=sha1FipsStep round key message r := by
  simp only [sha1SourceStep,sha1FipsStep,sha1_round_function,
    md5_source_rotate _ _ (by decide : 5<32),md5_source_rotate _ _ (by decide : 30<32)]

def sha256SourceT1 (key message : ShaWord) (r : Sha256Registers) : ShaWord :=
  (((r.h+sha256SourceBig1 r.e)+shaFipsChoice r.e r.f r.g)+key)+message

def sha256FipsT1 (key message : ShaWord) (r : Sha256Registers) : ShaWord :=
  (((r.h+sha256FipsBig1 r.e)+shaFipsChoice r.e r.f r.g)+key)+message

def sha256SourceStep (key message : ShaWord) (r : Sha256Registers) : Sha256Registers :=
  let t1 := sha256SourceT1 key message r
  let t2 := sha256SourceBig0 r.a+shaFipsMajority r.a r.b r.c
  ⟨t1+t2,r.a,r.b,r.c,r.d+t1,r.e,r.f,r.g⟩

def sha256FipsStep (key message : ShaWord) (r : Sha256Registers) : Sha256Registers :=
  let t1 := sha256FipsT1 key message r
  let t2 := sha256FipsBig0 r.a+shaFipsMajority r.a r.b r.c
  ⟨t1+t2,r.a,r.b,r.c,r.d+t1,r.e,r.f,r.g⟩

theorem sha256_round_step (key message : ShaWord) (r : Sha256Registers) :
    sha256SourceStep key message r=sha256FipsStep key message r := by
  simp only [sha256SourceStep,sha256FipsStep,sha256SourceT1,sha256FipsT1,sha256_big0,sha256_big1]

def sha1Run (step : Nat → ShaWord → ShaWord → Sha1Registers → Sha1Registers)
    (keys words : List ShaWord) : Nat → Nat → Sha1Registers → Sha1Registers
  | 0,_,r => r
  | n+1,index,r => sha1Run step keys words n (index+1) (step index (keys.getD index 0) (words.getD index 0) r)

def sha256Run (step : ShaWord → ShaWord → Sha256Registers → Sha256Registers)
    (keys words : List ShaWord) : Nat → Nat → Sha256Registers → Sha256Registers
  | 0,_,r => r
  | n+1,index,r => sha256Run step keys words n (index+1) (step (keys.getD index 0) (words.getD index 0) r)

theorem sha1_all_rounds (keys words : List ShaWord) (count index : Nat) (r : Sha1Registers) :
    sha1Run sha1SourceStep keys words count index r=sha1Run sha1FipsStep keys words count index r := by
  induction count generalizing index r with
  | zero => rfl
  | succ count ih => simp only [sha1Run,sha1_round_step,ih]

theorem sha256_all_rounds (keys words : List ShaWord) (count index : Nat) (r : Sha256Registers) :
    sha256Run sha256SourceStep keys words count index r=sha256Run sha256FipsStep keys words count index r := by
  induction count generalizing index r with
  | zero => rfl
  | succ count ih => simp only [sha256Run,sha256_round_step,ih]

def sha1PythonKeys : List ShaWord :=
  [BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782]

def sha1PythonInitial : Sha1Registers :=
  ⟨BitVec.ofNat 32 1732584193, BitVec.ofNat 32 4023233417, BitVec.ofNat 32 2562383102, BitVec.ofNat 32 271733878, BitVec.ofNat 32 3285377520⟩

def sha256PythonKeys : List ShaWord :=
  [BitVec.ofNat 32 1116352408, BitVec.ofNat 32 1899447441, BitVec.ofNat 32 3049323471, BitVec.ofNat 32 3921009573, BitVec.ofNat 32 961987163, BitVec.ofNat 32 1508970993, BitVec.ofNat 32 2453635748, BitVec.ofNat 32 2870763221, BitVec.ofNat 32 3624381080, BitVec.ofNat 32 310598401, BitVec.ofNat 32 607225278, BitVec.ofNat 32 1426881987, BitVec.ofNat 32 1925078388, BitVec.ofNat 32 2162078206, BitVec.ofNat 32 2614888103, BitVec.ofNat 32 3248222580, BitVec.ofNat 32 3835390401, BitVec.ofNat 32 4022224774, BitVec.ofNat 32 264347078, BitVec.ofNat 32 604807628, BitVec.ofNat 32 770255983, BitVec.ofNat 32 1249150122, BitVec.ofNat 32 1555081692, BitVec.ofNat 32 1996064986, BitVec.ofNat 32 2554220882, BitVec.ofNat 32 2821834349, BitVec.ofNat 32 2952996808, BitVec.ofNat 32 3210313671, BitVec.ofNat 32 3336571891, BitVec.ofNat 32 3584528711, BitVec.ofNat 32 113926993, BitVec.ofNat 32 338241895, BitVec.ofNat 32 666307205, BitVec.ofNat 32 773529912, BitVec.ofNat 32 1294757372, BitVec.ofNat 32 1396182291, BitVec.ofNat 32 1695183700, BitVec.ofNat 32 1986661051, BitVec.ofNat 32 2177026350, BitVec.ofNat 32 2456956037, BitVec.ofNat 32 2730485921, BitVec.ofNat 32 2820302411, BitVec.ofNat 32 3259730800, BitVec.ofNat 32 3345764771, BitVec.ofNat 32 3516065817, BitVec.ofNat 32 3600352804, BitVec.ofNat 32 4094571909, BitVec.ofNat 32 275423344, BitVec.ofNat 32 430227734, BitVec.ofNat 32 506948616, BitVec.ofNat 32 659060556, BitVec.ofNat 32 883997877, BitVec.ofNat 32 958139571, BitVec.ofNat 32 1322822218, BitVec.ofNat 32 1537002063, BitVec.ofNat 32 1747873779, BitVec.ofNat 32 1955562222, BitVec.ofNat 32 2024104815, BitVec.ofNat 32 2227730452, BitVec.ofNat 32 2361852424, BitVec.ofNat 32 2428436474, BitVec.ofNat 32 2756734187, BitVec.ofNat 32 3204031479, BitVec.ofNat 32 3329325298]

def sha256PythonInitial : Sha256Registers :=
  ⟨BitVec.ofNat 32 1779033703, BitVec.ofNat 32 3144134277, BitVec.ofNat 32 1013904242, BitVec.ofNat 32 2773480762, BitVec.ofNat 32 1359893119, BitVec.ofNat 32 2600822924, BitVec.ofNat 32 528734635, BitVec.ofNat 32 1541459225⟩

def sha1FipsKeys : List ShaWord :=
  [BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1518500249, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 1859775393, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 2400959708, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782, BitVec.ofNat 32 3395469782]

def sha1FipsInitial : Sha1Registers :=
  ⟨BitVec.ofNat 32 1732584193, BitVec.ofNat 32 4023233417, BitVec.ofNat 32 2562383102, BitVec.ofNat 32 271733878, BitVec.ofNat 32 3285377520⟩

def sha256FipsKeys : List ShaWord :=
  [BitVec.ofNat 32 1116352408, BitVec.ofNat 32 1899447441, BitVec.ofNat 32 3049323471, BitVec.ofNat 32 3921009573, BitVec.ofNat 32 961987163, BitVec.ofNat 32 1508970993, BitVec.ofNat 32 2453635748, BitVec.ofNat 32 2870763221, BitVec.ofNat 32 3624381080, BitVec.ofNat 32 310598401, BitVec.ofNat 32 607225278, BitVec.ofNat 32 1426881987, BitVec.ofNat 32 1925078388, BitVec.ofNat 32 2162078206, BitVec.ofNat 32 2614888103, BitVec.ofNat 32 3248222580, BitVec.ofNat 32 3835390401, BitVec.ofNat 32 4022224774, BitVec.ofNat 32 264347078, BitVec.ofNat 32 604807628, BitVec.ofNat 32 770255983, BitVec.ofNat 32 1249150122, BitVec.ofNat 32 1555081692, BitVec.ofNat 32 1996064986, BitVec.ofNat 32 2554220882, BitVec.ofNat 32 2821834349, BitVec.ofNat 32 2952996808, BitVec.ofNat 32 3210313671, BitVec.ofNat 32 3336571891, BitVec.ofNat 32 3584528711, BitVec.ofNat 32 113926993, BitVec.ofNat 32 338241895, BitVec.ofNat 32 666307205, BitVec.ofNat 32 773529912, BitVec.ofNat 32 1294757372, BitVec.ofNat 32 1396182291, BitVec.ofNat 32 1695183700, BitVec.ofNat 32 1986661051, BitVec.ofNat 32 2177026350, BitVec.ofNat 32 2456956037, BitVec.ofNat 32 2730485921, BitVec.ofNat 32 2820302411, BitVec.ofNat 32 3259730800, BitVec.ofNat 32 3345764771, BitVec.ofNat 32 3516065817, BitVec.ofNat 32 3600352804, BitVec.ofNat 32 4094571909, BitVec.ofNat 32 275423344, BitVec.ofNat 32 430227734, BitVec.ofNat 32 506948616, BitVec.ofNat 32 659060556, BitVec.ofNat 32 883997877, BitVec.ofNat 32 958139571, BitVec.ofNat 32 1322822218, BitVec.ofNat 32 1537002063, BitVec.ofNat 32 1747873779, BitVec.ofNat 32 1955562222, BitVec.ofNat 32 2024104815, BitVec.ofNat 32 2227730452, BitVec.ofNat 32 2361852424, BitVec.ofNat 32 2428436474, BitVec.ofNat 32 2756734187, BitVec.ofNat 32 3204031479, BitVec.ofNat 32 3329325298]

def sha256FipsInitial : Sha256Registers :=
  ⟨BitVec.ofNat 32 1779033703, BitVec.ofNat 32 3144134277, BitVec.ofNat 32 1013904242, BitVec.ofNat 32 2773480762, BitVec.ofNat 32 1359893119, BitVec.ofNat 32 2600822924, BitVec.ofNat 32 528734635, BitVec.ofNat 32 1541459225⟩

theorem sha1_python_keys_fips : sha1PythonKeys=sha1FipsKeys := by decide +kernel

theorem sha1_python_initial_fips : sha1PythonInitial=sha1FipsInitial := by rfl

theorem sha256_python_keys_fips : sha256PythonKeys=sha256FipsKeys := by decide +kernel

theorem sha256_python_initial_fips : sha256PythonInitial=sha256FipsInitial := by rfl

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

def sha1FipsCompress (initial : Sha1Registers) (block : ShaBlock) : Sha1Registers :=
  sha1FipsFeedForward initial (sha1Run sha1FipsStep sha1FipsKeys (sha1FipsSchedule block) 80 0 initial)

def sha256FipsCompress (initial : Sha256Registers) (block : ShaBlock) : Sha256Registers :=
  sha256FipsFeedForward initial (sha256Run sha256FipsStep sha256FipsKeys (sha256FipsSchedule block) 64 0 initial)

def sha1FipsBlocks (blocks : List ShaBlock) : Sha1Registers := blocks.foldl sha1FipsCompress sha1FipsInitial

def sha256FipsBlocks (blocks : List ShaBlock) : Sha256Registers := blocks.foldl sha256FipsCompress sha256FipsInitial

def shaPythonNatRightRotate (x s : Nat) : Nat :=
  ((x >>> s) ||| (x <<< (32-s))) &&& (2^32-1)

theorem sha_python_nat_right_rotate (x : ShaWord) (s : Nat) :
    BitVec.ofNat 32 (shaPythonNatRightRotate x.toNat s)=shaSourceRightRotate x s := by
  apply BitVec.eq_of_toNat_eq
  simp only [shaPythonNatRightRotate,Nat.and_two_pow_sub_one_eq_mod,BitVec.toNat_ofNat,
    Nat.mod_mod,shaSourceRightRotate,BitVec.toNat_or,BitVec.toNat_shiftLeft,BitVec.toNat_ushiftRight]
  rw [Nat.or_mod_two_pow,Nat.mod_eq_of_lt (Nat.lt_of_le_of_lt (Nat.shiftRight_le _ _) x.isLt)]

def shaPythonIntRightRotate (x : Int) (s : Nat) : Int :=
  md5PythonMask (Int.lor (x >>> s) (x <<< (32-s)))

theorem sha_python_int_right_rotate_nonnegative (x s : Nat) :
    shaPythonIntRightRotate (x : Int) s=(shaPythonNatRightRotate x s : Int) := by rfl

theorem sha_python_word_right_rotate (x : ShaWord) (s : Nat) :
    BitVec.ofInt 32 (shaPythonIntRightRotate (x.toNat : Int) s)=shaSourceRightRotate x s := by
  rw [sha_python_int_right_rotate_nonnegative,BitVec.ofInt_natCast,sha_python_nat_right_rotate]

theorem sha_python_word_left_rotate (x : ShaWord) (s : Nat) :
    BitVec.ofInt 32 (md5PythonIntRotate (x.toNat : Int) s)=md5SourceRotate x s := by
  rw [md5_python_int_rotate_nonnegative,BitVec.ofInt_natCast,md5_python_nat_rotate]

def shaPythonIntChoice (b c d : Int) : Int := Int.lor (Int.land b c) (Int.land (Int.lnot b) d)

def shaPythonIntMajority (b c d : Int) : Int := Int.lor (Int.lor (Int.land b c) (Int.land b d)) (Int.land c d)

def shaPythonIntXorChoice (b c d : Int) : Int := Int.xor (Int.land b c) (Int.land (Int.lnot b) d)

def shaPythonIntXorMajority (b c d : Int) : Int := Int.xor (Int.xor (Int.land b c) (Int.land b d)) (Int.land c d)

theorem sha_python_int_choice (b c d : Int) : BitVec.ofInt 32 (shaPythonIntChoice b c d)=
    shaSourceChoice (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  simp only [shaPythonIntChoice,shaSourceChoice,md5_int_word_or,md5_int_word_and,md5_int_word_not]

theorem sha_python_int_majority (b c d : Int) : BitVec.ofInt 32 (shaPythonIntMajority b c d)=
    shaSourceMajority (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  simp only [shaPythonIntMajority,shaSourceMajority,md5_int_word_or,md5_int_word_and]

theorem sha_python_int_xor_choice (b c d : Int) : BitVec.ofInt 32 (shaPythonIntXorChoice b c d)=
    shaFipsChoice (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  simp only [shaPythonIntXorChoice,shaFipsChoice,md5_int_word_xor,md5_int_word_and,md5_int_word_not]

theorem sha_python_int_xor_majority (b c d : Int) : BitVec.ofInt 32 (shaPythonIntXorMajority b c d)=
    shaFipsMajority (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  simp only [shaPythonIntXorMajority,shaFipsMajority,md5_int_word_xor,md5_int_word_and]

def sha256PythonIntBig0 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 2) (shaPythonIntRightRotate x 13)) (shaPythonIntRightRotate x 22)

def sha256PythonIntBig1 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 6) (shaPythonIntRightRotate x 11)) (shaPythonIntRightRotate x 25)

theorem sha256_python_int_big0 (x : ShaWord) : BitVec.ofInt 32 (sha256PythonIntBig0 (x.toNat : Int))=sha256SourceBig0 x := by
  simp only [sha256PythonIntBig0,sha256SourceBig0,md5_int_word_xor,sha_python_word_right_rotate]

theorem sha256_python_int_big1 (x : ShaWord) : BitVec.ofInt 32 (sha256PythonIntBig1 (x.toNat : Int))=sha256SourceBig1 x := by
  simp only [sha256PythonIntBig1,sha256SourceBig1,md5_int_word_xor,sha_python_word_right_rotate]

def sha1PythonIntFunction (round : Nat) (b c d : Int) : Int :=
  if round≤19 then shaPythonIntChoice b c d else if round≤39 then Int.xor (Int.xor b c) d
  else if round≤59 then shaPythonIntMajority b c d else Int.xor (Int.xor b c) d

theorem sha1_python_int_function (round : Nat) (b c d : Int) :
    BitVec.ofInt 32 (sha1PythonIntFunction round b c d)=sha1SourceFunction round
      (BitVec.ofInt 32 b) (BitVec.ofInt 32 c) (BitVec.ofInt 32 d) := by
  by_cases h19 : round≤19
  · simp only [sha1PythonIntFunction,sha1SourceFunction,ite_eq_left h19,sha_python_int_choice]
  · by_cases h39 : round≤39
    · simp only [sha1PythonIntFunction,sha1SourceFunction,ite_eq_right h19,ite_eq_left h39,md5_int_word_xor]
    · by_cases h59 : round≤59
      · simp only [sha1PythonIntFunction,sha1SourceFunction,ite_eq_right h19,ite_eq_right h39,ite_eq_left h59,sha_python_int_majority]
      · simp only [sha1PythonIntFunction,sha1SourceFunction,ite_eq_right h19,ite_eq_right h39,ite_eq_right h59,md5_int_word_xor]

def sha1PythonIntegerStep (round : Nat) (key message : ShaWord) (r : Sha1Registers) : Sha1Registers :=
  ⟨BitVec.ofInt 32 (md5PythonMask ((((md5PythonIntRotate (r.a.toNat : Int) 5+
      sha1PythonIntFunction round (r.b.toNat : Int) (r.c.toNat : Int) (r.d.toNat : Int))+
      (r.e.toNat : Int))+(key.toNat : Int))+(message.toNat : Int))),
    r.a,BitVec.ofInt 32 (md5PythonIntRotate (r.b.toNat : Int) 30),r.c,r.d⟩

theorem sha1_python_integer_step (round : Nat) (key message : ShaWord) (r : Sha1Registers) :
    sha1PythonIntegerStep round key message r=sha1SourceStep round key message r := by
  simp only [sha1PythonIntegerStep,sha1SourceStep,md5_python_mask_word,BitVec.ofInt_add,
    sha_python_word_left_rotate,sha1_python_int_function,BitVec.ofInt_natCast,BitVec.ofNat_toNat,BitVec.setWidth_eq]

def sha256PythonIntegerStep (key message : ShaWord) (r : Sha256Registers) : Sha256Registers :=
  let t1 := md5PythonMask (((((r.h.toNat : Int)+sha256PythonIntBig1 (r.e.toNat : Int))+
    shaPythonIntXorChoice (r.e.toNat : Int) (r.f.toNat : Int) (r.g.toNat : Int))+
    (key.toNat : Int))+(message.toNat : Int))
  let t2 := md5PythonMask (sha256PythonIntBig0 (r.a.toNat : Int)+
    shaPythonIntXorMajority (r.a.toNat : Int) (r.b.toNat : Int) (r.c.toNat : Int))
  ⟨BitVec.ofInt 32 (md5PythonMask (t1+t2)),r.a,r.b,r.c,
    BitVec.ofInt 32 (md5PythonMask ((r.d.toNat : Int)+t1)),r.e,r.f,r.g⟩

theorem sha256_python_integer_step (key message : ShaWord) (r : Sha256Registers) :
    sha256PythonIntegerStep key message r=sha256SourceStep key message r := by
  simp only [sha256PythonIntegerStep,sha256SourceStep,sha256SourceT1,md5_python_mask_word,
    BitVec.ofInt_add,sha256_python_int_big0,sha256_python_int_big1,sha_python_int_xor_choice,
    sha_python_int_xor_majority,BitVec.ofInt_natCast,BitVec.ofNat_toNat,BitVec.setWidth_eq]

theorem sha1_python_integer_all_rounds (keys words : List ShaWord) (count index : Nat) (r : Sha1Registers) :
    sha1Run sha1PythonIntegerStep keys words count index r=sha1Run sha1FipsStep keys words count index r := by
  have h : sha1PythonIntegerStep=sha1SourceStep := by
    funext round key message state
    exact sha1_python_integer_step round key message state
  rw [h,sha1_all_rounds]

theorem sha256_python_integer_all_rounds (keys words : List ShaWord) (count index : Nat) (r : Sha256Registers) :
    sha256Run sha256PythonIntegerStep keys words count index r=sha256Run sha256FipsStep keys words count index r := by
  have h : sha256PythonIntegerStep=sha256SourceStep := by
    funext key message state
    exact sha256_python_integer_step key message state
  rw [h,sha256_all_rounds]

def sha1PythonIntegerFeedForward (initial result : Sha1Registers) : Sha1Registers :=
  ⟨BitVec.ofInt 32 (md5PythonMask ((initial.a.toNat : Int)+(result.a.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.b.toNat : Int)+(result.b.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.c.toNat : Int)+(result.c.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.d.toNat : Int)+(result.d.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.e.toNat : Int)+(result.e.toNat : Int)))⟩

def sha256PythonIntegerFeedForward (initial result : Sha256Registers) : Sha256Registers :=
  ⟨BitVec.ofInt 32 (md5PythonMask ((initial.a.toNat : Int)+(result.a.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.b.toNat : Int)+(result.b.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.c.toNat : Int)+(result.c.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.d.toNat : Int)+(result.d.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.e.toNat : Int)+(result.e.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.f.toNat : Int)+(result.f.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.g.toNat : Int)+(result.g.toNat : Int))),
   BitVec.ofInt 32 (md5PythonMask ((initial.h.toNat : Int)+(result.h.toNat : Int)))⟩

theorem sha1_python_integer_feedforward (initial result : Sha1Registers) :
    sha1PythonIntegerFeedForward initial result=sha1FipsFeedForward initial result := by
  simp only [sha1PythonIntegerFeedForward,md5_python_mask_word,BitVec.ofInt_add,
    BitVec.ofInt_natCast,BitVec.ofNat_toNat,BitVec.setWidth_eq]
  exact sha1_feedforward initial result

theorem sha256_python_integer_feedforward (initial result : Sha256Registers) :
    sha256PythonIntegerFeedForward initial result=sha256FipsFeedForward initial result := by
  simp only [sha256PythonIntegerFeedForward,md5_python_mask_word,BitVec.ofInt_add,
    BitVec.ofInt_natCast,BitVec.ofNat_toNat,BitVec.setWidth_eq]
  exact sha256_feedforward initial result

def sha1PythonIntegerCompress (initial : Sha1Registers) (block : ShaBlock) : Sha1Registers :=
  sha1PythonIntegerFeedForward initial
    (sha1Run sha1PythonIntegerStep sha1PythonKeys (sha1SourceSchedule block) 80 0 initial)

def sha256PythonIntegerCompress (initial : Sha256Registers) (block : ShaBlock) : Sha256Registers :=
  sha256PythonIntegerFeedForward initial
    (sha256Run sha256PythonIntegerStep sha256PythonKeys (sha256SourceSchedule block) 64 0 initial)

theorem sha1_python_integer_compress (initial : Sha1Registers) (block : ShaBlock) :
    sha1PythonIntegerCompress initial block=sha1FipsCompress initial block := by
  simp only [sha1PythonIntegerCompress,sha1FipsCompress,sha1_python_integer_feedforward,
    sha1_python_integer_all_rounds,sha1_python_keys_fips,sha1_all_schedule]

theorem sha256_python_integer_compress (initial : Sha256Registers) (block : ShaBlock) :
    sha256PythonIntegerCompress initial block=sha256FipsCompress initial block := by
  simp only [sha256PythonIntegerCompress,sha256FipsCompress,sha256_python_integer_feedforward,
    sha256_python_integer_all_rounds,sha256_python_keys_fips,sha256_all_schedule]

theorem sha1_python_integer_all_blocks (blocks : List ShaBlock) (initial : Sha1Registers) :
    blocks.foldl sha1PythonIntegerCompress initial=blocks.foldl sha1FipsCompress initial := by
  have h : sha1PythonIntegerCompress=sha1FipsCompress := by
    funext state block
    exact sha1_python_integer_compress state block
  rw [h]

theorem sha256_python_integer_all_blocks (blocks : List ShaBlock) (initial : Sha256Registers) :
    blocks.foldl sha256PythonIntegerCompress initial=blocks.foldl sha256FipsCompress initial := by
  have h : sha256PythonIntegerCompress=sha256FipsCompress := by
    funext state block
    exact sha256_python_integer_compress state block
  rw [h]

/-! Bit padding, block decoding and full digest equalities. -/

abbrev ShaByte := BitVec 8

def shaBigEndianWordBytes (word : ShaWord) : List ShaByte := (md5WordBytes word).reverse

def shaFipsLengthBits (bits : Nat) : List Bool :=
  List.ofFn (fun i : Fin 64 => (BitVec.ofNat 64 bits).getMsbD i.val)

def shaFipsBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false ++ shaFipsLengthBits message.length

def shaFipsBitPaddingInDomain (message : List Bool) : Option (List Bool) :=
  if message.length<2^64 then some (shaFipsBitPadding message) else none

def sha1DigestBytes (state : Sha1Registers) : List ShaByte :=
  shaBigEndianWordBytes state.a ++ shaBigEndianWordBytes state.b ++ shaBigEndianWordBytes state.c ++
    shaBigEndianWordBytes state.d ++ shaBigEndianWordBytes state.e

def sha256DigestBytes (state : Sha256Registers) : List ShaByte :=
  shaBigEndianWordBytes state.a ++ shaBigEndianWordBytes state.b ++ shaBigEndianWordBytes state.c ++
    shaBigEndianWordBytes state.d ++ shaBigEndianWordBytes state.e ++ shaBigEndianWordBytes state.f ++
    shaBigEndianWordBytes state.g ++ shaBigEndianWordBytes state.h

def shaBitsVector (width : Nat) (bits : List Bool) (offset : Nat) : BitVec width :=
  (BitVec.ofBoolListBE (List.ofFn (fun i : Fin width => bits.getD (offset+i.val) false))).cast (by simp)

def shaBitBlocks (bits : List Bool) : List ShaBlock :=
  List.ofFn (fun chunk : Fin (bits.length/512) =>
    fun word : Fin 16 => shaBitsVector 32 bits (512*chunk.val+32*word.val))

def sha1ModelBitDigest (message : List Bool) : Option (List Char) :=
  (shaFipsBitPaddingInDomain message).map (fun padded => md5HexBytes
    (sha1DigestBytes ((shaBitBlocks padded).foldl sha1PythonIntegerCompress sha1PythonInitial)))

def sha256ModelBitDigest (message : List Bool) : Option (List Char) :=
  (shaFipsBitPaddingInDomain message).map (fun padded => md5HexBytes
    (sha256DigestBytes ((shaBitBlocks padded).foldl sha256PythonIntegerCompress sha256PythonInitial)))

def sha1FipsBitDigest (message : List Bool) : Option (List Char) :=
  if message.length<2^64 then some (md5HexBytes
    (sha1DigestBytes (sha1FipsBlocks (shaBitBlocks (shaFipsBitPadding message))))) else none

def sha256FipsBitDigest (message : List Bool) : Option (List Char) :=
  if message.length<2^64 then some (md5HexBytes
    (sha256DigestBytes (sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding message))))) else none

theorem sha1_model_all_bits (message : List Bool) : sha1ModelBitDigest message=sha1FipsBitDigest message := by
  unfold sha1ModelBitDigest shaFipsBitPaddingInDomain sha1FipsBitDigest
  split <;> simp only [Option.map_some,Option.map_none,sha1_python_integer_all_blocks,
    sha1_python_initial_fips,sha1FipsBlocks]

theorem sha256_model_all_bits (message : List Bool) : sha256ModelBitDigest message=sha256FipsBitDigest message := by
  unfold sha256ModelBitDigest shaFipsBitPaddingInDomain sha256FipsBitDigest
  split <;> simp only [Option.map_some,Option.map_none,sha256_python_integer_all_blocks,
    sha256_python_initial_fips,sha256FipsBlocks]

end CryptoQUBO
