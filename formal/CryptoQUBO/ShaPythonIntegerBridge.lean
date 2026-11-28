module
public import CryptoQUBO.ShaCompressionSourceBridge
public import CryptoQUBO.Md5PythonIntegerBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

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

theorem sha_python_word_right_shift (x : ShaWord) (s : Nat) :
    BitVec.ofInt 32 ((x.toNat : Int) >>> s)=x >>> s := by
  change BitVec.ofNat 32 (x.toNat >>> s)=x >>> s
  apply BitVec.eq_of_toNat_eq
  simp only [BitVec.toNat_ofNat,BitVec.toNat_ushiftRight]
  exact Nat.mod_eq_of_lt (Nat.lt_of_le_of_lt (Nat.shiftRight_le _ _) x.isLt)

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

def sha256PythonIntSmall0 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 7) (shaPythonIntRightRotate x 18)) (x >>> (3 : Nat))
def sha256PythonIntSmall1 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 17) (shaPythonIntRightRotate x 19)) (x >>> (10 : Nat))
def sha256PythonIntBig0 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 2) (shaPythonIntRightRotate x 13)) (shaPythonIntRightRotate x 22)
def sha256PythonIntBig1 (x : Int) : Int :=
  Int.xor (Int.xor (shaPythonIntRightRotate x 6) (shaPythonIntRightRotate x 11)) (shaPythonIntRightRotate x 25)

theorem sha256_python_int_small0 (x : ShaWord) : BitVec.ofInt 32 (sha256PythonIntSmall0 (x.toNat : Int))=sha256SourceSmall0 x := by
  simp only [sha256PythonIntSmall0,sha256SourceSmall0,md5_int_word_xor,sha_python_word_right_rotate,sha_python_word_right_shift]
theorem sha256_python_int_small1 (x : ShaWord) : BitVec.ofInt 32 (sha256PythonIntSmall1 (x.toNat : Int))=sha256SourceSmall1 x := by
  simp only [sha256PythonIntSmall1,sha256SourceSmall1,md5_int_word_xor,sha_python_word_right_rotate,sha_python_word_right_shift]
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
  · simp only [sha1PythonIntFunction,sha1SourceFunction,if_pos h19,sha_python_int_choice]
  · by_cases h39 : round≤39
    · simp only [sha1PythonIntFunction,sha1SourceFunction,if_neg h19,if_pos h39,md5_int_word_xor]
    · by_cases h59 : round≤59
      · simp only [sha1PythonIntFunction,sha1SourceFunction,if_neg h19,if_neg h39,if_pos h59,sha_python_int_majority]
      · simp only [sha1PythonIntFunction,sha1SourceFunction,if_neg h19,if_neg h39,if_neg h59,md5_int_word_xor]

/-- Exact unbounded integer arithmetic for one round, on canonical word inputs.
The register representation enforces the source's established word-range invariant. -/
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

end CryptoQUBO
