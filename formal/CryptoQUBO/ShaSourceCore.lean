module
public import CryptoQUBO.Md5SourceCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO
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
  simp only [BitVec.toNat_add,Nat.mod_add_mod,Nat.add_mod_mod]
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

theorem sha_schedule_extend_length (next : List ShaWord → ShaWord) (rounds : Nat) (words : List ShaWord) :
    (shaScheduleExtend next rounds words).length=words.length+rounds := by
  induction rounds generalizing words with
  | zero => simp [shaScheduleExtend]
  | succ rounds ih => simp only [shaScheduleExtend,ih,List.length_append,List.length_cons,List.length_nil];omega

def sha1SourceSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha1SourceNext 64 (List.ofFn block)
def sha1FipsSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha1FipsNext 64 (List.ofFn block)
def sha256SourceSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha256SourceNext 48 (List.ofFn block)
def sha256FipsSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha256FipsNext 48 (List.ofFn block)

theorem sha1_all_schedule (block : ShaBlock) : sha1SourceSchedule block=sha1FipsSchedule block := by
  exact sha_schedule_extend_congr _ _ sha1_schedule_next _ _
theorem sha256_all_schedule (block : ShaBlock) : sha256SourceSchedule block=sha256FipsSchedule block := by
  exact sha_schedule_extend_congr _ _ sha256_schedule_next _ _
theorem sha1_schedule_length (block : ShaBlock) : (sha1SourceSchedule block).length=80 := by
  simp only [sha1SourceSchedule,sha_schedule_extend_length,List.length_ofFn]
theorem sha256_schedule_length (block : ShaBlock) : (sha256SourceSchedule block).length=64 := by
  simp only [sha256SourceSchedule,sha_schedule_extend_length,List.length_ofFn]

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

end CryptoQUBO
