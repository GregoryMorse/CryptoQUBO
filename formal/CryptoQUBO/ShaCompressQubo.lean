module
public import CryptoQUBO.ShaRunQubo
public import CryptoQUBO.ShaCompressionSourceBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Reuse the existing block packer;no new allocation or per-size inverse. -/
theorem sha_packed_word {m : Nat} (words : Fin m → ShaWord) (j : Fin m) :
    hashFlatWord 32 (fun i => quboBlockAuxPack (fun k => hashWordBits 32 (words k))
      (quboBlockAuxIndex j i)) = words j := by
  change hashFlatWord 32 (quboBlockAuxSlice (quboBlockAuxPack (fun k => hashWordBits 32 (words k))) j) = words j
  rw [qubo_block_aux_slice_pack,hash_word_bits_flat_word]

theorem sha_packed_list {m : Nat} (words : List ShaWord) (hlen : words.length = m) :
    shaScheduleWords (quboBlockAuxPack (fun j : Fin m => hashWordBits 32 (words.getD j.val 0)))
      (List.ofFn (fun j : Fin m => quboBlockAuxIndex j)) = words := by
  simp only [shaScheduleWords,List.map_ofFn,Function.comp_def,sha_packed_word]
  apply List.ext_getElem
  · simpa only [List.length_ofFn] using hlen.symm
  · intro i hi hj
    simp only [List.getElem_ofFn,List.getD,List.getElem?_eq_getElem hj,Option.getD_some]

def shaCompressExternal {P : Nat} (m n : Nat) (wire : Fin 32 → Fin P) : Fin 32 → Fin (P+(32*m+32*n)) :=
  fun i => inputIndex P (32*m+32*n) (wire i)

def shaCompressScheduleWires (P m n : Nat) (j : Fin m) (i : Fin 32) : Fin (P+(32*m+32*n)) :=
  auxIndex P (32*m+32*n) (inputIndex (32*m) (32*n) (quboBlockAuxIndex j i))

def shaCompressResultWires (P m n : Nat) (j : Fin n) (i : Fin 32) : Fin (P+(32*m+32*n)) :=
  auxIndex P (32*m+32*n) (auxIndex (32*m) (32*n) (quboBlockAuxIndex j i))

def sha1FeedForwardFamily {P : Nat} (b6 : Bool)
    (initial result out : Fin 5 → Fin 32 → Fin P) : List (CompiledConstraint P) :=
  List.ofFn (fun j : Fin 5 => md5WordAdditionConstraint b6 2 1 (by decide) (by decide)
    (Fin.cases (result j) (fun _ => initial j)) (out j))

/-- Actual feed-forward additions,with result+initial order as in FIPS. -/
def sha1FeedForwardConstraint {P : Nat} (b6 : Bool)
    (initial result out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := constraintFamilyAuxiliaryCount (sha1FeedForwardFamily b6 initial result out)
  qubo := constraintFamilyQubo (sha1FeedForwardFamily b6 initial result out)
  relation := fun x => sha1WireState x out = sha1FipsFeedForward (sha1WireState x initial) (sha1WireState x result)
  certificate := by
    have he := constraint_family_encodes (sha1FeedForwardFamily b6 initial result out)
    have ht : ∀ (a b : Fin 32 → Fin P),Fin.cases a (fun _ : Fin 1 => b) (1 : Fin 2) = b := fun _ _ => rfl
    refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
    change (∀ c ∈ sha1FeedForwardFamily b6 initial result out,c.relation x) ↔ _
    rw [sha1FeedForwardFamily,constraint_family_of_fn_relation]
    simp only [md5_word_addition_relation,hash_word_sum_two,Fin.cases_zero,ht]
    constructor
    · intro hw
      simp only [sha1WireState,sha1FipsFeedForward]
      rw [← hw 0,← hw 1,← hw 2,← hw 3,← hw 4]
    · intro h j
      have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 ∨ j = 4 := by omega
      rcases hj with rfl | rfl | rfl | rfl | rfl
      · simpa only [sha1WireState,sha1FipsFeedForward] using (congrArg Sha1Registers.a h).symm
      · simpa only [sha1WireState,sha1FipsFeedForward] using (congrArg Sha1Registers.b h).symm
      · simpa only [sha1WireState,sha1FipsFeedForward] using (congrArg Sha1Registers.c h).symm
      · simpa only [sha1WireState,sha1FipsFeedForward] using (congrArg Sha1Registers.d h).symm
      · simpa only [sha1WireState,sha1FipsFeedForward] using (congrArg Sha1Registers.e h).symm

def sha1RegisterWords (state : Sha1Registers) : Fin 5 → ShaWord :=
  (Fin.cases (state.a) (Fin.cases (state.b) (Fin.cases (state.c) (Fin.cases (state.d) (fun _ => state.e)))))

theorem sha1_packed_registers (state : Sha1Registers) :
    sha1WireState (quboBlockAuxPack (fun j => hashWordBits 32 (sha1RegisterWords state j)))
      (fun j => quboBlockAuxIndex j) = state := by
  simp only [sha1WireState,sha_packed_word]
  rfl

/-- One common schedule,one common full run result,and all feed-forward sums. -/
def sha1CompressConstraints {P : Nat} (b6 : Bool) (initial : Fin 5 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) :
    List (CompiledConstraint (P+(32*80+32*5))) :=
  [sha1ScheduleCompiledConstraint (fun j => shaCompressExternal 80 5 (block j)) (shaCompressScheduleWires P 80 5),
   sha1ProgramConstraint b6 (fun j => shaCompressExternal 80 5 (initial j))
      (shaCompressScheduleWires P 80 5) (shaCompressResultWires P 80 5),
   sha1FeedForwardConstraint b6 (fun j => shaCompressExternal 80 5 (initial j))
      (shaCompressResultWires P 80 5) (fun j => shaCompressExternal 80 5 (out j))]

def sha1CompressRawConstraint {P : Nat} (b6 : Bool) (initial : Fin 5 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (32*80+32*5)+constraintFamilyAuxiliaryCount (sha1CompressConstraints b6 initial block out)
  qubo := existentialPrimaryQubo P (32*80+32*5) _ (constraintFamilyQubo (sha1CompressConstraints b6 initial block out))
  relation := fun x => ∃ r : Assignment (32*80+32*5), ∀ c ∈ sha1CompressConstraints b6 initial block out,c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P (32*80+32*5) _ _ _ (constraint_family_encodes (sha1CompressConstraints b6 initial block out))

theorem sha1_compress_constraint_relation {P : Nat} (b6 : Bool) (initial : Fin 5 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) (x : Assignment P) :
    (sha1CompressRawConstraint b6 initial block out).relation x ↔
      sha1WireState x out = sha1FipsCompress (sha1WireState x initial) (md5RunMessage x block) := by
  have hmsg : ∀ r : Assignment (32*80+32*5),md5RunMessage (joinAssignment x r)
      (fun j => shaCompressExternal 80 5 (block j)) = md5RunMessage x block := by
    intro r
    funext j
    simp only [md5RunMessage,shaCompressExternal,joinAssignment_input]
  have hstate : ∀ (w : Fin 5 → Fin 32 → Fin P) (r : Assignment (32*80+32*5)),
      sha1WireState (joinAssignment x r) (fun j => shaCompressExternal 80 5 (w j)) = sha1WireState x w := by
    intro w r
    exact sha1_wire_state_lift w x r
  change (∃ r : Assignment (32*80+32*5),∀ c ∈ sha1CompressConstraints b6 initial block out,c.relation (joinAssignment x r)) ↔ _
  simp only [sha1CompressConstraints,List.forall_mem_cons,sha1ScheduleCompiledConstraint,
    sha1ProgramConstraint,sha1FeedForwardConstraint,hmsg,hstate]
  constructor
  · rintro ⟨r,hs,hr,hf,_⟩
    rw [hs] at hr
    rw [hr] at hf
    exact hf
  · intro h
    let schedule := sha1FipsSchedule (md5RunMessage x block)
    let result := sha1Run sha1FipsStep sha1FipsKeys schedule 80 0 (sha1WireState x initial)
    let sbits := quboBlockAuxPack (fun j : Fin 80 => hashWordBits 32 (schedule.getD j.val 0))
    let rbits := quboBlockAuxPack (fun j : Fin 5 => hashWordBits 32 (sha1RegisterWords result j))
    have hlen : schedule.length = 80 := by
      change (sha1FipsSchedule (md5RunMessage x block)).length = 80
      rw [← sha1_all_schedule]
      exact sha1_schedule_length _
    have hs : shaScheduleWords (joinAssignment x (joinAssignment sbits rbits))
        (List.ofFn (shaCompressScheduleWires P 80 5)) = schedule := by
      simpa only [shaScheduleWords,List.map_ofFn,Function.comp_def,shaCompressScheduleWires,
        joinAssignment_aux,joinAssignment_input] using (sha_packed_list schedule hlen)
    have hr : sha1WireState (joinAssignment x (joinAssignment sbits rbits))
        (shaCompressResultWires P 80 5) = result := by
      simpa only [sha1WireState,shaCompressResultWires,joinAssignment_aux] using (sha1_packed_registers result)
    refine ⟨joinAssignment sbits rbits,hs,?_,?_,List.forall_mem_nil _⟩
    · rw [hr,hs]
    · rw [hr]
      exact h

theorem sha1_compress_qubo_encodes {P : Nat} (b6 : Bool) (initial : Fin 5 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (sha1CompressRawConstraint b6 initial block out).auxiliaryCount) =>
        (sha1CompressRawConstraint b6 initial block out).qubo.eval (joinAssignment x s))
      (fun x => sha1WireState x out = sha1FipsCompress (sha1WireState x initial) (md5RunMessage x block)) := by
  have he := (sha1CompressRawConstraint b6 initial block out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (sha1_compress_constraint_relation b6 initial block out x)⟩

def sha1CompressConstraint {P : Nat} (b6 : Bool) (initial : Fin 5 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1CompressRawConstraint b6 initial block out).auxiliaryCount
  qubo := (sha1CompressRawConstraint b6 initial block out).qubo
  relation := fun x => sha1WireState x out = sha1FipsCompress (sha1WireState x initial) (md5RunMessage x block)
  certificate := sha1_compress_qubo_encodes b6 initial block out

def sha256FeedForwardFamily {P : Nat} (b6 : Bool)
    (initial result out : Fin 8 → Fin 32 → Fin P) : List (CompiledConstraint P) :=
  List.ofFn (fun j : Fin 8 => md5WordAdditionConstraint b6 2 1 (by decide) (by decide)
    (Fin.cases (result j) (fun _ => initial j)) (out j))

/-- Actual feed-forward additions,with result+initial order as in FIPS. -/
def sha256FeedForwardConstraint {P : Nat} (b6 : Bool)
    (initial result out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := constraintFamilyAuxiliaryCount (sha256FeedForwardFamily b6 initial result out)
  qubo := constraintFamilyQubo (sha256FeedForwardFamily b6 initial result out)
  relation := fun x => sha256WireState x out = sha256FipsFeedForward (sha256WireState x initial) (sha256WireState x result)
  certificate := by
    have he := constraint_family_encodes (sha256FeedForwardFamily b6 initial result out)
    have ht : ∀ (a b : Fin 32 → Fin P),Fin.cases a (fun _ : Fin 1 => b) (1 : Fin 2) = b := fun _ _ => rfl
    refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
    change (∀ c ∈ sha256FeedForwardFamily b6 initial result out,c.relation x) ↔ _
    rw [sha256FeedForwardFamily,constraint_family_of_fn_relation]
    simp only [md5_word_addition_relation,hash_word_sum_two,Fin.cases_zero,ht]
    constructor
    · intro hw
      simp only [sha256WireState,sha256FipsFeedForward]
      rw [← hw 0,← hw 1,← hw 2,← hw 3,← hw 4,← hw 5,← hw 6,← hw 7]
    · intro h j
      have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 ∨ j = 4 ∨ j = 5 ∨ j = 6 ∨ j = 7 := by omega
      rcases hj with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.a h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.b h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.c h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.d h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.e h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.f h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.g h).symm
      · simpa only [sha256WireState,sha256FipsFeedForward] using (congrArg Sha256Registers.h h).symm

def sha256RegisterWords (state : Sha256Registers) : Fin 8 → ShaWord :=
  (Fin.cases (state.a) (Fin.cases (state.b) (Fin.cases (state.c) (Fin.cases (state.d) (Fin.cases (state.e) (Fin.cases (state.f) (Fin.cases (state.g) (fun _ => state.h))))))))

theorem sha256_packed_registers (state : Sha256Registers) :
    sha256WireState (quboBlockAuxPack (fun j => hashWordBits 32 (sha256RegisterWords state j)))
      (fun j => quboBlockAuxIndex j) = state := by
  simp only [sha256WireState,sha_packed_word]
  rfl

/-- One common schedule,one common full run result,and all feed-forward sums. -/
def sha256CompressConstraints {P : Nat} (b6 : Bool) (initial : Fin 8 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) :
    List (CompiledConstraint (P+(32*64+32*8))) :=
  [sha256ScheduleCompiledConstraint b6 (fun j => shaCompressExternal 64 8 (block j)) (shaCompressScheduleWires P 64 8),
   sha256ProgramConstraint b6 (fun j => shaCompressExternal 64 8 (initial j))
      (shaCompressScheduleWires P 64 8) (shaCompressResultWires P 64 8),
   sha256FeedForwardConstraint b6 (fun j => shaCompressExternal 64 8 (initial j))
      (shaCompressResultWires P 64 8) (fun j => shaCompressExternal 64 8 (out j))]

def sha256CompressRawConstraint {P : Nat} (b6 : Bool) (initial : Fin 8 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (32*64+32*8)+constraintFamilyAuxiliaryCount (sha256CompressConstraints b6 initial block out)
  qubo := existentialPrimaryQubo P (32*64+32*8) _ (constraintFamilyQubo (sha256CompressConstraints b6 initial block out))
  relation := fun x => ∃ r : Assignment (32*64+32*8), ∀ c ∈ sha256CompressConstraints b6 initial block out,c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P (32*64+32*8) _ _ _ (constraint_family_encodes (sha256CompressConstraints b6 initial block out))

theorem sha256_compress_constraint_relation {P : Nat} (b6 : Bool) (initial : Fin 8 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) (x : Assignment P) :
    (sha256CompressRawConstraint b6 initial block out).relation x ↔
      sha256WireState x out = sha256FipsCompress (sha256WireState x initial) (md5RunMessage x block) := by
  have hmsg : ∀ r : Assignment (32*64+32*8),md5RunMessage (joinAssignment x r)
      (fun j => shaCompressExternal 64 8 (block j)) = md5RunMessage x block := by
    intro r
    funext j
    simp only [md5RunMessage,shaCompressExternal,joinAssignment_input]
  have hstate : ∀ (w : Fin 8 → Fin 32 → Fin P) (r : Assignment (32*64+32*8)),
      sha256WireState (joinAssignment x r) (fun j => shaCompressExternal 64 8 (w j)) = sha256WireState x w := by
    intro w r
    exact sha256_wire_state_lift w x r
  change (∃ r : Assignment (32*64+32*8),∀ c ∈ sha256CompressConstraints b6 initial block out,c.relation (joinAssignment x r)) ↔ _
  simp only [sha256CompressConstraints,List.forall_mem_cons,sha256ScheduleCompiledConstraint,
    sha256ProgramConstraint,sha256FeedForwardConstraint,hmsg,hstate]
  constructor
  · rintro ⟨r,hs,hr,hf,_⟩
    rw [hs] at hr
    rw [hr] at hf
    exact hf
  · intro h
    let schedule := sha256FipsSchedule (md5RunMessage x block)
    let result := sha256Run sha256FipsStep sha256FipsKeys schedule 64 0 (sha256WireState x initial)
    let sbits := quboBlockAuxPack (fun j : Fin 64 => hashWordBits 32 (schedule.getD j.val 0))
    let rbits := quboBlockAuxPack (fun j : Fin 8 => hashWordBits 32 (sha256RegisterWords result j))
    have hlen : schedule.length = 64 := by
      change (sha256FipsSchedule (md5RunMessage x block)).length = 64
      rw [← sha256_all_schedule]
      exact sha256_schedule_length _
    have hs : shaScheduleWords (joinAssignment x (joinAssignment sbits rbits))
        (List.ofFn (shaCompressScheduleWires P 64 8)) = schedule := by
      simpa only [shaScheduleWords,List.map_ofFn,Function.comp_def,shaCompressScheduleWires,
        joinAssignment_aux,joinAssignment_input] using (sha_packed_list schedule hlen)
    have hr : sha256WireState (joinAssignment x (joinAssignment sbits rbits))
        (shaCompressResultWires P 64 8) = result := by
      simpa only [sha256WireState,shaCompressResultWires,joinAssignment_aux] using (sha256_packed_registers result)
    refine ⟨joinAssignment sbits rbits,hs,?_,?_,List.forall_mem_nil _⟩
    · rw [hr,hs]
    · rw [hr]
      exact h

theorem sha256_compress_qubo_encodes {P : Nat} (b6 : Bool) (initial : Fin 8 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (sha256CompressRawConstraint b6 initial block out).auxiliaryCount) =>
        (sha256CompressRawConstraint b6 initial block out).qubo.eval (joinAssignment x s))
      (fun x => sha256WireState x out = sha256FipsCompress (sha256WireState x initial) (md5RunMessage x block)) := by
  have he := (sha256CompressRawConstraint b6 initial block out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (sha256_compress_constraint_relation b6 initial block out x)⟩

def sha256CompressConstraint {P : Nat} (b6 : Bool) (initial : Fin 8 → Fin 32 → Fin P)
    (block : Fin 16 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256CompressRawConstraint b6 initial block out).auxiliaryCount
  qubo := (sha256CompressRawConstraint b6 initial block out).qubo
  relation := fun x => sha256WireState x out = sha256FipsCompress (sha256WireState x initial) (md5RunMessage x block)
  certificate := sha256_compress_qubo_encodes b6 initial block out

end CryptoQUBO
