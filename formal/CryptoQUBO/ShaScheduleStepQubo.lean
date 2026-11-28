module
public import CryptoQUBO.ShaRoundQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Output first,followed by four rotated input bits in FIPS operand order. -/
def sha1ScheduleStepWires {P : Nat} (a b c d out : Fin 32 → Fin P)
    (i : Fin 32) : Fin 5 → Fin P :=
  let j := hashRotateBitIndex 32 1 (by decide) i
  Fin.cases (out i) (Fin.cases (a j) (Fin.cases (b j) (Fin.cases (c j) (fun _ => d j))))

def sha1ScheduleStepQubo {P : Nat} (a b c d out : Fin 32 → Fin P) :
    Quadratic (P+xorOutputAuxiliaryCount 4*32) :=
  quboBlockQubo (sha1ScheduleStepWires a b c d out) (fun _ => xorOutputQubo 4)

theorem sha1_schedule_step_qubo_encodes {P : Nat} (a b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (xorOutputAuxiliaryCount 4*32)) =>
      (sha1ScheduleStepQubo a b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        (((hashFlatWord 32 (fun i => x (a i)) ^^^ hashFlatWord 32 (fun i => x (b i))) ^^^
          hashFlatWord 32 (fun i => x (c i))) ^^^ hashFlatWord 32 (fun i => x (d i))).rotateLeft 1) := by
  have he := qubo_block_qubo_encodes (sha1ScheduleStepWires a b c d out)
    (fun _ : Fin 32 => xorOutputQubo 4)
    (fun _ z => z 0 = parity 4 (fun j => z j.succ))
    (fun _ => xor_output_encodes_assignments 4)
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  have rotbit : ∀ (x : Assignment P) (i : Fin 32),
      ((((hashFlatWord 32 (fun i => x (a i)) ^^^ hashFlatWord 32 (fun i => x (b i))) ^^^
        hashFlatWord 32 (fun i => x (c i))) ^^^ hashFlatWord 32 (fun i => x (d i))).rotateLeft 1).getLsbD i.val =
      parity 4 (fun j => x (sha1ScheduleStepWires a b c d out i j.succ)) := by
    intro x i
    rw [hash_word_rotate_bit 32 1 (by decide)]
    simp only [BitVec.getLsbD_xor,flatbit]
    let j := hashRotateBitIndex 32 1 (by decide) i
    change (((x (a j) ^^ x (b j)) ^^ x (c j)) ^^ x (d j)) =
      (x (a j) ^^ (x (b j) ^^ (x (c j) ^^ (x (d j) ^^ false))))
    simp only [Bool.xor_false,Bool.xor_assoc]
  refine ⟨he.nonnegative,?_⟩
  intro x
  change (∃ s, (quboBlockQubo (sha1ScheduleStepWires a b c d out)
    (fun _ => xorOutputQubo 4)).eval (joinAssignment x s) = 0) ↔ _
  rw [he.zero_iff]
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    rw [flatbit _ ⟨i,hi⟩,rotbit x ⟨i,hi⟩]
    simpa [sha1ScheduleStepWires] using hx ⟨i,hi⟩
  · intro h i
    have hb := congrArg (fun w : ShaWord => w.getLsbD i.val) h
    rw [flatbit,rotbit] at hb
    simpa [sha1ScheduleStepWires] using hb

def sha1ScheduleStepConstraint {P : Nat} (a b c d out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := xorOutputAuxiliaryCount 4*32
  qubo := sha1ScheduleStepQubo a b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    (((hashFlatWord 32 (fun i => x (a i)) ^^^ hashFlatWord 32 (fun i => x (b i))) ^^^
      hashFlatWord 32 (fun i => x (c i))) ^^^ hashFlatWord 32 (fun i => x (d i))).rotateLeft 1
  certificate := sha1_schedule_step_qubo_encodes a b c d out

/-- Two shared sigma words,not independent copies at each addition operand. -/
def sha256ScheduleStepConstraints {P : Nat} (b6 : Bool) (a b c d out : Fin 32 → Fin P) :
    List (CompiledConstraint (P+64)) :=
  [sha256SigmaWordConstraint .small1 (fun i => inputIndex P 64 (a i))
      (fun i => auxIndex P 64 (inputIndex 32 32 i)),
   sha256SigmaWordConstraint .small0 (fun i => inputIndex P 64 (c i))
      (fun i => auxIndex P 64 (auxIndex 32 32 i)),
   md5WordAdditionConstraint b6 4 2 (by decide) (by decide)
      (Fin.cases (fun i => auxIndex P 64 (inputIndex 32 32 i))
        (Fin.cases (fun i => inputIndex P 64 (b i))
          (Fin.cases (fun i => auxIndex P 64 (auxIndex 32 32 i))
            (fun _ i => inputIndex P 64 (d i))))) (fun i => inputIndex P 64 (out i))]

theorem sha256_schedule_step_internal_witnesses {P : Nat} (b6 : Bool)
    (a b c d out : Fin 32 → Fin P) (x : Assignment P) :
    (∃ r : Assignment 64, ∀ q ∈ sha256ScheduleStepConstraints b6 a b c d out,
      q.relation (joinAssignment x r)) ↔
      hashFlatWord 32 (fun i => x (out i)) =
        ((sha256FipsSmall1 (hashFlatWord 32 (fun i => x (a i))) +
          hashFlatWord 32 (fun i => x (b i))) +
          sha256FipsSmall0 (hashFlatWord 32 (fun i => x (c i)))) +
          hashFlatWord 32 (fun i => x (d i)) := by
  simp only [sha256ScheduleStepConstraints,List.forall_mem_cons,
    sha256SigmaWordConstraint,sha256SigmaSpec,md5_word_addition_relation,
    hashWordSum,Fin.cases_zero,Fin.cases_succ,joinAssignment_input,joinAssignment_aux]
  simp
  constructor
  · rintro ⟨r,h1,h0,hs⟩
    rw [h1,h0] at hs
    simpa [BitVec.add_assoc] using hs.symm
  · intro h
    let s1 := sha256FipsSmall1 (hashFlatWord 32 (fun i => x (a i)))
    let s0 := sha256FipsSmall0 (hashFlatWord 32 (fun i => x (c i)))
    refine ⟨joinAssignment (hashWordBits 32 s1) (hashWordBits 32 s0),?_,?_,?_⟩
    · simp only [joinAssignment_input,hash_word_bits_flat_word]
      rfl
    · simp only [joinAssignment_aux,hash_word_bits_flat_word]
      rfl
    · simpa [joinAssignment_input,joinAssignment_aux,hash_word_bits_flat_word,
        s1,s0,BitVec.add_assoc] using h.symm

def sha256ScheduleStepQubo {P : Nat} (b6 : Bool) (a b c d out : Fin 32 → Fin P) :
    Quadratic (P+(64+constraintFamilyAuxiliaryCount (sha256ScheduleStepConstraints b6 a b c d out))) :=
  existentialPrimaryQubo P 64 _ (constraintFamilyQubo (sha256ScheduleStepConstraints b6 a b c d out))

theorem sha256_schedule_step_qubo_encodes {P : Nat} (b6 : Bool) (a b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (64+constraintFamilyAuxiliaryCount (sha256ScheduleStepConstraints b6 a b c d out))) =>
        (sha256ScheduleStepQubo b6 a b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        ((sha256FipsSmall1 (hashFlatWord 32 (fun i => x (a i))) +
          hashFlatWord 32 (fun i => x (b i))) +
          sha256FipsSmall0 (hashFlatWord 32 (fun i => x (c i)))) +
          hashFlatWord 32 (fun i => x (d i))) := by
  have he := existential_primary_encodes P 64 _ _ _
    (constraint_family_encodes (sha256ScheduleStepConstraints b6 a b c d out))
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (sha256_schedule_step_internal_witnesses b6 a b c d out x)⟩

def sha256ScheduleStepConstraint {P : Nat} (b6 : Bool) (a b c d out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 64+constraintFamilyAuxiliaryCount (sha256ScheduleStepConstraints b6 a b c d out)
  qubo := sha256ScheduleStepQubo b6 a b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    ((sha256FipsSmall1 (hashFlatWord 32 (fun i => x (a i))) +
      hashFlatWord 32 (fun i => x (b i))) +
      sha256FipsSmall0 (hashFlatWord 32 (fun i => x (c i)))) +
      hashFlatWord 32 (fun i => x (d i))
  certificate := sha256_schedule_step_qubo_encodes b6 a b c d out

/-- Exact FIPS offsets:3,8,14,16 for SHA1. -/
theorem sha1_schedule_step_fips {P : Nat} (words : List ShaWord)
    (a b c d out : Fin 32 → Fin P) (x : Assignment P)
    (ha : hashFlatWord 32 (fun i => x (a i)) = words.getD (words.length-3) 0)
    (hb : hashFlatWord 32 (fun i => x (b i)) = words.getD (words.length-8) 0)
    (hc : hashFlatWord 32 (fun i => x (c i)) = words.getD (words.length-14) 0)
    (hd : hashFlatWord 32 (fun i => x (d i)) = words.getD (words.length-16) 0) :
    (sha1ScheduleStepConstraint a b c d out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = sha1FipsNext words := by
  simp only [sha1ScheduleStepConstraint,sha1FipsNext,ha,hb,hc,hd]

/-- Exact FIPS offsets:2,7,15,16 for SHA256. -/
theorem sha256_schedule_step_fips {P : Nat} (b6 : Bool) (words : List ShaWord)
    (a b c d out : Fin 32 → Fin P) (x : Assignment P)
    (ha : hashFlatWord 32 (fun i => x (a i)) = words.getD (words.length-2) 0)
    (hb : hashFlatWord 32 (fun i => x (b i)) = words.getD (words.length-7) 0)
    (hc : hashFlatWord 32 (fun i => x (c i)) = words.getD (words.length-15) 0)
    (hd : hashFlatWord 32 (fun i => x (d i)) = words.getD (words.length-16) 0) :
    (sha256ScheduleStepConstraint b6 a b c d out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = sha256FipsNext words := by
  simp only [sha256ScheduleStepConstraint,sha256FipsNext,ha,hb,hc,hd]

end CryptoQUBO
