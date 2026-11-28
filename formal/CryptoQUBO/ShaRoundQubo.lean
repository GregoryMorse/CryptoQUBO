module
public import CryptoQUBO.ShaWordFunctionQubo
public import CryptoQUBO.Md5CompressQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def sha1WireState {P : Nat} (x : Assignment P) (state : Fin 5 → Fin 32 → Fin P) : Sha1Registers :=
  ⟨hashFlatWord 32 (fun i => x (state 0 i)),hashFlatWord 32 (fun i => x (state 1 i)),
   hashFlatWord 32 (fun i => x (state 2 i)),hashFlatWord 32 (fun i => x (state 3 i)),
   hashFlatWord 32 (fun i => x (state 4 i))⟩

def sha256WireState {P : Nat} (x : Assignment P) (state : Fin 8 → Fin 32 → Fin P) : Sha256Registers :=
  ⟨hashFlatWord 32 (fun i => x (state 0 i)),hashFlatWord 32 (fun i => x (state 1 i)),
   hashFlatWord 32 (fun i => x (state 2 i)),hashFlatWord 32 (fun i => x (state 3 i)),
   hashFlatWord 32 (fun i => x (state 4 i)),hashFlatWord 32 (fun i => x (state 5 i)),
   hashFlatWord 32 (fun i => x (state 6 i)),hashFlatWord 32 (fun i => x (state 7 i))⟩

theorem sha_rotate_left_wires_eval {P : Nat} (s : Nat) (hs : s < 32)
    (input : Fin 32 → Fin P) (x : Assignment P) :
    hashFlatWord 32 (fun i => x (input (hashRotateBitIndex 32 s hs i))) =
      (hashFlatWord 32 (fun i => x (input i))).rotateLeft s := by
  have hb : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  rw [hb _ ⟨i,hi⟩, hash_word_rotate_bit 32 s hs _ ⟨i,hi⟩, hb]

def shaRoundExternal {P H : Nat} (wire : Fin 32 → Fin P) : Fin 32 → Fin ((P+H)+32) :=
  fun i => inputIndex (P+H) 32 (inputIndex P H (wire i))

def shaRoundInternal (P H : Nat) (wire : Fin 32 → Fin H) : Fin 32 → Fin ((P+H)+32) :=
  fun i => inputIndex (P+H) 32 (auxIndex P H (wire i))

def sha1FunctionConstraint {P : Nat} (round : Nat) (b c d out : Fin 32 → Fin P) : CompiledConstraint P :=
  if round ≤ 19 then shaChoiceWordConstraint b c d out
  else if round ≤ 39 then md5FunctionWordConstraint .h b c d out
  else if round ≤ 59 then shaMajorityWordConstraint b c d out
  else md5FunctionWordConstraint .h b c d out

theorem sha1_function_constraint_relation {P : Nat} (round : Nat) (b c d out : Fin 32 → Fin P)
    (x : Assignment P) :
    (sha1FunctionConstraint round b c d out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = sha1FipsFunction round
        (hashFlatWord 32 (fun i => x (b i))) (hashFlatWord 32 (fun i => x (c i)))
        (hashFlatWord 32 (fun i => x (d i))) := by
  by_cases h19 : round ≤ 19 <;> by_cases h39 : round ≤ 39 <;> by_cases h59 : round ≤ 59
  all_goals simp only [sha1FunctionConstraint,sha1FipsFunction,h19,h39,h59,↓reduceIte,
    shaChoiceWordConstraint,shaMajorityWordConstraint,md5FunctionWordConstraint,md5ReferenceFunction]

def sha1RoundConstraints {P : Nat} (b6 : Bool) (round : Nat)
    (state : Fin 5 → Fin 32 → Fin P) (message out : Fin 32 → Fin P) :
    List (CompiledConstraint ((P+32)+32)) :=
  [sha1FunctionConstraint round (shaRoundExternal (state 1)) (shaRoundExternal (state 2))
      (shaRoundExternal (state 3)) (shaRoundInternal P 32 (fun i => i)),
   md5WordAdditionConstraint b6 5 3 (by decide) (by decide)
      (Fin.cases (fun i => shaRoundExternal (state 0) (hashRotateBitIndex 32 5 (by decide) i))
        (Fin.cases (shaRoundInternal P 32 (fun i => i))
          (Fin.cases (shaRoundExternal (state 4))
            (Fin.cases (auxIndex (P+32) 32) (fun _ => shaRoundExternal message)))))
      (shaRoundExternal out)]

theorem sha1_round_internal_witnesses {P : Nat} (b6 : Bool) (round : Nat) (key : ShaWord)
    (state : Fin 5 → Fin 32 → Fin P) (message out : Fin 32 → Fin P) (x : Assignment P) :
    (∃ r : Assignment 32, ∀ q ∈ sha1RoundConstraints b6 round state message out,
      q.relation (joinAssignment (joinAssignment x r) (hashWordBits 32 key))) ↔
      hashFlatWord 32 (fun i => x (out i)) =
        (sha1FipsStep round key (hashFlatWord 32 (fun i => x (message i))) (sha1WireState x state)).a := by
  simp only [sha1RoundConstraints,List.forall_mem_cons,
    sha1_function_constraint_relation,md5_word_addition_relation,hashWordSum,
    Fin.cases_zero,Fin.cases_succ,shaRoundExternal,shaRoundInternal,
    joinAssignment_input,joinAssignment_aux,hash_word_bits_flat_word,sha_rotate_left_wires_eval]
  simp
  constructor
  · rintro ⟨r,hf,ha⟩
    rw [hf] at ha
    simpa [sha1FipsStep,sha1WireState,BitVec.add_assoc] using ha.symm
  · intro h
    let f := sha1FipsFunction round (sha1WireState x state).b (sha1WireState x state).c
      (sha1WireState x state).d
    refine ⟨hashWordBits 32 f,?_,?_⟩
    · simp only [hash_word_bits_flat_word]
      rfl
    · simp only [hash_word_bits_flat_word]
      simpa [sha1FipsStep,sha1WireState,BitVec.add_assoc,f] using h.symm

def sha1RoundWordQubo {P : Nat} (b6 : Bool) (round : Nat) (key : ShaWord)
    (state : Fin 5 → Fin 32 → Fin P) (message out : Fin 32 → Fin P) :
    Quadratic (P+(32+constraintFamilyAuxiliaryCount (sha1RoundConstraints b6 round state message out))) :=
  existentialPrimaryQubo P 32 _ (restrictPrimaryQubo (P+32) 32 _ (hashWordBits 32 key)
    (constraintFamilyQubo (sha1RoundConstraints b6 round state message out)))

theorem sha1_round_word_qubo_encodes {P : Nat} (b6 : Bool) (round : Nat) (key : ShaWord)
    (state : Fin 5 → Fin 32 → Fin P) (message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (32+constraintFamilyAuxiliaryCount (sha1RoundConstraints b6 round state message out))) =>
        (sha1RoundWordQubo b6 round key state message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        (sha1FipsStep round key (hashFlatWord 32 (fun i => x (message i))) (sha1WireState x state)).a) := by
  have he := constraint_family_encodes (sha1RoundConstraints b6 round state message out)
  have hr := restrict_primary_encodes (P+32) 32 _ (hashWordBits 32 key) _ _ he
  have hh := existential_primary_encodes P 32 _ _ _ hr
  exact ⟨hh.nonnegative,fun x => (hh.zero_iff x).trans
    (sha1_round_internal_witnesses b6 round key state message out x)⟩

def sha1RoundWordConstraint {P : Nat} (b6 : Bool) (round : Nat) (key : ShaWord)
    (state : Fin 5 → Fin 32 → Fin P) (message out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 32+constraintFamilyAuxiliaryCount (sha1RoundConstraints b6 round state message out)
  qubo := sha1RoundWordQubo b6 round key state message out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    (sha1FipsStep round key (hashFlatWord 32 (fun i => x (message i))) (sha1WireState x state)).a
  certificate := sha1_round_word_qubo_encodes b6 round key state message out

def sha256RoundConstraints {P : Nat} (b6 : Bool) (state : Fin 8 → Fin 32 → Fin P)
    (message outA outE : Fin 32 → Fin P) : List (CompiledConstraint ((P+128)+32)) :=
  [sha256SigmaWordConstraint .big1 (shaRoundExternal (state 4)) (shaRoundInternal P 128 (md5FourWordIndex 0)),
   shaChoiceWordConstraint (shaRoundExternal (state 4)) (shaRoundExternal (state 5))
      (shaRoundExternal (state 6)) (shaRoundInternal P 128 (md5FourWordIndex 1)),
   sha256SigmaWordConstraint .big0 (shaRoundExternal (state 0)) (shaRoundInternal P 128 (md5FourWordIndex 2)),
   shaMajorityWordConstraint (shaRoundExternal (state 0)) (shaRoundExternal (state 1))
      (shaRoundExternal (state 2)) (shaRoundInternal P 128 (md5FourWordIndex 3)),
   md5WordAdditionConstraint b6 7 3 (by decide) (by decide)
      (Fin.cases (shaRoundExternal (state 7))
        (Fin.cases (shaRoundInternal P 128 (md5FourWordIndex 0))
          (Fin.cases (shaRoundInternal P 128 (md5FourWordIndex 1))
            (Fin.cases (auxIndex (P+128) 32)
              (Fin.cases (shaRoundExternal message)
                (Fin.cases (shaRoundInternal P 128 (md5FourWordIndex 2))
                  (fun _ => shaRoundInternal P 128 (md5FourWordIndex 3)))))))) (shaRoundExternal outA),
   md5WordAdditionConstraint b6 6 3 (by decide) (by decide)
      (Fin.cases (shaRoundExternal (state 3))
        (Fin.cases (shaRoundExternal (state 7))
          (Fin.cases (shaRoundInternal P 128 (md5FourWordIndex 0))
            (Fin.cases (shaRoundInternal P 128 (md5FourWordIndex 1))
              (Fin.cases (auxIndex (P+128) 32) (fun _ => shaRoundExternal message))))))
      (shaRoundExternal outE)]

theorem sha256_round_internal_witnesses {P : Nat} (b6 : Bool) (key : ShaWord)
    (state : Fin 8 → Fin 32 → Fin P) (message outA outE : Fin 32 → Fin P) (x : Assignment P) :
    (∃ r : Assignment 128, ∀ q ∈ sha256RoundConstraints b6 state message outA outE,
      q.relation (joinAssignment (joinAssignment x r) (hashWordBits 32 key))) ↔
      hashFlatWord 32 (fun i => x (outA i)) =
        (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).a ∧
      hashFlatWord 32 (fun i => x (outE i)) =
        (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).e := by
  simp only [sha256RoundConstraints,List.forall_mem_cons,
    sha256SigmaWordConstraint,sha256SigmaSpec,shaChoiceWordConstraint,shaMajorityWordConstraint,
    md5_word_addition_relation,hashWordSum,Fin.cases_zero,Fin.cases_succ,
    shaRoundExternal,shaRoundInternal,joinAssignment_input,joinAssignment_aux,hash_word_bits_flat_word]
  simp
  constructor
  · rintro ⟨r,h0,h1,h2,h3,ha,he⟩
    rw [h0,h1,h2,h3] at ha
    rw [h0,h1] at he
    constructor
    · simpa [sha256FipsStep,sha256FipsT1,sha256WireState,BitVec.add_assoc] using ha.symm
    · simpa [sha256FipsStep,sha256FipsT1,sha256WireState,BitVec.add_assoc] using he.symm
  · rintro ⟨ha,he⟩
    let st := sha256WireState x state
    let words : Fin 4 → ShaWord := Fin.cases (sha256FipsBig1 st.e)
      (Fin.cases (shaFipsChoice st.e st.f st.g)
        (Fin.cases (sha256FipsBig0 st.a) (fun _ => shaFipsMajority st.a st.b st.c)))
    have w0 : words 0 = sha256FipsBig1 st.e := rfl
    have w1 : words 1 = shaFipsChoice st.e st.f st.g := rfl
    have w2 : words 2 = sha256FipsBig0 st.a := rfl
    have w3 : words 3 = shaFipsMajority st.a st.b st.c := rfl
    refine ⟨md5FourWordBits words,?_,?_,?_,?_,?_,?_⟩
    · simp only [md5_four_word_bits_word]
      rfl
    · simp only [md5_four_word_bits_word]
      rfl
    · simp only [md5_four_word_bits_word]
      rfl
    · simp only [md5_four_word_bits_word]
      rfl
    · simp only [md5_four_word_bits_word,w0,w1,w2,w3]
      simpa [sha256FipsStep,sha256FipsT1,sha256WireState,BitVec.add_assoc,st] using ha.symm
    · simp only [md5_four_word_bits_word,w0,w1]
      simpa [sha256FipsStep,sha256FipsT1,sha256WireState,BitVec.add_assoc,st] using he.symm

def sha256RoundWordQubo {P : Nat} (b6 : Bool) (key : ShaWord)
    (state : Fin 8 → Fin 32 → Fin P) (message outA outE : Fin 32 → Fin P) :
    Quadratic (P+(128+constraintFamilyAuxiliaryCount (sha256RoundConstraints b6 state message outA outE))) :=
  existentialPrimaryQubo P 128 _ (restrictPrimaryQubo (P+128) 32 _ (hashWordBits 32 key)
    (constraintFamilyQubo (sha256RoundConstraints b6 state message outA outE)))

theorem sha256_round_word_qubo_encodes {P : Nat} (b6 : Bool) (key : ShaWord)
    (state : Fin 8 → Fin 32 → Fin P) (message outA outE : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (128+constraintFamilyAuxiliaryCount (sha256RoundConstraints b6 state message outA outE))) =>
        (sha256RoundWordQubo b6 key state message outA outE).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (outA i)) =
          (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).a ∧
        hashFlatWord 32 (fun i => x (outE i)) =
          (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).e) := by
  have he := constraint_family_encodes (sha256RoundConstraints b6 state message outA outE)
  have hr := restrict_primary_encodes (P+128) 32 _ (hashWordBits 32 key) _ _ he
  have hh := existential_primary_encodes P 128 _ _ _ hr
  exact ⟨hh.nonnegative,fun x => (hh.zero_iff x).trans
    (sha256_round_internal_witnesses b6 key state message outA outE x)⟩

def sha256RoundWordConstraint {P : Nat} (b6 : Bool) (key : ShaWord)
    (state : Fin 8 → Fin 32 → Fin P) (message outA outE : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 128+constraintFamilyAuxiliaryCount (sha256RoundConstraints b6 state message outA outE)
  qubo := sha256RoundWordQubo b6 key state message outA outE
  relation := fun x => hashFlatWord 32 (fun i => x (outA i)) =
      (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).a ∧
    hashFlatWord 32 (fun i => x (outE i)) =
      (sha256FipsStep key (hashFlatWord 32 (fun i => x (message i))) (sha256WireState x state)).e
  certificate := sha256_round_word_qubo_encodes b6 key state message outA outE

end CryptoQUBO
