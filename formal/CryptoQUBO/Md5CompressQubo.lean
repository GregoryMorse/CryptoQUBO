module
public import CryptoQUBO.Md5ProgramQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Four disjoint words, in register order, inside the hidden128-bit result. -/
def md5FourWordIndex : Fin 4 → Fin 32 → Fin 128 :=
  Fin.cases (inputIndex 32 96)
    (Fin.cases (fun i => auxIndex 32 96 (inputIndex 32 64 i))
      (Fin.cases (fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)))
        (fun _ i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)))))

def md5FourWordBits (words : Fin 4 → Md5Word) : Assignment 128 :=
  joinAssignment (hashWordBits 32 (words 0))
    (joinAssignment (hashWordBits 32 (words 1))
      (joinAssignment (hashWordBits 32 (words 2)) (hashWordBits 32 (words 3))))

theorem md5_four_word_bits_word (words : Fin 4 → Md5Word) (j : Fin 4) :
    hashFlatWord 32 (fun i => md5FourWordBits words (md5FourWordIndex j i)) = words j := by
  have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases hj with rfl | rfl | rfl | rfl
  · have hi : md5FourWordIndex (0 : Fin 4) = inputIndex 32 96 := rfl
    simp only [hi, md5FourWordBits, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (1 : Fin 4) =
        fun i => auxIndex 32 96 (inputIndex 32 64 i) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (2 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (3 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, hash_word_bits_flat_word]

/-- The actual64-step QUBO and four actual modular additions have disjoint local
auxiliaries. Primary input/output aliases are unrestricted. -/
def md5CompressConstraints {P : Nat} (b6 : Bool)
    (input : Fin 4 → Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (out : Fin 4 → Fin 32 → Fin P) : List (CompiledConstraint (P+128)) :=
  md5ProgramConstraint b6
    (fun i => inputIndex P 128 (input 0 i)) (fun i => inputIndex P 128 (input 1 i))
    (fun i => inputIndex P 128 (input 2 i)) (fun i => inputIndex P 128 (input 3 i))
    (fun j i => inputIndex P 128 (message j i))
    (fun i => auxIndex P 128 (md5FourWordIndex 0 i))
    (fun i => auxIndex P 128 (md5FourWordIndex 1 i))
    (fun i => auxIndex P 128 (md5FourWordIndex 2 i))
    (fun i => auxIndex P 128 (md5FourWordIndex 3 i)) ::
  List.ofFn (fun j : Fin 4 => md5WordAdditionConstraint b6 2 1 (by omega) (by decide)
    (Fin.cases (fun i => inputIndex P 128 (input j i))
      (fun _ i => auxIndex P 128 (md5FourWordIndex j i)))
    (fun i => inputIndex P 128 (out j i)))

def md5CompressRawConstraint {P : Nat} (b6 : Bool)
    (input : Fin 4 → Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 128 + constraintFamilyAuxiliaryCount (md5CompressConstraints b6 input message out)
  qubo := existentialPrimaryQubo P 128 _ (constraintFamilyQubo (md5CompressConstraints b6 input message out))
  relation := fun x => ∃ r : Assignment 128,
    ∀ c ∈ md5CompressConstraints b6 input message out, c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P 128 _ _ _
    (constraint_family_encodes (md5CompressConstraints b6 input message out))

/-- Complete feed-forward witnesses are constructed from the independent run;
no reverse/model/preimage premise is assumed. -/
theorem md5_compress_constraint_relation {P : Nat} (b6 : Bool)
    (input : Fin 4 → Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (out : Fin 4 → Fin 32 → Fin P) (x : Assignment P) :
    (md5CompressRawConstraint b6 input message out).relation x ↔
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCCompress (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
          (md5RunMessage x message) := by
  have ht : ∀ (a b : Fin 32 → Fin (P+128)),
      Fin.cases a (fun _ : Fin 1 => b) (1 : Fin 2) = b := fun _ _ => rfl
  change (∃ r : Assignment 128, ∀ c ∈ md5CompressConstraints b6 input message out,
    c.relation (joinAssignment x r)) ↔ _
  simp only [md5CompressConstraints, List.forall_mem_cons, constraint_family_of_fn_relation,
    md5ProgramConstraint, md5_word_addition_relation, hash_word_sum_two, Fin.cases_zero, ht]
  have hmsg : ∀ r : Assignment 128,
      md5RunMessage (joinAssignment x r) (fun j i => inputIndex P 128 (message j i)) =
        md5RunMessage x message := by
    intro r
    funext j
    change hashFlatWord 32 (fun i => joinAssignment x r (inputIndex P 128 (message j i))) =
      hashFlatWord 32 (fun i => x (message j i))
    simp only [joinAssignment_input]
  simp only [hmsg, md5RunRegisters, joinAssignment_input, joinAssignment_aux, md5RFCCompress]
  generalize href : md5ReferenceRun (md5RunMessage x message) md5RFCProgram
    (Md5Registers.mk (hashFlatWord 32 (fun i => x (input 0 i)))
      (hashFlatWord 32 (fun i => x (input 1 i)))
      (hashFlatWord 32 (fun i => x (input 2 i)))
      (hashFlatWord 32 (fun i => x (input 3 i)))) = result
  constructor
  · rintro ⟨r, hr, hs⟩
    have ha := congrArg Md5Registers.a hr
    have hb := congrArg Md5Registers.b hr
    have hc := congrArg Md5Registers.c hr
    have hd := congrArg Md5Registers.d hr
    dsimp only at ha hb hc hd
    have he : (fun j : Fin 4 => hashFlatWord 32 (fun i => x (out j i))) =
        (fun j : Fin 4 => hashFlatWord 32 (fun i => x (input j i)) +
          hashFlatWord 32 (fun i => r (md5FourWordIndex j i))) :=
      funext (fun j => (hs j).symm)
    have hh := congrArg (fun w : Fin 4 → Md5Word =>
      Md5Registers.mk (w 0) (w 1) (w 2) (w 3)) he
    simpa only [md5FeedForward, ha, hb, hc, hd] using hh
  · intro h
    have ha := congrArg Md5Registers.a h
    have hb := congrArg Md5Registers.b h
    have hc := congrArg Md5Registers.c h
    have hd := congrArg Md5Registers.d h
    dsimp only [md5FeedForward] at ha hb hc hd
    let words : Fin 4 → Md5Word := Fin.cases result.a
      (Fin.cases result.b (Fin.cases result.c (fun _ => result.d)))
    refine ⟨md5FourWordBits words, ?_, ?_⟩
    · simp only [md5_four_word_bits_word]
      rfl
    · intro j
      rw [md5_four_word_bits_word]
      have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
      rcases hj with rfl | rfl | rfl | rfl
      · exact ha.symm
      · exact hb.symm
      · exact hc.symm
      · exact hd.symm

/-- Both manuscript layouts encode independent MD5 compression, including all
four feed-forward additions and every existential internal/local/carry wire. -/
theorem md5_compress_qubo_encodes {P : Nat} (b6 : Bool)
    (input : Fin 4 → Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5CompressRawConstraint b6 input message out).auxiliaryCount) =>
        (md5CompressRawConstraint b6 input message out).qubo.eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCCompress (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
          (md5RunMessage x message)) := by
  have he := (md5CompressRawConstraint b6 input message out).certificate
  exact ⟨he.nonnegative, fun x => (he.zero_iff x).trans
    (md5_compress_constraint_relation b6 input message out x)⟩

def md5CompressConstraint {P : Nat} (b6 : Bool)
    (input : Fin 4 → Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5CompressRawConstraint b6 input message out).auxiliaryCount
  qubo := (md5CompressRawConstraint b6 input message out).qubo
  relation := fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
    md5RFCCompress (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
      (md5RunMessage x message)
  certificate := md5_compress_qubo_encodes b6 input message out

end CryptoQUBO
