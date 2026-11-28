module
public import CryptoQUBO.AesGenericRotWordSboxQubo
public import CryptoQUBO.SignedGeneralClause
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_source_word_xor_right_involution (x c : Assignment 32) :
    aesSourceWordXor (aesSourceWordXor x c) c=x := by
  funext i
  exact xor_complement_involution (x i) (c i)

def aesWordOutputFlipFlags (c : Assignment 32) : Assignment 64 :=
  joinAssignment (fun _ => false : Assignment 32) c

theorem aes_word_output_flip_join (x y c : Assignment 32) :
    clauseLiteralAssignment (aesWordOutputFlipFlags c) (joinAssignment x y)=
      joinAssignment x (aesSourceWordXor y c) := by
  funext i
  by_cases hi : i.val<32 <;>
    simp [clauseLiteralAssignment,aesWordOutputFlipFlags,aesSourceWordXor,joinAssignment,hi]

def aesWordOutputFlipQubo {a : Nat} (q : Quadratic (64+a)) (c : Assignment 32) :
    Quadratic (64+a) :=
  flipInputQubo 64 a (aesWordOutputFlipFlags c) q

theorem aes_word_output_flip_qubo_eval {a : Nat} (q : Quadratic (64+a))
    (x y c : Assignment 32) (s : Assignment a) :
    (aesWordOutputFlipQubo q c).eval (joinAssignment (joinAssignment x y) s)=
      q.eval (joinAssignment (joinAssignment x (aesSourceWordXor y c)) s) := by
  rw [aesWordOutputFlipQubo,flip_input_qubo_eval,aes_word_output_flip_join]

theorem aes_word_output_flip_qubo_global_nonnegative {a : Nat}
    (q : Quadratic (64+a)) (c : Assignment 32) (hn : ∀ z, 0≤q.eval z)
    (z : Assignment (64+a)) : 0≤(aesWordOutputFlipQubo q c).eval z := by
  let x : Assignment 64 := fun i => z (inputIndex 64 a i)
  let s : Assignment a := fun i => z (auxIndex 64 a i)
  have hp : joinAssignment x s=z := join_assignment_split 64 a z
  rw [←hp,aesWordOutputFlipQubo,flip_input_qubo_eval]
  exact hn _

theorem aes_word_output_flip_qubo_encodes {a : Nat} (q : Quadratic (64+a))
    (c : Assignment 32) (transform : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=transform words.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment a) =>
        (aesWordOutputFlipQubo q c).eval
          (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=aesSourceWordXor (transform words.1) c) := by
  refine ⟨?_,?_⟩
  · intro words s
    dsimp only
    rw [aes_word_output_flip_qubo_eval]
    exact he.nonnegative (words.1,aesSourceWordXor words.2 c) s
  · intro words
    simp only [aes_word_output_flip_qubo_eval]
    have h := he.zero_iff (words.1,aesSourceWordXor words.2 c)
    refine h.trans ?_
    constructor
    · intro hy
      have hc := congrArg (fun bits => aesSourceWordXor bits c) hy
      simpa only [aes_source_word_xor_right_involution] using hc
    · intro hy
      rw [hy,aes_source_word_xor_right_involution]

def aesRotSubConstantQubo {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) :
    Quadratic (64+a*4) :=
  aesWordOutputFlipQubo (aesRotWordSboxQubo q) c

theorem aes_rot_sub_constant_qubo_global_nonnegative {a : Nat}
    (q : Quadratic (16+a)) (c : Assignment 32) (hn : ∀ z, 0≤q.eval z)
    (z : Assignment (64+a*4)) : 0≤(aesRotSubConstantQubo q c).eval z :=
  aes_word_output_flip_qubo_global_nonnegative (aesRotWordSboxQubo q) c
    (aes_rot_word_sbox_qubo_global_nonnegative q hn) z

theorem aes_rot_sub_constant_qubo_encodes_bits {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment (a*4)) =>
        (aesRotSubConstantQubo q c).eval
          (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=aesSourceWordXor (aesSourceRotSubWord words.1) c) :=
  aes_word_output_flip_qubo_encodes (aesRotWordSboxQubo q) c aesSourceRotSubWord
    (aes_rot_word_subword_qubo_encodes_bits q he)

theorem aes_source_rot_sub_constant_assignment (word : AesWord) (j : Fin 10) :
    aesSourceWordXor (aesSourceRotSubWord (aesSourceWordAssignment word))
      (aesSourceRoundConstantBits j) =
        aesSourceWordAssignment (aesWordXor (aesSubWordReference (aesRotWordReference word))
          (aesRoundConstantWord (j.val+1))) := by
  have hc : aesSourceRoundConstantBits j=
      aesSourceWordAssignment (aesRoundConstantWord (j.val+1)) := by
    funext i
    exact aes_source_round_constant_bits j i
  rw [aes_source_rot_sub_word_assignment,hc,aes_source_word_xor_assignment]

end CryptoQUBO
