module
public import CryptoQUBO.AesKeyWordQubo
public import CryptoQUBO.AesSourceKeyExpansion
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesWordTripleTransformGraph (f : Assignment 32 → Assignment 32)
    (v : Assignment 96) : Prop :=
  aesWordTripleOutput v=aesSourceWordXor (aesWordTripleRight v) (f (aesWordTripleLeft v))

theorem aes_word_triple_transform_graph_join (f : Assignment 32 → Assignment 32)
    (x y z : Assignment 32) :
    aesWordTripleTransformGraph f (joinAssignment (joinAssignment x y) z) ↔
      z=aesSourceWordXor y (f x) := by
  have hl : aesWordTripleLeft (joinAssignment (joinAssignment x y) z)=x := by
    funext i
    change joinAssignment (joinAssignment x y) z
      (inputIndex 64 32 (inputIndex 32 32 i))=x i
    rw [joinAssignment_input,joinAssignment_input]
  have hr : aesWordTripleRight (joinAssignment (joinAssignment x y) z)=y := by
    funext i
    change joinAssignment (joinAssignment x y) z
      (inputIndex 64 32 (auxIndex 32 32 i))=y i
    rw [joinAssignment_input,joinAssignment_aux]
  have ho : aesWordTripleOutput (joinAssignment (joinAssignment x y) z)=z := by
    funext i
    exact joinAssignment_aux (joinAssignment x y) z i
  rw [aesWordTripleTransformGraph,hl,hr,ho]

theorem aes_word_triple_transform_qubo_encodes_logical {a : Nat}
    (q : Quadratic (96+a)) (f : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (words : Assignment 32 × Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s))
      (fun words => words.2.2=aesSourceWordXor words.2.1 (f words.1))) :
    Encodes (fun (v : Assignment 96) (s : Assignment a) =>
      q.eval (joinAssignment v s)) (aesWordTripleTransformGraph f) := by
  refine ⟨?_,?_⟩
  · intro v s
    have h := he.nonnegative (aesWordTripleLeft v,aesWordTripleRight v,aesWordTripleOutput v) s
    simpa only [aes_word_triple_reconstruct] using h
  · intro v
    have h := he.zero_iff (aesWordTripleLeft v,aesWordTripleRight v,aesWordTripleOutput v)
    simpa only [aes_word_triple_reconstruct,aesWordTripleTransformGraph] using h

def aesKeyTransformedWordConstraint {a : Nat} (q : Quadratic (64+a))
    (f : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=f words.1)) : CompiledConstraint 96 where
  auxiliaryCount := 32+(a+32)
  qubo := aesKeyWordFlatQubo q
  relation := aesWordTripleTransformGraph f
  certificate := aes_word_triple_transform_qubo_encodes_logical _ _
    (aes_key_word_flat_qubo_encodes q f he)

theorem aes_source_word_xor_comm (x y : Assignment 32) :
    aesSourceWordXor x y=aesSourceWordXor y x := by
  funext i
  exact Bool.xor_comm (x i) (y i)

theorem aes_key_plain_word_qubo_encodes :
    Encodes (fun (v : Assignment 96) (s : Assignment 32) =>
      aesWordXorQubo.eval (joinAssignment v s))
      (aesWordTripleTransformGraph id) := by
  have he := aes_word_xor_qubo_encodes_logical
  refine ⟨he.nonnegative,?_⟩
  intro v
  rw [he.zero_iff]
  simp only [aesWordTripleXorGraph,aesWordTripleTransformGraph,id_eq]
  rw [aes_source_word_xor_comm]

def aesKeyPlainWordConstraint : CompiledConstraint 96 where
  auxiliaryCount := 32
  qubo := aesWordXorQubo
  relation := aesWordTripleTransformGraph id
  certificate := aes_key_plain_word_qubo_encodes

def aesSubWordWriteQubo {a : Nat} (q : Quadratic (16+a)) :
    Quadratic (96+(32+(a*4+32))) :=
  aesKeyWordFlatQubo (aesWordSboxQubo q)

theorem aes_sub_word_write_qubo_encodes_bits {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32 × Assignment 32)
        (s : Assignment (32+(a*4+32))) =>
        (aesSubWordWriteQubo q).eval
          (joinAssignment (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s))
      (fun words => words.2.2=aesSourceWordXor words.2.1 (aesSourceSubWord words.1)) := by
  apply aes_key_word_flat_qubo_encodes (aesWordSboxQubo q) aesSourceSubWord
  simpa only [aes_word_sbox_bits_source_sub_word] using aes_word_sbox_qubo_encodes_bits q _ he

theorem aes_sub_word_write_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (96+(32+(a*4+32)))) :
    0≤(aesSubWordWriteQubo q).eval z :=
  aes_key_word_flat_qubo_global_nonnegative (aesWordSboxQubo q)
    (aes_word_sbox_qubo_global_nonnegative q hn) z

def aesRotRconWordWriteQubo {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) :
    Quadratic (96+(32+(a*4+32))) :=
  aesKeyWordFlatQubo (aesRotSubConstantQubo q c)

theorem aes_rot_rcon_word_write_qubo_encodes_bits {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32 × Assignment 32)
        (s : Assignment (32+(a*4+32))) =>
        (aesRotRconWordWriteQubo q c).eval
          (joinAssignment (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s))
      (fun words => words.2.2=aesSourceWordXor words.2.1
        (aesSourceWordXor (aesSourceRotSubWord words.1) c)) :=
  aes_key_word_flat_qubo_encodes (aesRotSubConstantQubo q c)
    (fun previous => aesSourceWordXor (aesSourceRotSubWord previous) c)
    (aes_rot_sub_constant_qubo_encodes_bits q c he)

theorem aes_rot_rcon_word_write_qubo_global_nonnegative {a : Nat}
    (q : Quadratic (16+a)) (c : Assignment 32) (hn : ∀ z, 0≤q.eval z)
    (z : Assignment (96+(32+(a*4+32)))) :
    0≤(aesRotRconWordWriteQubo q c).eval z :=
  aes_key_word_flat_qubo_global_nonnegative (aesRotSubConstantQubo q c)
    (aes_rot_sub_constant_qubo_global_nonnegative q c hn) z

def aesKeySubWordConstraint {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) : CompiledConstraint 96 :=
  aesKeyTransformedWordConstraint (aesWordSboxQubo q) aesSourceSubWord
    (by simpa only [aes_word_sbox_bits_source_sub_word] using aes_word_sbox_qubo_encodes_bits q _ he)

def aesKeyRotRconWordConstraint {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) : CompiledConstraint 96 :=
  aesKeyTransformedWordConstraint (aesRotSubConstantQubo q c)
    (fun previous => aesSourceWordXor (aesSourceRotSubWord previous) c)
    (aes_rot_sub_constant_qubo_encodes_bits q c he)

def aesKeyGeneratedWordConstraint {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (i : Nat) : CompiledConstraint 96 :=
  if i%aesKeyWords size=0 then
    aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (i/aesKeyWords size)) he
  else if 6<aesKeyWords size ∧ i%aesKeyWords size=4 then
    aesKeySubWordConstraint q he
  else aesKeyPlainWordConstraint

theorem aes_key_generated_word_constraint_relation {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (i : Nat) (v : Assignment 96) :
    (aesKeyGeneratedWordConstraint q he size i).relation v ↔
      aesWordTripleOutput v=aesSourceWordXor (aesWordTripleRight v)
        (aesSourceKeyExpansionTemp size i (aesWordTripleLeft v)) := by
  by_cases h0 : i%aesKeyWords size=0
  · simp only [aesKeyGeneratedWordConstraint,ite_eq_left h0,aesKeyRotRconWordConstraint,
      aesKeyTransformedWordConstraint,aesWordTripleTransformGraph,
      aesSourceKeyExpansionTemp]
  · by_cases h4 : 6<aesKeyWords size ∧ i%aesKeyWords size=4
    · simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_left h4,
        aesKeySubWordConstraint,aesKeyTransformedWordConstraint,aesWordTripleTransformGraph,
        aesSourceKeyExpansionTemp]
    · simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_right h4,
        aesKeyPlainWordConstraint,aesWordTripleTransformGraph,id_eq,aesSourceKeyExpansionTemp]

theorem aes_key_generated_word_constraint_auxiliary_count {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (i : Nat) :
    (aesKeyGeneratedWordConstraint q he size i).auxiliaryCount =
      if i%aesKeyWords size=0 ∨ (6<aesKeyWords size ∧ i%aesKeyWords size=4)
      then 32+(a*4+32) else 32 := by
  by_cases h0 : i%aesKeyWords size=0
  · simp [aesKeyGeneratedWordConstraint,h0,aesKeyRotRconWordConstraint,aesKeyTransformedWordConstraint]
  · by_cases h4 : 6<aesKeyWords size ∧ i%aesKeyWords size=4
    · simp [aesKeyGeneratedWordConstraint,h4,aesKeySubWordConstraint,aesKeyTransformedWordConstraint]
    · simp [aesKeyGeneratedWordConstraint,h0,h4,aesKeyPlainWordConstraint]

theorem aes_key_generated_word_constraint_join {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (i : Nat) (previous base output : Assignment 32) :
    (aesKeyGeneratedWordConstraint q he size i).relation
      (joinAssignment (joinAssignment previous base) output) ↔
      output=aesSourceWordXor base (aesSourceKeyExpansionTemp size i previous) := by
  by_cases h0 : i%aesKeyWords size=0
  · simp only [aesKeyGeneratedWordConstraint,ite_eq_left h0,aesKeyRotRconWordConstraint,
      aesKeyTransformedWordConstraint,aes_word_triple_transform_graph_join,
      aesSourceKeyExpansionTemp]
  · by_cases h4 : 6<aesKeyWords size ∧ i%aesKeyWords size=4
    · simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_left h4,
        aesKeySubWordConstraint,aesKeyTransformedWordConstraint,
        aes_word_triple_transform_graph_join,aesSourceKeyExpansionTemp]
    · simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_right h4,
        aesKeyPlainWordConstraint,aes_word_triple_transform_graph_join,id_eq,
        aesSourceKeyExpansionTemp]

end CryptoQUBO
