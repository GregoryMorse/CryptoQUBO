module
public import CryptoQUBO.AesGenericWordSboxQubo
public import CryptoQUBO.AesWordXorQubo
public import CryptoQUBO.AesGenericWordOutputFlipQubo
public import CryptoQUBO.QuboSharedComposition
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesWordPairInput (v : Assignment 64) : Assignment 32 :=
  fun i => v (inputIndex 32 32 i)
def aesWordPairOutput (v : Assignment 64) : Assignment 32 :=
  fun i => v (auxIndex 32 32 i)
def aesWordPairGraph (f : Assignment 32 → Assignment 32) (v : Assignment 64) : Prop :=
  aesWordPairOutput v=f (aesWordPairInput v)

theorem aes_word_pair_graph_join (f : Assignment 32 → Assignment 32)
    (x y : Assignment 32) :
    aesWordPairGraph f (joinAssignment x y) ↔ y=f x := by
  have hi : aesWordPairInput (joinAssignment x y)=x := by
    funext i
    exact joinAssignment_input x y i
  have ho : aesWordPairOutput (joinAssignment x y)=y := by
    funext i
    exact joinAssignment_aux x y i
  rw [aesWordPairGraph,hi,ho]

theorem aes_word_pair_qubo_encodes_logical {a : Nat} (q : Quadratic (64+a))
    (f : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=f xy.1)) :
    Encodes (fun (v : Assignment 64) (s : Assignment a) =>
      q.eval (joinAssignment v s)) (aesWordPairGraph f) := by
  have hs (v : Assignment 64) :
      joinAssignment (aesWordPairInput v) (aesWordPairOutput v)=v :=
    join_assignment_split 32 32 v
  refine ⟨?_,?_⟩
  · intro v s
    have h := he.nonnegative (aesWordPairInput v,aesWordPairOutput v) s
    simpa only [hs v] using h
  · intro v
    have h := he.zero_iff (aesWordPairInput v,aesWordPairOutput v)
    simpa only [hs v,aesWordPairGraph] using h

def aesWordTripleLeft (v : Assignment 96) : Assignment 32 :=
  fun i => v (inputIndex 64 32 (inputIndex 32 32 i))
def aesWordTripleRight (v : Assignment 96) : Assignment 32 :=
  fun i => v (inputIndex 64 32 (auxIndex 32 32 i))
def aesWordTripleOutput (v : Assignment 96) : Assignment 32 :=
  fun i => v (auxIndex 64 32 i)
def aesWordTripleXorGraph (v : Assignment 96) : Prop :=
  aesWordTripleOutput v=aesSourceWordXor (aesWordTripleLeft v) (aesWordTripleRight v)

theorem aes_word_triple_reconstruct (v : Assignment 96) :
    joinAssignment (joinAssignment (aesWordTripleLeft v) (aesWordTripleRight v))
      (aesWordTripleOutput v)=v := by
  have hp : joinAssignment (aesWordTripleLeft v) (aesWordTripleRight v)=
      (fun i => v (inputIndex 64 32 i)) :=
    join_assignment_split 32 32 (fun i => v (inputIndex 64 32 i))
  rw [hp]
  exact join_assignment_split 64 32 v

theorem aes_word_triple_xor_graph_join (x y z : Assignment 32) :
    aesWordTripleXorGraph (joinAssignment (joinAssignment x y) z) ↔
      z=aesSourceWordXor x y := by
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
  rw [aesWordTripleXorGraph,hl,hr,ho]

theorem aes_word_xor_qubo_encodes_logical :
    Encodes (fun (v : Assignment 96) (s : Assignment 32) =>
      aesWordXorQubo.eval (joinAssignment v s)) aesWordTripleXorGraph := by
  refine ⟨?_,?_⟩
  · intro v s
    have h := aes_word_xor_qubo_encodes_bits.nonnegative
      (aesWordTripleLeft v,aesWordTripleRight v,aesWordTripleOutput v) s
    simpa only [aes_word_triple_reconstruct] using h
  · intro v
    have h := aes_word_xor_qubo_encodes_bits.zero_iff
      (aesWordTripleLeft v,aesWordTripleRight v,aesWordTripleOutput v)
    simpa only [aes_word_triple_reconstruct,aesWordTripleXorGraph] using h

def aesKeyWordTempWires : Fin 64 → Fin 128 :=
  fun i => if hi : i.val<32 then
    inputIndex 96 32 (inputIndex 64 32 (inputIndex 32 32 ⟨i.val,hi⟩))
  else auxIndex 96 32 ⟨i.val-32,by have h := i.isLt; omega⟩
def aesKeyWordXorWires : Fin 96 → Fin 128 :=
  fun i => if hi : i.val<32 then
    inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 ⟨i.val,hi⟩))
  else if hj : i.val<64 then auxIndex 96 32 ⟨i.val-32,by omega⟩
  else inputIndex 96 32 (auxIndex 64 32 ⟨i.val-64,by have h := i.isLt; omega⟩)
def aesKeyWordLogicalAssignment (previous base output temp : Assignment 32) : Assignment 128 :=
  joinAssignment (joinAssignment (joinAssignment previous base) output) temp

theorem aes_key_word_temp_wires_assignment (previous base output temp : Assignment 32) :
    (fun i => aesKeyWordLogicalAssignment previous base output temp (aesKeyWordTempWires i))=
      joinAssignment previous temp := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesKeyWordTempWires,dite_eq_left hi,aesKeyWordLogicalAssignment,
      joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [aesKeyWordTempWires,dite_eq_right hi,aesKeyWordLogicalAssignment,
      joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi]

theorem aes_key_word_xor_wires_assignment (previous base output temp : Assignment 32) :
    (fun i => aesKeyWordLogicalAssignment previous base output temp (aesKeyWordXorWires i))=
      joinAssignment (joinAssignment base temp) output := by
  funext i
  by_cases hi : i.val<32
  · have hj : i.val<64 := by omega
    simp only [aesKeyWordXorWires,dite_eq_left hi,aesKeyWordLogicalAssignment,
      joinAssignment_input,joinAssignment_aux]
    simp only [joinAssignment,dite_eq_left hj,dite_eq_left hi]
  · by_cases hj : i.val<64
    · simp only [aesKeyWordXorWires,dite_eq_right hi,dite_eq_left hj,
        aesKeyWordLogicalAssignment,joinAssignment_aux]
      simp only [joinAssignment,dite_eq_left hj,dite_eq_right hi]
    · simp only [aesKeyWordXorWires,dite_eq_right hi,dite_eq_right hj,
        aesKeyWordLogicalAssignment,joinAssignment_input,joinAssignment_aux]
      simp only [joinAssignment,dite_eq_right hj]

def aesKeyWordCoreQubo {a : Nat} (q : Quadratic (64+a)) :
    Quadratic (128+(a+32)) :=
  quboSharedPair
    (quboLiftQubo (n:=128) (k:=64) (a:=a) aesKeyWordTempWires q)
    (quboLiftQubo (n:=128) (k:=96) (a:=32) aesKeyWordXorWires aesWordXorQubo)

theorem aes_key_word_core_qubo_encodes {a : Nat} (q : Quadratic (64+a))
    (f : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=f xy.1)) :
    Encodes
      (fun (v : Assignment 128) (s : Assignment (a+32)) =>
        (aesKeyWordCoreQubo q).eval (joinAssignment v s))
      (fun v => aesWordPairGraph f (fun i => v (aesKeyWordTempWires i)) ∧
        aesWordTripleXorGraph (fun i => v (aesKeyWordXorWires i))) := by
  have hp := qubo_lift_qubo_encodes (n:=128) (k:=64) (a:=a) aesKeyWordTempWires q
    (aesWordPairGraph f) (aes_word_pair_qubo_encodes_logical q f he)
  have hx := qubo_lift_qubo_encodes (n:=128) (k:=96) (a:=32) aesKeyWordXorWires
    aesWordXorQubo aesWordTripleXorGraph aes_word_xor_qubo_encodes_logical
  exact qubo_shared_pair_encodes _ _ _ _ hp hx

theorem aes_key_word_core_qubo_global_nonnegative {a : Nat} (q : Quadratic (64+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (128+(a+32))) :
    0≤(aesKeyWordCoreQubo q).eval z :=
  qubo_shared_pair_global_nonnegative (n:=128) (a:=a) (b:=32) _ _
    (qubo_lift_qubo_global_nonnegative (n:=128) (k:=64) (a:=a) aesKeyWordTempWires q hn)
    (qubo_lift_qubo_global_nonnegative (n:=128) (k:=96) (a:=32) aesKeyWordXorWires aesWordXorQubo
      aes_word_xor_qubo_global_nonnegative) z

def aesKeyWordFlatQubo {a : Nat} (q : Quadratic (64+a)) :
    Quadratic (96+(32+(a+32))) :=
  existentialPrimaryQubo 96 32 (a+32) (aesKeyWordCoreQubo q)

theorem aes_key_word_flat_qubo_encodes {a : Nat} (q : Quadratic (64+a))
    (f : Assignment 32 → Assignment 32)
    (he : Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=f xy.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32 × Assignment 32)
        (s : Assignment (32+(a+32))) =>
        (aesKeyWordFlatQubo q).eval
          (joinAssignment (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s))
      (fun words => words.2.2=aesSourceWordXor words.2.1 (f words.1)) := by
  have hc := aes_key_word_core_qubo_encodes q f he
  have hf := existential_primary_encodes 96 32 (a+32) _ _ hc
  refine ⟨fun words s => hf.nonnegative
    (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s,?_⟩
  intro words
  have hz := hf.zero_iff (joinAssignment (joinAssignment words.1 words.2.1) words.2.2)
  change (∃ s, _) ↔ _
  rw [aesKeyWordFlatQubo,hz]
  change (∃ temp : Assignment 32,
    aesWordPairGraph f
      (fun i => aesKeyWordLogicalAssignment words.1 words.2.1 words.2.2 temp (aesKeyWordTempWires i)) ∧
    aesWordTripleXorGraph
      (fun i => aesKeyWordLogicalAssignment words.1 words.2.1 words.2.2 temp (aesKeyWordXorWires i))) ↔ _
  simp only [aes_key_word_temp_wires_assignment,aes_key_word_xor_wires_assignment,
    aes_word_pair_graph_join,aes_word_triple_xor_graph_join]
  constructor
  · rintro ⟨temp,ht,hout⟩
    rw [ht] at hout
    exact hout
  · intro h
    exact ⟨f words.1,rfl,h⟩

theorem aes_key_word_flat_qubo_global_nonnegative {a : Nat} (q : Quadratic (64+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (96+(32+(a+32)))) :
    0≤(aesKeyWordFlatQubo q).eval z := by
  rw [aesKeyWordFlatQubo,existentialPrimaryQubo,termsCompile_correct,
    reindex_terms_eval,quadratic_term_list_eval]
  exact aes_key_word_core_qubo_global_nonnegative q hn _

end CryptoQUBO
