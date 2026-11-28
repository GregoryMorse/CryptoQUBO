module
public import CryptoQUBO.ShaBlocksQubo
public import CryptoQUBO.ShaBitDigestBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Network-order input bits become LSB-indexed internal word wires. -/
def shaWireBlocks {P : Nat} (bits : List (Fin P)) (fallback : Fin P) :
    List (Fin 16 → Fin 32 → Fin P) :=
  List.ofFn (fun chunk : Fin (bits.length/512) => fun word : Fin 16 => fun bit : Fin 32 =>
    bits.getD (512*chunk.val+32*word.val+(31-bit.val)) fallback)

theorem sha_wire_blocks_eval {P : Nat} (bits : List (Fin P)) (fallback : Fin P)
    (x : Assignment P) :
    (shaWireBlocks bits fallback).map (md5RunMessage x) = shaBitBlocks (bits.map x) := by
  unfold shaWireBlocks shaBitBlocks
  apply List.ext_getElem
  · simp only [List.length_map, List.length_ofFn]
  · intro k hk hj
    have hchunk : k < bits.length/512 := by
      simpa only [List.length_map, List.length_ofFn] using hk
    simp only [List.getElem_map, List.getElem_ofFn]
    funext word
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    change (hashFlatWord 32 (fun j => x (bits.getD
      (512*k+32*word.val+(31-j.val)) fallback))).getLsbD i = _
    rw [show (hashFlatWord 32 (fun j => x (bits.getD
      (512*k+32*word.val+(31-j.val)) fallback))).getLsbD i =
        x (bits.getD (512*k+32*word.val+(31-i)) fallback) from
      congrFun (hash_flat_word_bits 32 _) ⟨i,hi⟩]
    rw [BitVec.getLsbD_eq_getMsbD]
    simp only [hi, decide_true, Bool.true_and]
    rw [sha_bits_vector_bit 32 _ (512*k+32*word.val) ⟨31-i,by omega⟩]
    have hw := word.isLt
    have hp : 512*k+32*word.val+(31-i) < bits.length := by omega
    have hp' : 512*k+32*word.val+(31-i) < (bits.map x).length := by
      simpa only [List.length_map] using hp
    simp only [List.getD, List.getElem?_eq_getElem hp, List.getElem?_eq_getElem hp',
      Option.getD_some, List.getElem_map]

def shaPaddingBits : Assignment 2 := fun i => decide (i.val = 1)

/-- Exact FIPS bit padding, including the big-endian 64-bit length suffix. -/
def shaPaddedWires {P : Nat} (message : List (Fin P)) : List (Fin (P+2)) :=
  message.map (inputIndex P 2) ++ [auxIndex P 2 1] ++
    List.replicate (md5ZeroBitCount message.length) (auxIndex P 2 0) ++
    (shaFipsLengthBits message.length).map
      (fun b => if b then auxIndex P 2 1 else auxIndex P 2 0)

theorem sha_padded_wires_eval {P : Nat} (message : List (Fin P)) (x : Assignment P) :
    (shaPaddedWires message).map (joinAssignment x shaPaddingBits) =
      shaFipsBitPadding (message.map x) := by
  have hc : ∀ b : Bool, joinAssignment x shaPaddingBits
      (if b then auxIndex P 2 1 else auxIndex P 2 0) = b := by
    intro b
    cases b <;> simp [joinAssignment_aux, shaPaddingBits]
  simp only [shaPaddedWires, List.map_append, List.map_map, List.map_cons,
    List.map_nil, List.map_replicate, Function.comp_def, joinAssignment_input,
    joinAssignment_aux, hc, shaPaddingBits, Fin.val_one, Fin.val_zero, decide_true]
  simp [shaFipsBitPadding]

def sha1PaddedChain {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  sha1InitialBlocksConstraint b6 (shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def sha1PaddedQubo {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1PaddedChain b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ shaPaddingBits (sha1PaddedChain b6 message out).qubo

/-- Padded-state relation; the FIPS message domain is retained at digest composition. -/
theorem sha1_padded_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PaddedChain b6 message out).auxiliaryCount) =>
      (sha1PaddedQubo b6 message out).eval (joinAssignment x s))
      (fun x => sha1WireState x out =
        sha1FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))) := by
  have he := restrict_primary_encodes P 2 _ shaPaddingBits _ _
    (sha1PaddedChain b6 message out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha1WireState (joinAssignment x shaPaddingBits)
      (fun j i => inputIndex P 2 (out j i)) = sha1WireState x out := by
    simp only [sha1WireState, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change sha1WireState (joinAssignment x shaPaddingBits) _ =
      sha1FipsBlocks ((shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0)).map
        (md5RunMessage (joinAssignment x shaPaddingBits))) ↔ _
    rw [hout, sha_wire_blocks_eval, sha_padded_wires_eval])

def sha1PaddedConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1PaddedChain b6 message out).auxiliaryCount
  qubo := sha1PaddedQubo b6 message out
  relation := fun x => sha1WireState x out =
    sha1FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))
  certificate := sha1_padded_qubo_encodes b6 message out

def sha256PaddedChain {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  sha256InitialBlocksConstraint b6 (shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def sha256PaddedQubo {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChain b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ shaPaddingBits (sha256PaddedChain b6 message out).qubo

/-- Padded-state relation; the FIPS message domain is retained at digest composition. -/
theorem sha256_padded_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChain b6 message out).auxiliaryCount) =>
      (sha256PaddedQubo b6 message out).eval (joinAssignment x s))
      (fun x => sha256WireState x out =
        sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))) := by
  have he := restrict_primary_encodes P 2 _ shaPaddingBits _ _
    (sha256PaddedChain b6 message out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha256WireState (joinAssignment x shaPaddingBits)
      (fun j i => inputIndex P 2 (out j i)) = sha256WireState x out := by
    simp only [sha256WireState, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change sha256WireState (joinAssignment x shaPaddingBits) _ =
      sha256FipsBlocks ((shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0)).map
        (md5RunMessage (joinAssignment x shaPaddingBits))) ↔ _
    rw [hout, sha_wire_blocks_eval, sha_padded_wires_eval])

def sha256PaddedConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256PaddedChain b6 message out).auxiliaryCount
  qubo := sha256PaddedQubo b6 message out
  relation := fun x => sha256WireState x out =
    sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))
  certificate := sha256_padded_qubo_encodes b6 message out

end CryptoQUBO
