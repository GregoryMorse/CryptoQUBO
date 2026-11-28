module
public import CryptoQUBO.Md5PreimageQubo

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The proof-carrying block compiler and its exact all-state MD5 relation. -/
structure Md5PreimageComposition where
  blockChain : {P : Nat} → Bool → List (Fin 16 → Fin 32 → Fin P) →
    (Fin 4 → Fin 32 → Fin P) → (Fin 4 → Fin 32 → Fin P) → CompiledConstraint P
  block_relation : ∀ {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
      (input out : Fin 4 → Fin 32 → Fin P) (x : Assignment P),
    (blockChain b6 blocks input out).relation x ↔
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        (blocks.map (md5RunMessage x)).foldl md5RFCCompress
          (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
  restrict_encodes : ∀ (r k m : Nat) (fixed : Assignment k)
      (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop),
    Encodes (fun (x : Assignment (r+k)) (s : Assignment m) => q.eval (joinAssignment x s)) relation →
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed))

def md5InitialChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    CompiledConstraint (P+128) :=
  parts.blockChain b6
    (blocks.map (fun msg j i => inputIndex P 128 (msg j i)))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))
    (fun j i => inputIndex P 128 (out j i))

/-- Fold the complete RFC initialization vector. -/
def md5InitialBlocksQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Quadratic (P + (md5InitialChainWith parts b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ md5InitialBits (md5InitialChainWith parts b6 blocks out).qubo

theorem md5_initial_blocks_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5InitialChainWith parts b6 blocks out).auxiliaryCount) =>
        (md5InitialBlocksQuboWith parts b6 blocks out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (blocks.map (md5RunMessage x))) := by
  have he := parts.restrict_encodes P 128 _ md5InitialBits _ _
    (md5InitialChainWith parts b6 blocks out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x md5InitialBits)
        (fun j i => inputIndex P 128 (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    change hashFlatWord 32 (fun i => joinAssignment x md5InitialBits (inputIndex P 128 (msg j i))) =
      hashFlatWord 32 (fun i => x (msg j i))
    simp only [joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P 128 (msg j i))).map
      (md5RunMessage (joinAssignment x md5InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map, Function.comp_def, hmsg]
  have hiv : md5RunRegisters (joinAssignment x md5InitialBits)
      (fun i => auxIndex P 128 (md5FourWordIndex 0 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 1 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 2 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 3 i)) = md5RFCInitial := by
    simp only [md5RunRegisters, joinAssignment_aux, md5InitialBits, md5_four_word_bits_word]
    rfl
  have hout : md5RunRegisters (joinAssignment x md5InitialBits)
      (fun i => inputIndex P 128 (out 0 i)) (fun i => inputIndex P 128 (out 1 i))
      (fun i => inputIndex P 128 (out 2 i)) (fun i => inputIndex P 128 (out 3 i)) =
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) := by
    simp only [md5RunRegisters, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    rw [md5InitialChainWith, parts.block_relation]
    rw [hout, hm, hiv]
    rfl)

def md5InitialBlocksConstraintWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5InitialChainWith parts b6 blocks out).auxiliaryCount
  qubo := md5InitialBlocksQuboWith parts b6 blocks out
  relation := fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
    md5RFCBlocks (blocks.map (md5RunMessage x))
  certificate := md5_initial_blocks_qubo_encodes_with parts b6 blocks out

def md5PaddedChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  md5InitialBlocksConstraintWith parts b6 (md5WireBlocks (md5PaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def md5PaddedQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : Quadratic (P+(md5PaddedChainWith parts b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ md5PaddingBits (md5PaddedChainWith parts b6 message out).qubo

theorem md5_padded_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (md5PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding (message.map x)))) := by
  have he := parts.restrict_encodes P 2 _ md5PaddingBits _ _
    (md5PaddedChainWith parts b6 message out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : md5RunRegisters (joinAssignment x md5PaddingBits)
      (fun i => inputIndex P 2 (out 0 i)) (fun i => inputIndex P 2 (out 1 i))
      (fun i => inputIndex P 2 (out 2 i)) (fun i => inputIndex P 2 (out 3 i)) =
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) := by
    simp only [md5RunRegisters, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change md5RunRegisters (joinAssignment x md5PaddingBits) _ _ _ _ =
      md5RFCBlocks ((md5WireBlocks (md5PaddedWires message) (auxIndex P 2 0)).map
        (md5RunMessage (joinAssignment x md5PaddingBits))) ↔ _
    rw [hout, md5_wire_blocks_eval, md5_padded_wires_eval])

theorem md5_symbolic_digest_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (md5PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
        md5RFCBitDigest (message.map x)) := by
  have he := md5_padded_qubo_encodes_with parts b6 message out
  refine ⟨he.nonnegative, ?_⟩
  intro x
  exact (he.zero_iff x).trans (md5_state_hex_injective _ _).symm

def md5SymbolicDigestConstraintWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5PaddedChainWith parts b6 message out).auxiliaryCount
  qubo := md5PaddedQuboWith parts b6 message out
  relation := fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
    md5RFCBitDigest (message.map x)
  certificate := md5_symbolic_digest_qubo_encodes_with parts b6 message out

/-- All128target bits, in four LSB-indexed words, before RFC byte/hex serialization. -/

def md5PreimageChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+128) :=
  md5SymbolicDigestConstraintWith parts b6 (message.map (inputIndex P 128))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))

/-- Fix every output coordinate, retaining all polynomial offsets and internal witnesses. -/
def md5PreimageQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128) :
    Quadratic (P+(md5PreimageChainWith parts b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ target (md5PreimageChainWith parts b6 message).qubo

theorem md5_fixed_digest_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PreimageChainWith parts b6 message).auxiliaryCount) =>
      (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s))
      (fun x => md5RFCBitDigest (message.map x) = md5HexBytes (md5DigestBytes (md5TargetState target))) := by
  have he := parts.restrict_encodes P 128 _ target _ _ (md5PreimageChainWith parts b6 message).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : md5RunRegisters (joinAssignment x target)
      (fun i => auxIndex P 128 (md5FourWordIndex 0 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 1 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 2 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 3 i)) = md5TargetState target := by
    simp only [md5RunRegisters, joinAssignment_aux, md5TargetState]
  have hm : (message.map (inputIndex P 128)).map (joinAssignment x target) = message.map x := by
    simp only [List.map_map, Function.comp_def, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change md5HexBytes (md5DigestBytes (md5RunRegisters (joinAssignment x target) _ _ _ _)) =
      md5RFCBitDigest ((message.map (inputIndex P 128)).map (joinAssignment x target)) ↔ _
    rw [hout, hm]
    exact eq_comm)

theorem md5_preimage_empty_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128)
    (none : ∀ x : Assignment P,
      md5RFCBitDigest (message.map x) ≠ md5HexBytes (md5DigestBytes (md5TargetState target))) :
    ∀ (x : Assignment P) (s : Assignment (md5PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := md5_fixed_digest_qubo_encodes_with parts b6 message target
  have hn := he.nonnegative x s
  have hz : (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

def md5PaperPreimageComposition : Md5PreimageComposition where
  blockChain := fun {p} b6 => @md5BlockChainConstraint b6 p
  block_relation := fun _ _ _ _ _ => Iff.rfl
  restrict_encodes := restrict_primary_encodes

theorem md5_symbolic_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    HEq (md5PaddedQuboWith md5PaperPreimageComposition b6 message out) (md5PaddedQubo b6 message out) :=
  HEq.rfl

theorem md5_preimage_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) :
    HEq (md5PreimageQuboWith md5PaperPreimageComposition b6 message target)
      (md5PreimageQubo b6 message target) :=
  HEq.rfl

theorem md5_symbolic_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChain b6 message out).auxiliaryCount) =>
      (md5PaddedQubo b6 message out).eval (joinAssignment x s))
      (fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
        md5RFCBitDigest (message.map x)) :=
  md5_symbolic_digest_qubo_encodes_with md5PaperPreimageComposition b6 message out

theorem md5_fixed_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PreimageChain b6 message).auxiliaryCount) =>
      (md5PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => md5RFCBitDigest (message.map x) = md5HexBytes (md5DigestBytes (md5TargetState target))) :=
  md5_fixed_digest_qubo_encodes_with md5PaperPreimageComposition b6 message target

theorem md5_preimage_empty_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128)
    (none : ∀ x : Assignment P,
      md5RFCBitDigest (message.map x) ≠ md5HexBytes (md5DigestBytes (md5TargetState target))) :
    ∀ (x : Assignment P) (s : Assignment (md5PreimageChain b6 message).auxiliaryCount),
      0 < (md5PreimageQubo b6 message target).eval (joinAssignment x s) :=
  md5_preimage_empty_with md5PaperPreimageComposition b6 message target none

end CryptoQUBO
