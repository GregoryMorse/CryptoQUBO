module
public import CryptoQUBO.ShaPreimageQubo

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure Sha256PreimageComposition where
  blockChain : {P : Nat} → Bool → List (Fin 16 → Fin 32 → Fin P) →
    (Fin 8 → Fin 32 → Fin P) → (Fin 8 → Fin 32 → Fin P) → CompiledConstraint P
  block_relation : ∀ {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
      (input out : Fin 8 → Fin 32 → Fin P) (x : Assignment P),
    (blockChain b6 blocks input out).relation x ↔
      sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress
        (sha256WireState x input)
  restrict_encodes : ∀ (r k m : Nat) (fixed : Assignment k)
      (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop),
    Encodes (fun (x : Assignment (r+k)) (s : Assignment m) => q.eval (joinAssignment x s)) relation →
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed))

def sha256InitialChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+(32*8)) :=
  parts.blockChain b6 (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i)))
    (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) (fun j i => inputIndex P (32*8) (out j i))

def sha256InitialBlocksQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256InitialChainWith parts b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P (32*8) _ sha256InitialBits (sha256InitialChainWith parts b6 blocks out).qubo

theorem sha256_initial_blocks_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256InitialChainWith parts b6 blocks out).auxiliaryCount) =>
      (sha256InitialBlocksQuboWith parts b6 blocks out).eval (joinAssignment x s))
      (fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))) := by
  have he := parts.restrict_encodes P (32*8) _ sha256InitialBits _ _ (sha256InitialChainWith parts b6 blocks out).certificate
  refine ⟨he.nonnegative,?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x sha256InitialBits) (fun j i => inputIndex P (32*8) (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    simp only [md5RunMessage,joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i))).map
      (md5RunMessage (joinAssignment x sha256InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map,Function.comp_def,hmsg]
  have hiv : sha256WireState (joinAssignment x sha256InitialBits)
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) = sha256FipsInitial := by
    simpa only [sha256WireState,joinAssignment_aux,sha256InitialBits] using (sha256_packed_registers sha256FipsInitial)
  exact (he.zero_iff x).trans (by
    rw [sha256InitialChainWith, parts.block_relation]
    rw [sha256_wire_state_lift,hm,hiv]
    rfl)

def sha256InitialBlocksConstraintWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256InitialChainWith parts b6 blocks out).auxiliaryCount
  qubo := sha256InitialBlocksQuboWith parts b6 blocks out
  relation := fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))
  certificate := sha256_initial_blocks_qubo_encodes_with parts b6 blocks out

def sha256PaddedChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  sha256InitialBlocksConstraintWith parts b6 (shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def sha256PaddedQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChainWith parts b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ shaPaddingBits (sha256PaddedChainWith parts b6 message out).qubo

/-- Padded-state relation; the FIPS message domain is retained at digest composition. -/
theorem sha256_padded_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha256PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => sha256WireState x out =
        sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))) := by
  have he := parts.restrict_encodes P 2 _ shaPaddingBits _ _
    (sha256PaddedChainWith parts b6 message out).certificate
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

def sha256SymbolicDigestQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChainWith parts b6 message out).auxiliaryCount) :=
  quadAdd (sha256PaddedQuboWith parts b6 message out)
    (quadConstant _ (if message.length < 2^64 then 0 else 1))

theorem sha256_symbolic_digest_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
        sha256FipsBitDigest (message.map x)) := by
  have he := sha256_padded_qubo_encodes_with parts b6 message out
  have hev : ∀ (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount),
      (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s) =
        (sha256PaddedQuboWith parts b6 message out).eval (joinAssignment x s) +
          (if message.length < 2^64 then 0 else 1) := by
    intro x s
    simp only [sha256SymbolicDigestQuboWith, quadAdd_eval, quadConstant_eval]
  refine ⟨?_, ?_⟩
  · intro x s
    have hn := he.nonnegative x s
    change 0 ≤ (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s)
    rw [hev]
    split <;> omega
  · intro x
    by_cases hd : message.length < 2^64
    · simpa only [hev, hd, ↓reduceIte, Int.add_zero, sha256FipsBitDigest,
        List.length_map, Option.some.injEq] using
        (he.zero_iff x).trans (sha256_state_hex_injective _ _).symm
    · simp only [sha256FipsBitDigest, List.length_map, hd, ↓reduceIte,
        Option.some_ne_none, iff_false]
      rintro ⟨s, hs⟩
      have hn := he.nonnegative x s
      simp only [hev, hd, ↓reduceIte] at hs
      omega

def sha256SymbolicDigestConstraintWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256PaddedChainWith parts b6 message out).auxiliaryCount
  qubo := sha256SymbolicDigestQuboWith parts b6 message out
  relation := fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
    sha256FipsBitDigest (message.map x)
  certificate := sha256_symbolic_digest_qubo_encodes_with parts b6 message out

def sha256PreimageChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+256) :=
  sha256SymbolicDigestConstraintWith parts b6 (message.map (inputIndex P 256))
    (fun j i => auxIndex P 256 (quboBlockAuxIndex j i))

/-- Fix every output coordinate without dropping polynomial offsets or internal witnesses. -/
def sha256PreimageQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256) :
    Quadratic (P+(sha256PreimageChainWith parts b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 256 _ target (sha256PreimageChainWith parts b6 message).qubo

theorem sha256_fixed_digest_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount) =>
      (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s))
      (fun x => sha256FipsBitDigest (message.map x) =
        some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) := by
  have he := parts.restrict_encodes P 256 _ target _ _ (sha256PreimageChainWith parts b6 message).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha256WireState (joinAssignment x target)
      (fun j i => auxIndex P 256 (quboBlockAuxIndex j i)) = sha256TargetState target := by
    simp only [sha256WireState, joinAssignment_aux, sha256TargetState]
  have hm : (message.map (inputIndex P 256)).map (joinAssignment x target) = message.map x := by
    simp only [List.map_map, Function.comp_def, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change some (md5HexBytes (sha256DigestBytes (sha256WireState (joinAssignment x target) _))) =
      sha256FipsBitDigest ((message.map (inputIndex P 256)).map (joinAssignment x target)) ↔ _
    rw [hout, hm]
    exact eq_comm)

theorem sha256_preimage_empty_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256)
    (none : ∀ x : Assignment P, sha256FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := sha256_fixed_digest_qubo_encodes_with parts b6 message target
  have hn := he.nonnegative x s
  have hz : (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

theorem sha256_preimage_outside_domain_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  apply sha256_preimage_empty_with parts b6 message target
  intro x
  simp only [sha256FipsBitDigest, List.length_map, outside, ↓reduceIte]
  intro impossible
  cases impossible

def sha256PaperPreimageComposition : Sha256PreimageComposition where
  blockChain := fun {_} b6 => sha256BlockChainConstraint b6
  block_relation := fun {_} _ _ _ _ _ => Iff.rfl
  restrict_encodes := restrict_primary_encodes

theorem sha256_symbolic_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    HEq (sha256SymbolicDigestQuboWith sha256PaperPreimageComposition b6 message out)
      (sha256SymbolicDigestQubo b6 message out) :=
  HEq.rfl

theorem sha256_preimage_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) :
    HEq (sha256PreimageQuboWith sha256PaperPreimageComposition b6 message target)
      (sha256PreimageQubo b6 message target) :=
  HEq.rfl

theorem sha256_symbolic_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChain b6 message out).auxiliaryCount) =>
      (sha256SymbolicDigestQubo b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
        sha256FipsBitDigest (message.map x)) :=
  sha256_symbolic_digest_qubo_encodes_with sha256PaperPreimageComposition b6 message out

theorem sha256_fixed_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount) =>
      (sha256PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => sha256FipsBitDigest (message.map x) =
        some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) :=
  sha256_fixed_digest_qubo_encodes_with sha256PaperPreimageComposition b6 message target

theorem sha256_preimage_empty_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256)
    (none : ∀ x : Assignment P, sha256FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount),
      0 < (sha256PreimageQubo b6 message target).eval (joinAssignment x s) :=
  sha256_preimage_empty_with sha256PaperPreimageComposition b6 message target none

theorem sha256_preimage_outside_domain_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount),
      0 < (sha256PreimageQubo b6 message target).eval (joinAssignment x s) :=
  sha256_preimage_outside_domain_with sha256PaperPreimageComposition b6 message target outside

end CryptoQUBO
