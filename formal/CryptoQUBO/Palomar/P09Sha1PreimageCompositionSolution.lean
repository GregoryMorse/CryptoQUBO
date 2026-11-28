module
public import CryptoQUBO.ShaPreimageQubo

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure Sha1PreimageComposition where
  blockChain : {P : Nat} → Bool → List (Fin 16 → Fin 32 → Fin P) →
    (Fin 5 → Fin 32 → Fin P) → (Fin 5 → Fin 32 → Fin P) → CompiledConstraint P
  block_relation : ∀ {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
      (input out : Fin 5 → Fin 32 → Fin P) (x : Assignment P),
    (blockChain b6 blocks input out).relation x ↔
      sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress
        (sha1WireState x input)
  restrict_encodes : ∀ (r k m : Nat) (fixed : Assignment k)
      (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop),
    Encodes (fun (x : Assignment (r+k)) (s : Assignment m) => q.eval (joinAssignment x s)) relation →
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed))

def sha1InitialChainWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint (P+(32*5)) :=
  parts.blockChain b6 (blocks.map (fun msg j i => inputIndex P (32*5) (msg j i)))
    (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) (fun j i => inputIndex P (32*5) (out j i))

def sha1InitialBlocksQuboWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1InitialChainWith parts b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P (32*5) _ sha1InitialBits (sha1InitialChainWith parts b6 blocks out).qubo

theorem sha1_initial_blocks_qubo_encodes_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1InitialChainWith parts b6 blocks out).auxiliaryCount) =>
      (sha1InitialBlocksQuboWith parts b6 blocks out).eval (joinAssignment x s))
      (fun x => sha1WireState x out = sha1FipsBlocks (blocks.map (md5RunMessage x))) := by
  have he := parts.restrict_encodes P (32*5) _ sha1InitialBits _ _ (sha1InitialChainWith parts b6 blocks out).certificate
  refine ⟨he.nonnegative,?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x sha1InitialBits) (fun j i => inputIndex P (32*5) (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    simp only [md5RunMessage,joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P (32*5) (msg j i))).map
      (md5RunMessage (joinAssignment x sha1InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map,Function.comp_def,hmsg]
  have hiv : sha1WireState (joinAssignment x sha1InitialBits)
      (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) = sha1FipsInitial := by
    simpa only [sha1WireState,joinAssignment_aux,sha1InitialBits] using (sha1_packed_registers sha1FipsInitial)
  exact (he.zero_iff x).trans (by
    rw [sha1InitialChainWith, parts.block_relation]
    rw [sha1_wire_state_lift,hm,hiv]
    rfl)

def sha1InitialBlocksConstraintWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1InitialChainWith parts b6 blocks out).auxiliaryCount
  qubo := sha1InitialBlocksQuboWith parts b6 blocks out
  relation := fun x => sha1WireState x out = sha1FipsBlocks (blocks.map (md5RunMessage x))
  certificate := sha1_initial_blocks_qubo_encodes_with parts b6 blocks out

def sha1PaddedChainWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  sha1InitialBlocksConstraintWith parts b6 (shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def sha1PaddedQuboWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1PaddedChainWith parts b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ shaPaddingBits (sha1PaddedChainWith parts b6 message out).qubo

/-- Padded-state relation; the FIPS message domain is retained at digest composition. -/
theorem sha1_padded_qubo_encodes_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha1PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => sha1WireState x out =
        sha1FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))) := by
  have he := parts.restrict_encodes P 2 _ shaPaddingBits _ _
    (sha1PaddedChainWith parts b6 message out).certificate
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

def sha1SymbolicDigestQuboWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1PaddedChainWith parts b6 message out).auxiliaryCount) :=
  quadAdd (sha1PaddedQuboWith parts b6 message out)
    (quadConstant _ (if message.length < 2^64 then 0 else 1))

theorem sha1_symbolic_digest_qubo_encodes_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha1SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha1DigestBytes (sha1WireState x out))) =
        sha1FipsBitDigest (message.map x)) := by
  have he := sha1_padded_qubo_encodes_with parts b6 message out
  have hev : ∀ (x : Assignment P) (s : Assignment (sha1PaddedChainWith parts b6 message out).auxiliaryCount),
      (sha1SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s) =
        (sha1PaddedQuboWith parts b6 message out).eval (joinAssignment x s) +
          (if message.length < 2^64 then 0 else 1) := by
    intro x s
    simp only [sha1SymbolicDigestQuboWith, quadAdd_eval, quadConstant_eval]
  refine ⟨?_, ?_⟩
  · intro x s
    have hn := he.nonnegative x s
    change 0 ≤ (sha1SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s)
    rw [hev]
    split <;> omega
  · intro x
    by_cases hd : message.length < 2^64
    · simpa only [hev, hd, ↓reduceIte, Int.add_zero, sha1FipsBitDigest,
        List.length_map, Option.some.injEq] using
        (he.zero_iff x).trans (sha1_state_hex_injective _ _).symm
    · simp only [sha1FipsBitDigest, List.length_map, hd, ↓reduceIte,
        Option.some_ne_none, iff_false]
      rintro ⟨s, hs⟩
      have hn := he.nonnegative x s
      simp only [hev, hd, ↓reduceIte] at hs
      omega

def sha1SymbolicDigestConstraintWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1PaddedChainWith parts b6 message out).auxiliaryCount
  qubo := sha1SymbolicDigestQuboWith parts b6 message out
  relation := fun x => some (md5HexBytes (sha1DigestBytes (sha1WireState x out))) =
    sha1FipsBitDigest (message.map x)
  certificate := sha1_symbolic_digest_qubo_encodes_with parts b6 message out

def sha1PreimageChainWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+160) :=
  sha1SymbolicDigestConstraintWith parts b6 (message.map (inputIndex P 160))
    (fun j i => auxIndex P 160 (quboBlockAuxIndex j i))

/-- Fix every output coordinate without dropping polynomial offsets or internal witnesses. -/
def sha1PreimageQuboWith (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 160) :
    Quadratic (P+(sha1PreimageChainWith parts b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 160 _ target (sha1PreimageChainWith parts b6 message).qubo

theorem sha1_fixed_digest_qubo_encodes_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PreimageChainWith parts b6 message).auxiliaryCount) =>
      (sha1PreimageQuboWith parts b6 message target).eval (joinAssignment x s))
      (fun x => sha1FipsBitDigest (message.map x) =
        some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) := by
  have he := parts.restrict_encodes P 160 _ target _ _ (sha1PreimageChainWith parts b6 message).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha1WireState (joinAssignment x target)
      (fun j i => auxIndex P 160 (quboBlockAuxIndex j i)) = sha1TargetState target := by
    simp only [sha1WireState, joinAssignment_aux, sha1TargetState]
  have hm : (message.map (inputIndex P 160)).map (joinAssignment x target) = message.map x := by
    simp only [List.map_map, Function.comp_def, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change some (md5HexBytes (sha1DigestBytes (sha1WireState (joinAssignment x target) _))) =
      sha1FipsBitDigest ((message.map (inputIndex P 160)).map (joinAssignment x target)) ↔ _
    rw [hout, hm]
    exact eq_comm)

theorem sha1_preimage_empty_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 160)
    (none : ∀ x : Assignment P, sha1FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha1PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := sha1_fixed_digest_qubo_encodes_with parts b6 message target
  have hn := he.nonnegative x s
  have hz : (sha1PreimageQuboWith parts b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

theorem sha1_preimage_outside_domain_with (parts : Sha1PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha1PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  apply sha1_preimage_empty_with parts b6 message target
  intro x
  simp only [sha1FipsBitDigest, List.length_map, outside, ↓reduceIte]
  intro impossible
  cases impossible

def sha1PaperPreimageComposition : Sha1PreimageComposition where
  blockChain := fun {_} b6 => sha1BlockChainConstraint b6
  block_relation := fun {_} _ _ _ _ _ => Iff.rfl
  restrict_encodes := restrict_primary_encodes

theorem sha1_symbolic_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    HEq (sha1SymbolicDigestQuboWith sha1PaperPreimageComposition b6 message out)
      (sha1SymbolicDigestQubo b6 message out) :=
  HEq.rfl

theorem sha1_preimage_qubo_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) :
    HEq (sha1PreimageQuboWith sha1PaperPreimageComposition b6 message target)
      (sha1PreimageQubo b6 message target) :=
  HEq.rfl

theorem sha1_symbolic_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PaddedChain b6 message out).auxiliaryCount) =>
      (sha1SymbolicDigestQubo b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha1DigestBytes (sha1WireState x out))) =
        sha1FipsBitDigest (message.map x)) :=
  sha1_symbolic_digest_qubo_encodes_with sha1PaperPreimageComposition b6 message out

theorem sha1_fixed_digest_qubo_encodes_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount) =>
      (sha1PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => sha1FipsBitDigest (message.map x) =
        some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) :=
  sha1_fixed_digest_qubo_encodes_with sha1PaperPreimageComposition b6 message target

theorem sha1_preimage_empty_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 160)
    (none : ∀ x : Assignment P, sha1FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount),
      0 < (sha1PreimageQubo b6 message target).eval (joinAssignment x s) :=
  sha1_preimage_empty_with sha1PaperPreimageComposition b6 message target none

theorem sha1_preimage_outside_domain_reassembled {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount),
      0 < (sha1PreimageQubo b6 message target).eval (joinAssignment x s) :=
  sha1_preimage_outside_domain_with sha1PaperPreimageComposition b6 message target outside

end CryptoQUBO
