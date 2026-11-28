module
public import CryptoQUBO.ShaPaddedQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem sha1_digest_bytes_injective (a b : Sha1Registers) :
    sha1DigestBytes a = sha1DigestBytes b ↔ a = b := by
  constructor
  · intro h
    change sha1DigestBytes a = sha1DigestBytes b at h
    unfold sha1DigestBytes at h
    have he := List.append_inj' h (by simp only [sha_big_endian_word_bytes_length])
    have hd := List.append_inj' he.1 (by simp only [sha_big_endian_word_bytes_length])
    have hc := List.append_inj' hd.1 (by simp only [sha_big_endian_word_bytes_length])
    have hb := List.append_inj' hc.1 (by simp only [sha_big_endian_word_bytes_length])
    have ha' := (sha_big_endian_word_injective a.a b.a).mp hb.1
    have hb' := (sha_big_endian_word_injective a.b b.b).mp hb.2
    have hc' := (sha_big_endian_word_injective a.c b.c).mp hc.2
    have hd' := (sha_big_endian_word_injective a.d b.d).mp hd.2
    have he' := (sha_big_endian_word_injective a.e b.e).mp he.2
    cases a
    cases b
    simp only [Sha1Registers.mk.injEq] at *
    exact ⟨ha',hb',hc',hd',he'⟩
  · intro h
    rw [h]

theorem sha1_state_hex_injective (a b : Sha1Registers) :
    md5HexBytes (sha1DigestBytes a) = md5HexBytes (sha1DigestBytes b) ↔ a = b := by
  rw [md5_hex_bytes_injective, sha1_digest_bytes_injective]

/-- Keep the exact padded polynomial and all offsets; reject out-of-domain lengths. -/
def sha1SymbolicDigestQubo {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1PaddedChain b6 message out).auxiliaryCount) :=
  quadAdd (sha1PaddedQubo b6 message out)
    (quadConstant _ (if message.length < 2^64 then 0 else 1))

theorem sha1_symbolic_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PaddedChain b6 message out).auxiliaryCount) =>
      (sha1SymbolicDigestQubo b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha1DigestBytes (sha1WireState x out))) =
        sha1FipsBitDigest (message.map x)) := by
  have he := sha1_padded_qubo_encodes b6 message out
  have hev : ∀ (x : Assignment P) (s : Assignment (sha1PaddedChain b6 message out).auxiliaryCount),
      (sha1SymbolicDigestQubo b6 message out).eval (joinAssignment x s) =
        (sha1PaddedQubo b6 message out).eval (joinAssignment x s) +
          (if message.length < 2^64 then 0 else 1) := by
    intro x s
    simp only [sha1SymbolicDigestQubo, quadAdd_eval, quadConstant_eval]
  refine ⟨?_, ?_⟩
  · intro x s
    have hn := he.nonnegative x s
    change 0 ≤ (sha1SymbolicDigestQubo b6 message out).eval (joinAssignment x s)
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

def sha1SymbolicDigestConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1PaddedChain b6 message out).auxiliaryCount
  qubo := sha1SymbolicDigestQubo b6 message out
  relation := fun x => some (md5HexBytes (sha1DigestBytes (sha1WireState x out))) =
    sha1FipsBitDigest (message.map x)
  certificate := sha1_symbolic_digest_qubo_encodes b6 message out

/-- All 160 target bits in the accepted common word packer. -/
def sha1TargetState (target : Assignment 160) : Sha1Registers :=
  sha1WireState target (fun j => quboBlockAuxIndex j)

theorem sha1_target_state_surjective (state : Sha1Registers) :
    ∃ target : Assignment 160, sha1TargetState target = state := by
  exact ⟨quboBlockAuxPack (fun j => hashWordBits 32 (sha1RegisterWords state j)),
    sha1_packed_registers state⟩

def sha1PreimageChain {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+160) :=
  sha1SymbolicDigestConstraint b6 (message.map (inputIndex P 160))
    (fun j i => auxIndex P 160 (quboBlockAuxIndex j i))

/-- Fix every output coordinate without dropping polynomial offsets or internal witnesses. -/
def sha1PreimageQubo {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 160) :
    Quadratic (P+(sha1PreimageChain b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 160 _ target (sha1PreimageChain b6 message).qubo

theorem sha1_fixed_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount) =>
      (sha1PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => sha1FipsBitDigest (message.map x) =
        some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) := by
  have he := restrict_primary_encodes P 160 _ target _ _ (sha1PreimageChain b6 message).certificate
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

def sha1PreimageConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) : CompiledConstraint P where
  auxiliaryCount := (sha1PreimageChain b6 message).auxiliaryCount
  qubo := sha1PreimageQubo b6 message target
  relation := fun x => sha1FipsBitDigest (message.map x) =
    some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))
  certificate := sha1_fixed_digest_qubo_encodes b6 message target

theorem sha1_preimage_empty {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 160)
    (none : ∀ x : Assignment P, sha1FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha1DigestBytes (sha1TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount),
      0 < (sha1PreimageQubo b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := sha1_fixed_digest_qubo_encodes b6 message target
  have hn := he.nonnegative x s
  have hz : (sha1PreimageQubo b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

theorem sha1_preimage_outside_domain {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 160) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha1PreimageChain b6 message).auxiliaryCount),
      0 < (sha1PreimageQubo b6 message target).eval (joinAssignment x s) := by
  apply sha1_preimage_empty b6 message target
  intro x
  simp only [sha1FipsBitDigest, List.length_map, outside, ↓reduceIte]
  intro impossible
  cases impossible

theorem sha256_digest_bytes_injective (a b : Sha256Registers) :
    sha256DigestBytes a = sha256DigestBytes b ↔ a = b := by
  constructor
  · intro h
    change sha256DigestBytes a = sha256DigestBytes b at h
    unfold sha256DigestBytes at h
    have hh := List.append_inj' h (by simp only [sha_big_endian_word_bytes_length])
    have hg := List.append_inj' hh.1 (by simp only [sha_big_endian_word_bytes_length])
    have hf := List.append_inj' hg.1 (by simp only [sha_big_endian_word_bytes_length])
    have he := List.append_inj' hf.1 (by simp only [sha_big_endian_word_bytes_length])
    have hd := List.append_inj' he.1 (by simp only [sha_big_endian_word_bytes_length])
    have hc := List.append_inj' hd.1 (by simp only [sha_big_endian_word_bytes_length])
    have hb := List.append_inj' hc.1 (by simp only [sha_big_endian_word_bytes_length])
    have ha' := (sha_big_endian_word_injective a.a b.a).mp hb.1
    have hb' := (sha_big_endian_word_injective a.b b.b).mp hb.2
    have hc' := (sha_big_endian_word_injective a.c b.c).mp hc.2
    have hd' := (sha_big_endian_word_injective a.d b.d).mp hd.2
    have he' := (sha_big_endian_word_injective a.e b.e).mp he.2
    have hf' := (sha_big_endian_word_injective a.f b.f).mp hf.2
    have hg' := (sha_big_endian_word_injective a.g b.g).mp hg.2
    have hh' := (sha_big_endian_word_injective a.h b.h).mp hh.2
    cases a
    cases b
    simp only [Sha256Registers.mk.injEq] at *
    exact ⟨ha',hb',hc',hd',he',hf',hg',hh'⟩
  · intro h
    rw [h]

theorem sha256_state_hex_injective (a b : Sha256Registers) :
    md5HexBytes (sha256DigestBytes a) = md5HexBytes (sha256DigestBytes b) ↔ a = b := by
  rw [md5_hex_bytes_injective, sha256_digest_bytes_injective]

/-- Keep the exact padded polynomial and all offsets; reject out-of-domain lengths. -/
def sha256SymbolicDigestQubo {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChain b6 message out).auxiliaryCount) :=
  quadAdd (sha256PaddedQubo b6 message out)
    (quadConstant _ (if message.length < 2^64 then 0 else 1))

theorem sha256_symbolic_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChain b6 message out).auxiliaryCount) =>
      (sha256SymbolicDigestQubo b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
        sha256FipsBitDigest (message.map x)) := by
  have he := sha256_padded_qubo_encodes b6 message out
  have hev : ∀ (x : Assignment P) (s : Assignment (sha256PaddedChain b6 message out).auxiliaryCount),
      (sha256SymbolicDigestQubo b6 message out).eval (joinAssignment x s) =
        (sha256PaddedQubo b6 message out).eval (joinAssignment x s) +
          (if message.length < 2^64 then 0 else 1) := by
    intro x s
    simp only [sha256SymbolicDigestQubo, quadAdd_eval, quadConstant_eval]
  refine ⟨?_, ?_⟩
  · intro x s
    have hn := he.nonnegative x s
    change 0 ≤ (sha256SymbolicDigestQubo b6 message out).eval (joinAssignment x s)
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

def sha256SymbolicDigestConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256PaddedChain b6 message out).auxiliaryCount
  qubo := sha256SymbolicDigestQubo b6 message out
  relation := fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
    sha256FipsBitDigest (message.map x)
  certificate := sha256_symbolic_digest_qubo_encodes b6 message out

/-- All 256 target bits in the accepted common word packer. -/
def sha256TargetState (target : Assignment 256) : Sha256Registers :=
  sha256WireState target (fun j => quboBlockAuxIndex j)

theorem sha256_target_state_surjective (state : Sha256Registers) :
    ∃ target : Assignment 256, sha256TargetState target = state := by
  exact ⟨quboBlockAuxPack (fun j => hashWordBits 32 (sha256RegisterWords state j)),
    sha256_packed_registers state⟩

def sha256PreimageChain {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+256) :=
  sha256SymbolicDigestConstraint b6 (message.map (inputIndex P 256))
    (fun j i => auxIndex P 256 (quboBlockAuxIndex j i))

/-- Fix every output coordinate without dropping polynomial offsets or internal witnesses. -/
def sha256PreimageQubo {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256) :
    Quadratic (P+(sha256PreimageChain b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 256 _ target (sha256PreimageChain b6 message).qubo

theorem sha256_fixed_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount) =>
      (sha256PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => sha256FipsBitDigest (message.map x) =
        some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) := by
  have he := restrict_primary_encodes P 256 _ target _ _ (sha256PreimageChain b6 message).certificate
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

def sha256PreimageConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) : CompiledConstraint P where
  auxiliaryCount := (sha256PreimageChain b6 message).auxiliaryCount
  qubo := sha256PreimageQubo b6 message target
  relation := fun x => sha256FipsBitDigest (message.map x) =
    some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))
  certificate := sha256_fixed_digest_qubo_encodes b6 message target

theorem sha256_preimage_empty {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256)
    (none : ∀ x : Assignment P, sha256FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount),
      0 < (sha256PreimageQubo b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := sha256_fixed_digest_qubo_encodes b6 message target
  have hn := he.nonnegative x s
  have hz : (sha256PreimageQubo b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

theorem sha256_preimage_outside_domain {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChain b6 message).auxiliaryCount),
      0 < (sha256PreimageQubo b6 message target).eval (joinAssignment x s) := by
  apply sha256_preimage_empty b6 message target
  intro x
  simp only [sha256FipsBitDigest, List.length_map, outside, ↓reduceIte]
  intro impossible
  cases impossible

end CryptoQUBO
