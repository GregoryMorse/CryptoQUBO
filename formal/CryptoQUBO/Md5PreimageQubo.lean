module
public import CryptoQUBO.Md5PaddedQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem md5_digest_bytes_injective (a b : Md5Registers) :
    md5DigestBytes a = md5DigestBytes b ↔ a = b := by
  constructor
  · intro h
    change (md5WordBytes a.a ++ md5WordBytes a.b ++ md5WordBytes a.c) ++ md5WordBytes a.d =
      (md5WordBytes b.a ++ md5WordBytes b.b ++ md5WordBytes b.c) ++ md5WordBytes b.d at h
    have hd := List.append_inj' h (by simp only [md5_word_bytes_length])
    have hc := List.append_inj' hd.1 (by simp only [md5_word_bytes_length])
    have hb := List.append_inj' hc.1 (by simp only [md5_word_bytes_length])
    have ha' := (md5_word_bytes_injective a.a b.a).mp hb.1
    have hb' := (md5_word_bytes_injective a.b b.b).mp hb.2
    have hc' := (md5_word_bytes_injective a.c b.c).mp hc.2
    have hd' := (md5_word_bytes_injective a.d b.d).mp hd.2
    cases a
    cases b
    simp only [Md5Registers.mk.injEq] at *
    exact ⟨ha',hb',hc',hd'⟩
  · intro h
    rw [h]

theorem md5_state_hex_injective (a b : Md5Registers) :
    md5HexBytes (md5DigestBytes a) = md5HexBytes (md5DigestBytes b) ↔ a = b := by
  rw [md5_hex_bytes_injective, md5_digest_bytes_injective]

theorem md5_symbolic_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChain b6 message out).auxiliaryCount) =>
      (md5PaddedQubo b6 message out).eval (joinAssignment x s))
      (fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
        md5RFCBitDigest (message.map x)) := by
  have he := md5_padded_qubo_encodes b6 message out
  refine ⟨he.nonnegative, ?_⟩
  intro x
  exact (he.zero_iff x).trans (md5_state_hex_injective _ _).symm

def md5SymbolicDigestConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5PaddedChain b6 message out).auxiliaryCount
  qubo := md5PaddedQubo b6 message out
  relation := fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
    md5RFCBitDigest (message.map x)
  certificate := md5_symbolic_digest_qubo_encodes b6 message out

/-- All128target bits, in four LSB-indexed words, before RFC byte/hex serialization. -/
def md5TargetState (target : Assignment 128) : Md5Registers :=
  md5RunRegisters target (md5FourWordIndex 0) (md5FourWordIndex 1)
    (md5FourWordIndex 2) (md5FourWordIndex 3)

theorem md5_target_state_surjective (state : Md5Registers) :
    ∃ target : Assignment 128, md5TargetState target = state := by
  refine ⟨md5FourWordBits (Fin.cases state.a
    (Fin.cases state.b (Fin.cases state.c (fun _ => state.d)))), ?_⟩
  simp only [md5TargetState, md5RunRegisters, md5_four_word_bits_word]
  rfl

def md5PreimageChain {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+128) :=
  md5SymbolicDigestConstraint b6 (message.map (inputIndex P 128))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))

/-- Fix every output coordinate, retaining all polynomial offsets and internal witnesses. -/
def md5PreimageQubo {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128) :
    Quadratic (P+(md5PreimageChain b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ target (md5PreimageChain b6 message).qubo

theorem md5_fixed_digest_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PreimageChain b6 message).auxiliaryCount) =>
      (md5PreimageQubo b6 message target).eval (joinAssignment x s))
      (fun x => md5RFCBitDigest (message.map x) = md5HexBytes (md5DigestBytes (md5TargetState target))) := by
  have he := restrict_primary_encodes P 128 _ target _ _ (md5PreimageChain b6 message).certificate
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

def md5PreimageConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) : CompiledConstraint P where
  auxiliaryCount := (md5PreimageChain b6 message).auxiliaryCount
  qubo := md5PreimageQubo b6 message target
  relation := fun x => md5RFCBitDigest (message.map x) = md5HexBytes (md5DigestBytes (md5TargetState target))
  certificate := md5_fixed_digest_qubo_encodes b6 message target

theorem md5_preimage_empty {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128)
    (none : ∀ x : Assignment P,
      md5RFCBitDigest (message.map x) ≠ md5HexBytes (md5DigestBytes (md5TargetState target))) :
    ∀ (x : Assignment P) (s : Assignment (md5PreimageChain b6 message).auxiliaryCount),
      0 < (md5PreimageQubo b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := md5_fixed_digest_qubo_encodes b6 message target
  have hn := he.nonnegative x s
  have hz : (md5PreimageQubo b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

end CryptoQUBO
