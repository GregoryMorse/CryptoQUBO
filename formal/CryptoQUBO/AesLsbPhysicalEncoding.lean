module
public import CryptoQUBO.AesPhysicalEncoding
public import CryptoQUBO.AesCipherBits
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_lsb_physical_assignment_injective : Function.Injective aesLsbAssignment := by
  intro a b h
  have hd := congrArg aesLsbByte h
  simpa only [aes_lsb_byte_assignment] using hd

theorem aes_lsb_physical_qubo_encodes_bytes {aux : Nat} (q : Quadratic (16+aux))
    (sbox : AesByte → AesByte)
    (hn : ∀ z, 0≤q.eval z)
    (hs : ∀ z, q.eval z=0 →
      aesPhysicalOutput z=aesLsbAssignment (sbox (aesLsbByte (aesPhysicalInput z))))
    (witness : AesByte → Assignment (16+aux))
    (hw : ∀ a, q.eval (witness a)=0 ∧
      aesPhysicalInput (witness a)=aesLsbAssignment a ∧
      aesPhysicalOutput (witness a)=aesLsbAssignment (sbox a)) :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment
          (aesLsbAssignment ab.1) (aesLsbAssignment ab.2)) s))
      (fun ab => ab.2=sbox ab.1) := by
  refine ⟨fun _ _ => hn _,?_⟩
  intro ab
  constructor
  · rintro ⟨s,hz⟩
    have he := hs _ hz
    rw [aes_physical_join_output,aes_physical_join_input,
      aes_lsb_byte_assignment] at he
    exact aes_lsb_physical_assignment_injective he
  · intro hab
    have hc := hw ab.1
    refine ⟨fun i => witness ab.1 (auxIndex 16 aux i),?_⟩
    rw [hab,← hc.2.1,← hc.2.2,aes_physical_reconstruct]
    exact hc.1

theorem aes_lsb_physical_qubo_encodes_bits {aux : Nat} (q : Quadratic (16+aux))
    (sbox : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment
          (aesLsbAssignment ab.1) (aesLsbAssignment ab.2)) s))
      (fun ab => ab.2=sbox ab.1)) :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesLsbByte xy.2=sbox (aesLsbByte xy.1)) := by
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesLsbByte xy.1,aesLsbByte xy.2) s
    simpa only [aes_lsb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesLsbByte xy.1,aesLsbByte xy.2)
    simpa only [aes_lsb_assignment_byte] using hz

end CryptoQUBO
