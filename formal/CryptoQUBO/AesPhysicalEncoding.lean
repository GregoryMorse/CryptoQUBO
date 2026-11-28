module
public import CryptoQUBO.AesMsb
public import CryptoQUBO.IndexedFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesPhysicalInput {aux : Nat} (z : Assignment (16+aux)) : Assignment 8 :=
  fun i => z ⟨i.val,by omega⟩

def aesPhysicalOutput {aux : Nat} (z : Assignment (16+aux)) : Assignment 8 :=
  fun i => z ⟨8+i.val,by omega⟩

theorem aes_physical_join_input {aux : Nat} (x y : Assignment 8)
    (s : Assignment aux) :
    aesPhysicalInput (joinAssignment (joinAssignment x y) s)=x := by
  funext i
  change joinAssignment (joinAssignment x y) s
    (inputIndex 16 aux (inputIndex 8 8 i))=x i
  rw [joinAssignment_input,joinAssignment_input]

theorem aes_physical_join_output {aux : Nat} (x y : Assignment 8)
    (s : Assignment aux) :
    aesPhysicalOutput (joinAssignment (joinAssignment x y) s)=y := by
  funext i
  change joinAssignment (joinAssignment x y) s
    (inputIndex 16 aux (auxIndex 8 8 i))=y i
  rw [joinAssignment_input,joinAssignment_aux]

theorem aes_physical_reconstruct {aux : Nat} (z : Assignment (16+aux)) :
    joinAssignment (joinAssignment (aesPhysicalInput z) (aesPhysicalOutput z))
      (fun i => z (auxIndex 16 aux i))=z := by
  have hp : joinAssignment (aesPhysicalInput z) (aesPhysicalOutput z)=
      (fun i => z (inputIndex 16 aux i)) := by
    exact join_assignment_split 8 8 (fun i => z (inputIndex 16 aux i))
  rw [hp]
  exact join_assignment_split 16 aux z

theorem aes_physical_qubo_encodes_bytes {aux : Nat} (q : Quadratic (16+aux))
    (sbox : AesByte → AesByte)
    (hn : ∀ z, 0≤q.eval z)
    (hs : ∀ z, q.eval z=0 →
      aesPhysicalOutput z=aesMsbAssignment (sbox (aesMsbByte (aesPhysicalInput z))))
    (witness : AesByte → Assignment (16+aux))
    (hw : ∀ a, q.eval (witness a)=0 ∧
      aesPhysicalInput (witness a)=aesMsbAssignment a ∧
      aesPhysicalOutput (witness a)=aesMsbAssignment (sbox a)) :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=sbox ab.1) := by
  refine ⟨fun _ _ => hn _,?_⟩
  intro ab
  constructor
  · rintro ⟨s,hz⟩
    have he := hs _ hz
    rw [aes_physical_join_output,aes_physical_join_input,
      aes_msb_byte_assignment] at he
    exact aes_msb_assignment_injective he
  · intro hab
    have hc := hw ab.1
    refine ⟨fun i => witness ab.1 (auxIndex 16 aux i),?_⟩
    rw [hab,← hc.2.1,← hc.2.2,aes_physical_reconstruct]
    exact hc.1

theorem aes_physical_qubo_encodes_bits {aux : Nat} (q : Quadratic (16+aux))
    (sbox : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment
          (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=sbox ab.1)) :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment aux) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=sbox (aesMsbByte xy.1)) := by
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesMsbByte xy.1,aesMsbByte xy.2) s
    simpa only [aes_msb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesMsbByte xy.1,aesMsbByte xy.2)
    simpa only [aes_msb_assignment_byte] using hz

end CryptoQUBO
