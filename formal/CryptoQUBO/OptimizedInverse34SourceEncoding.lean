module
public import CryptoQUBO.OptimizedInverse34FipsProjection
public import CryptoQUBO.AesPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem optimized_inverse34_source_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 125) =>
        optimizedInverse34SourceQubo.eval (joinAssignment
          (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceInverseSbox ab.1) := by
  refine aes_physical_qubo_encodes_bytes optimizedInverse34SourceQubo aesReferenceInverseSbox
    optimized_inverse34_source_global_nonnegative ?_ optimizedInverse34SourceWitness ?_
  · intro z hz
    exact optimized_inverse34_source_zero_fips z hz
  · intro a
    have hc := optimized_inverse34_source_qubo_fips_witness a
    exact ⟨hc.1,funext hc.2.1,funext hc.2.2⟩

theorem optimized_inverse34_source_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 125) =>
        optimizedInverse34SourceQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceInverseSbox (aesMsbByte xy.1)) := by
  exact aes_physical_qubo_encodes_bits _ _ optimized_inverse34_source_qubo_encodes_bytes

end CryptoQUBO
