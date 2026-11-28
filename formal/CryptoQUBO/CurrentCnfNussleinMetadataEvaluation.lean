module
public import CryptoQUBO.CurrentCnfNussleinMetadataMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Mathematical semantics of the returned ordered NARYFUNC input list and mask.
def cnfNaryMetadataIndex (inputs : List String) (x : String → Bool) : Nat :=
  inputs.foldl (fun acc name => 2*acc+(x name).toNat) 0

def cnfNaryMetadataEval (value : List String × Nat × Nat) (x : String → Bool) : Bool :=
  if value.2.1=0 then decide ((value.2.2 / 2^(cnfNaryMetadataIndex value.1 x))%2=1) else false

theorem current_cnf_nusslein_metadata_input_index (kind : Fin 8) (A B C : String) (x : String → Bool) :
    cnfNaryMetadataIndex (cnfNussleinMetadataValue kind A B C).1 x=
      cnfNussleinMetadataIndex kind (x A) (x B) (x C) := by
  fin_cases kind <;>
    simp [cnfNaryMetadataIndex,cnfNussleinMetadataValue,cnfNussleinMetadataIndex,
      cnfNussleinCoordinates,cnfNussleinSignedArgs,cnfNussleinSignedKind] <;> omega

theorem current_cnf_nusslein_metadata_eval_canonical (kind : Fin 8) (A B C : String) (x : String → Bool) :
    cnfNaryMetadataEval (cnfNussleinMetadataValue kind A B C) x=
      cnfNussleinCanonicalBit kind (x A) (x B) (x C) := by
  have ht : (cnfNussleinMetadataValue kind A B C).2.1=0 := by
    unfold cnfNussleinMetadataValue
    split <;> rfl
  unfold cnfNaryMetadataEval
  rw [if_pos ht,current_cnf_nusslein_metadata_input_index]
  exact current_cnf_nusslein_decoded_bit_canonical kind (x A) (x B) (x C) A B C

end CryptoQUBO
