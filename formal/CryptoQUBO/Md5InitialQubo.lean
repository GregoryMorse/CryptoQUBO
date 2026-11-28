module
public import CryptoQUBO.Md5BlocksQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def md5InitialBits : Assignment 128 :=
  md5FourWordBits (Fin.cases md5RFCInitial.a
    (Fin.cases md5RFCInitial.b (Fin.cases md5RFCInitial.c (fun _ => md5RFCInitial.d))))

def md5InitialChain {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    CompiledConstraint (P+128) :=
  md5BlockChainConstraint b6
    (blocks.map (fun msg j i => inputIndex P 128 (msg j i)))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))
    (fun j i => inputIndex P 128 (out j i))

/-- Exact constant folding of the RFC IV; no free initialization witnesses. -/
def md5InitialBlocksQubo {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Quadratic (P + (md5InitialChain b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ md5InitialBits (md5InitialChain b6 blocks out).qubo

theorem md5_initial_blocks_qubo_encodes {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5InitialChain b6 blocks out).auxiliaryCount) =>
        (md5InitialBlocksQubo b6 blocks out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (blocks.map (md5RunMessage x))) := by
  have he := restrict_primary_encodes P 128 _ md5InitialBits _ _
    (md5InitialChain b6 blocks out).certificate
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
    change (md5InitialChain b6 blocks out).relation (joinAssignment x md5InitialBits) ↔ _
    change md5RunRegisters (joinAssignment x md5InitialBits) _ _ _ _ =
      ((blocks.map (fun msg j i => inputIndex P 128 (msg j i))).map
        (md5RunMessage (joinAssignment x md5InitialBits))).foldl md5RFCCompress
        (md5RunRegisters (joinAssignment x md5InitialBits) _ _ _ _) ↔ _
    rw [hout, hm, hiv]
    rfl)

def md5InitialBlocksConstraint {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5InitialChain b6 blocks out).auxiliaryCount
  qubo := md5InitialBlocksQubo b6 blocks out
  relation := fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
    md5RFCBlocks (blocks.map (md5RunMessage x))
  certificate := md5_initial_blocks_qubo_encodes b6 blocks out

end CryptoQUBO
